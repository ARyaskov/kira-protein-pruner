# kira-protein-pruner

High-performance protein analysis and pruning pipeline for PDB/mmCIF inputs.
The tool evaluates geometry, topology, secondary structure, designability, and
design-readiness signals, then emits a JSON report and optional salvage segments.

## Pipeline overview

See Mermaid diagrams in `docs/pipeline_overview.mmd` and `docs/pipeline_stages.mmd`.
Structure confidence validation is documented in `docs/pipeline/structure-confidence-validation.md`.
Generative output sanity is documented in `docs/pipeline/generative-output-sanity.md`.

## Inputs

- PDB (`.pdb`)
- mmCIF (`.cif`, `.mmcif`)

## Outputs

- JSON report (stdout by default, or `--report path`)
- Optional salvage candidate PDBs (`--emit-salvaged-pdb dir`)

## Geometry filters

The geometry stage provides fast, backbone-based checks:
steric clashes, backbone geometry sanity, packing density proxy,
unsatisfied polar atoms, and approximate H-bonds.
See `docs/pipeline/geometry.md` for details and metrics.

## Usage (recommended)

Use `--short` for a stable, machine-oriented report suitable for design pipelines:

```bash
kira-protein-pruner run --input design.cif --design-mode scaffold --backend simd --short
```

Example `--short` JSON (compact):

```json
{
  "schema_version": 1,
  "verdict": "PASS",
  "reject_reasons": [],
  "recommended_action": "discard",
  "length": 120,
  "chains": 1,
  "rg_ratio": 1.02,
  "largest_component_fraction": 0.98,
  "fragment_count": 1,
  "severe_clashes": 0,
  "unsatisfied_polar": 2,
  "ss": { "alpha": 0.42, "beta": 0.18, "coil": 0.40 }
}
```

Use full JSON (default) for research/debugging and per-stage details:

```bash
kira-protein-pruner run --input 1AKI.pdb --design-mode scaffold
```

### Full analysis example

By default, `run` enables the full report (all stages and filters). Use extra flags only to override thresholds or provide sidecars.

```bash
kira-protein-pruner run --input 4V6X.cif --backend simd --design-mode scaffold --report report.json
```

## Secondary structure

Secondary structure is assigned by the Kabsch-Sander algorithm (DSSP) by
default. The implementation in `pipeline/secondary/dssp.rs` follows the
original: electrostatic H-bond energy with the two lowest-energy acceptors per
donor, n-turns for n = 3, 4, 5, helices from two consecutive turns, parallel
and antiparallel bridges, ladders, isolated bridges, bends, and the priority
order H, B, E, G, I, T, S. Hydrogen bonds are found on a spatial grid, so the
search is linear in the number of residues. The eight-state codes are
available to consumers; the pipeline's three-state labels fold H/G/I into
helix and E/B into strand.

`--ss-method` selects the assigner:

| Value | Meaning |
|---|---|
| `auto` (default) | DSSP when N, C and O are present on at least 90 % of residues; otherwise the CA heuristic. |
| `dssp` | Always DSSP. Residues without N/C/O become coil. |
| `ca-heuristic` | The CA-trace angle/distance heuristic. For CA-only inputs and for comparison. |

The method used is recorded as `stage2_5.ss_method`. The former `KIRA_DSSP`
environment variable is gone: an assignment method that changed with the
environment made two runs of the same command disagree.

Agreement with the depositor's HELIX/SHEET records (three-state Q3, per
residue):

| Structure | DSSP Q3 | helix recall | strand recall | CA heuristic Q3 |
|---|---|---|---|---|
| 1AKI lysozyme | 0.92 | 0.98 | 1.00 | 0.80 |
| 6VSB spike trimer | 0.93 | 0.87 | 0.95 | 0.67 |

The CA heuristic found half of lysozyme's sheet; DSSP finds all of it, plus
the 3-10 helix at A20-A22 as `G`.

Two thresholds moved with the assigner. `sheet_min_len` is now 2: a DSSP
ladder needs two bridges, so two-residue strands are the shortest possible
and the most common length in the spike's own SHEET records (24 of them). And
the continuity gate no longer counts isolated bridges (`B`) or 3-10/pi
helices (`G`/`I`) as fragmented structure: those classes are short by
definition, every native protein has some, and lysozyme was being rejected
for its seven isolated bridges. They are reported as
`secondary_continuity.isolated_bridges` and `short_helix_classes` instead.

Cost: about 10 ms per call on the 2 905-residue spike trimer. The
structure-topology stage computes the assignment once and shares it between
its composition and continuity checks; the flexible, motif and generative-
sanity stages still each run their own, so a full report pays for it four
times. Sharing one assignment across all stages is a separate change.

## Salvage candidates

Each candidate segment is analysed on a **slice** of the protein
(`Protein::slice`), a stand-alone copy of just those residues with the
author numbering intact, and the candidates run in parallel. The stage used
to build a full-length mask per candidate and rerun every stage on the whole
protein, so each candidate cost O(N^2) in the size of the input rather than
of the segment. The score gate (`--salvage-min-score`) is also applied right
after the two cheap stages it depends on, before domain detection, interface,
packing, symmetry, motifs and the geometry suite.

| Input | candidates | salvage stage before | after |
|---|---|---|---|
| 1AKI lysozyme, 129 aa | 1 | 4 ms | 3 ms |
| 6VSB spike, 2 905 aa | 3 | 440 ms | 23 ms |
| 4V6X ribosome, 13 338 aa | 67 -> 3 kept | 52.5 s | 37 ms |

Whole-run numbers are in the Performance section below.

Ranking, scores and the reported ranges are unchanged: the scores and the
picked segments are bit-identical on both test structures.

One reported detail did change, for the better. Per-stage spans inside a
candidate (`stage2_2.flexible_regions`, `stage2_1.domains`, and the
`worst_residues` / `worst_pairs` lists in its geometry report) are now
indices **within the segment**, 0-based. Previously they were whole-protein
indices for some stages and shifted whole-protein indices for others, which
made them unusable for the second and third chain of a multimer. Every span
also carries `chain`, `auth_start` and `auth_end`, so the author numbering is
there regardless.

Two whole-protein numbers in a candidate's geometry report changed meaning
accordingly: `graph_invariants` now describes the segment (node_count 973,
not 2905) and `approx_hbonds.hbonds_per_residue` divides by the segment
length. Both were describing the entire input before, inside a report about
one segment of it.

## Solvent accessibility and SAP

`core::sasa` computes solvent-accessible surface area by Shrake-Rupley
(92-point golden-spiral sphere, 1.4 A probe, Bondi radii) on the atoms the
parser keeps: N, CA, C, O and the virtual CB, on a spatial grid. Tests check
the analytic sphere and spherical-cap areas and that exposure anticorrelates
with burial on lysozyme.

With no side chains, absolute areas are not comparable to an all-atom
calculation. The quantity that *is* comparable is the relative exposure
`sasa(residue in structure) / sasa(same atoms isolated)`, in [0, 1], with the
denominator computed by the same code, so there is no external table and no
fitted constant.

SAP (`sap_score`) is now the published definition on that quantity:

```
SAP(i) = sum over j within R of CB(i):  relative_sasa(j) * hydrophobicity(aa_j)
```

with the Black-Mould scale and R = 10 A. The earlier version replaced the
area ratio with `1 - neighbours / 16`, an uncalibrated saturation constant,
and existed in two copies with a threshold copied from a paper that summed
over side-chain atoms. Thresholds are now calibrated on measured structures:

| Input | max SAP | fraction of residues > 1.5 |
|---|---|---|
| 1AKI lysozyme | 1.48 | 0.000 |
| 6VSB spike trimer | 1.76 | 0.015 |
| 1AKI with every residue set to Leu (control) | 2.34 | 0.457 |

Defaults: `max_sap_threshold` 2.0, `high_threshold` 1.5,
`max_high_fraction` 0.10 - a fraction, since a count would reject any large
structure. The all-leucine surface is the failure mode SAP exists to catch,
and it fails both gates; the natives clear them with margin.

## Ramachandran validation

φ/ψ pairs are classified against the MolProbity Top8000 percentile contours
(Richardson Lab, CC BY 4.0; redistributed unmodified in `data/top8000_rama/`,
see `NOTICE.md` there). `build.rs` packs the six 2° grids into a dense table
at compile time; nothing is parsed at run time. Each residue is looked up in
the grid of its class - general, glycine, cis-proline, trans-proline,
pre-proline, isoleucine/valine - with bilinear interpolation and wrap-around,
and classified with the cutoffs from `ramalyze.evalScore` in cctbx: favored
at contour value >= 0.02, allowed at >= 0.0005 (general), >= 0.002 (cis-Pro)
or >= 0.001 (the rest), outlier below. The numbers are therefore MolProbity's
numbers.

Two defects surfaced while replacing the bounding boxes:

- **The dihedral routine returned the angle with the wrong sign.** Every
  helix residue of lysozyme came out at (+65°, +45°) instead of
  (-65°, -45°). Three copies of the routine existed; there is now one, in
  `core::geom`, validated to 0.05° against an independent computation on
  1AKI. The `phi`, `psi` and `omega` columns of the per-residue TSV were
  sign-flipped until now.
- **Dihedrals were measured across unmodelled gaps.** The 39 gaps of the
  spike trimer produced 8 "cis non-proline" peptides and 26 "strained" ones
  that an independent count of the real bonds does not contain. φ, ψ and ω
  now require the peptide bond to exist in the numbering.

Measured after both fixes:

| Structure | favored | outliers | cis non-Pro | omega strained |
|---|---|---|---|---|
| 1AKI lysozyme, 1.5 A X-ray | 0.977 | 0 of 127 | 0 | 0 |
| 6VSB spike, 3.5 A cryo-EM | 0.946 | 5 of 2821 (0.18 %) | 0 | 0 |
| 1AKI, N/C atoms jittered 0.6 A | - | > 5 % | - | - |

Defaults: `max_outlier_fraction` 0.01, `min_favored_fraction` 0.90,
`max_cis_non_pro` 0, `max_trans_outliers` 5. MolProbity's own production
goals (favored > 98 %, outliers < 0.05 %) are stricter and apply to
well-refined crystal structures; the defaults here let a medium-resolution
experimental model through while a jittered backbone does not.

The per-residue TSV gained `rama_score`, the contour value itself
(MolProbity's "Score" / 100): continuous, 1.0 at the peak of the class's
distribution, NaN where φ/ψ are undefined.

## Design-liability filters

The cysteine, terminal-tail, buried-charge, aggregation-stretch, terminal-SS,
loose-core, domain-compactness, local-strain and pLDDT/REU checks judge a
**design**, not a structure. A natural enzyme legitimately has a long
terminal tail, an odd number of cysteines and hydrophobic stretches; calling
those defects is a category error, and it is what made lysozyme fail with
`terminal_tail:too_long` and `aggregation:hydrophobic_stretches`.

They now run only when the caller says what is being designed:

| Condition | Design-liability filters |
|---|---|
| `--design-mode scaffold` or `binder` | on |
| `--binder-filters true` / `false` | forced on / off, wins over everything |
| neither, config file silent | off |
| neither, config sets `[geometry.binder] enable = true` | on |

Structural checks (clashes, backbone geometry, Ramachandran, knots, packing,
SAP, net charge, compactness, fragmentation, confidence) are unaffected and
always run.

## Reject reasons in the short report

`--short` maps each internal reject code to a coarse, stable code and keeps
the most severe one per category. 22 of the 55 codes the pipeline can emit
had no mapping and were silently dropped, so a consumer could see
`"verdict": "REJECT"` with an empty `reject_reasons` list. Knots, CB-CB
clashes, inter-chain clashes, collapsed regions, every Ramachandran failure,
SAP, net charge and all the design liabilities were among the missing.

All 55 are now mapped, a test enumerates them, and anything unmapped in
future surfaces as `other:<internal code>` rather than disappearing. New
short-report codes: `geometry:inter_chain_clashes`,
`geometry:collapsed_region`, `geometry:rama_outliers`,
`geometry:rama_favored_low`, `geometry:cis_non_pro`,
`geometry:omega_non_planar`, `geometry:local_strain`,
`geometry:no_complete_residues`, `topology:knot`,
`surface:aggregation_prone`, `charge:imbalanced`, `packing:loose_core`,
`rg:domain_expanded`, `confidence:energy_conflict`,
`confidence:geometry_conflict`, and the `design:*` family.

## Backbone hydrogen bonds and unsatisfied polar atoms

The pipeline has one hydrogen-bond engine: the Kabsch-Sander network computed
by the DSSP module (`HBondSet`). The geometry stage's bond-count filter and
its unsatisfied-polar filter both read it. The earlier stand-alone
approximation - N as donor with the residue's own CA in place of the
hydrogen, a flat 3.5 A cutoff, no limit on acceptors per donor, and an O(N^2)
sweep - is gone.

`unsatisfied_polar` counts **atoms**, not residues. A buried N-H is
unsatisfied when it can donate (not proline, not the first residue of its
chain) and donates no backbone bond; a buried C=O is unsatisfied when it is
not the chain's C-terminus and accepts none. Burial is a CA-neighbour count
within 8 A on a spatial grid. The report carries `unsatisfied_nh`,
`unsatisfied_co`, `buried_polar_atoms` and `unsatisfied_fraction`.

The gate is the **fraction** `unsatisfied / buried polar atoms`
(`--geom-unsat-polar-fraction-max`, default 0.35). The absolute cap
(`--geom-unsat-polar-max`) is off by default: the count grows with protein
size, so a fixed cap is a length filter in disguise - the old default of 30
sat just above lysozyme's 27 and far below the spike trimer's 805.

Side chains and water are not parsed, so native structures never score
zero here; the threshold is set against measured natives, not a physical
ideal:

| Input | unsatisfied / buried | fraction |
|---|---|---|
| 1AKI lysozyme, X-ray 1.5 A | 27 / 124 | 0.218 |
| 6VSB spike trimer, cryo-EM 3.5 A | 805 / 2747 | 0.293 |
| 1AKI + 0.3 A Gaussian noise | 26 / 62 | 0.419 |

Two native points is a thin base for a threshold; it should be re-measured
on a larger native set.

## Virtual CB

Side-chain atoms are not parsed, so a residue's Cβ is constructed from its
N, CA and C. The construction is the ideal-geometry linear combination shared
by trRosetta, AlphaFold's data pipeline and ProteinMPNN:

```
b  = CA - N
c  = C  - CA
a  = b x c
CB = CA - 0.58273431*a + 0.56802827*b - 0.54067466*c
```

Validated against the 117 non-glycine residues of 1AKI, which carry real CB
atoms: **RMSD 0.178 A**, mean angle N-CA-CB 110.12 degrees. The previous
bisector construction with hand-derived constants placed CB at about 100
degrees and 0.59 A RMSD - a systematic error of the same order as the 2.4-3.2 A
CB-CB clash thresholds that consume this atom.

Two tests pin the construction: one on the RMSD and the angle, one on
chirality. The sign of the cross-product term selects the enantiomer, and the
mirrored construction is over 1.5 A away from the deposited atoms, so a future
edit that flips the handedness fails loudly instead of silently producing
D-amino-acid geometry.

Everything downstream of CB changed accordingly: CB-CB clash detection,
`cb_neighbor_count_8a` (48 of 129 lysozyme residues moved by up to 3
neighbours) and SAP. Burial classes, `location_type`, TLS labels and the metal
-anchor flag were unaffected on lysozyme, which is expected: those are driven
by CA neighbour counts.

## Compactness and fragmentation for assemblies

The radius-of-gyration gate, the fragment gate and the fold-integrity gate are
evaluated **per chain**. The single-chain scaling law does not describe an
assembly (three protomers around a threefold axis have a larger Rg than any one
of them), an n-chain input has n contiguous runs by construction, and the
contact graph is intra-chain, so an assembly-wide "largest component" is capped
at `1/n`. Gating on the assembly numbers rejected every multimer.

One scaling law is now used everywhere (`core::gyration`):

```
Rg_expected = 2.2 * N^0.38     (angstrom; folded-state exponent)
```

Measured against the structures in this repository:

| Structure | N (chain) | Rg measured | Rg expected | ratio |
|---|---|---|---|---|
| 1AKI lysozyme | 129 | 13.8 A | 13.9 A | 0.99 |
| 6VSB spike protomer | 973 | 43.6 A | 30.1 A | 1.45 |

The previous law (`2.0 * N^0.333`) put lysozyme at 1.36, two thirds of the way
to the reject threshold for a textbook-compact protein. The spike protomer is
genuinely elongated, and 1.45 is the honest answer for it.

`--stage2-rg-min` and `--stage2-rg-max` are therefore **ratio** bounds, not
absolute multipliers as before, with defaults 0.7 and 1.8. Alongside the
ratio, `gyration.asphericity` (0 for a sphere, 1 for a line) separates the two
ways a chain can be non-compact: elongated but well-formed (high asphericity,
like a coiled-coil or a fusion spike) versus swollen and loose (low
asphericity, the failure mode of an over-fitted design).

The report carries the per-chain breakdown plus the assembly values:

- `stage2.chain_count`, `max_fragments_per_chain`, `min_chain_intact_fraction`
- `stage2_topology_sanity.topology.radius_of_gyration.gyration.chains[]`
  with `rg`, `rg_expected`, `ratio` and `asphericity` per chain
- `gyration.assembly_rg`, `assembly_asphericity`, `worst_chain`

## Residue numbering and chain labels

The parser keeps the author numbering of the input (`auth_seq_id` / PDB
`resSeq`, the insertion code, and the author chain label) next to the
internal 0-based index. Two things follow from that:

- **Unmodelled gaps are not broken bonds.** When two consecutive residues in
  the file are not consecutive in the numbering, the deposition simply does
  not model the residues in between (a disordered loop). The long CA-CA step
  across such a gap is reported as `stage1.unmodelled_gaps`, not as
  `stage1.broken_bonds`, and the residues on either side are not masked.
  `broken_bonds` now means "a peptide bond that should exist and is
  geometrically wrong". The spike trimer 6VSB has 39 such gaps and zero
  broken bonds.
- **Every span in the report is addressable.** Bad regions, domains,
  flexible regions and salvage candidates carry `chain` (the author label),
  `auth_start` and `auth_end` (author residue numbers, insertion code
  included) alongside the internal `start_res`/`end_res` indices. The
  per-residue TSV has `auth_seq` and `ins_code` columns next to
  `residue_index`, and `chain` is the author label. Salvage PDB files keep
  the original numbering and chain letter.

Inputs without numbering (synthetic structures) fall back to a contiguous
1-based index, which reproduces the previous behaviour.

## Confidence: B-factor vs pLDDT

Every PDB/mmCIF file carries one per-atom scalar in the B column
(`_atom_site.B_iso_or_equiv`). For experimental structures that is a
displacement parameter in A^2; for predicted models (AlphaFold, ESMFold,
ColabFold, Boltz, Chai) it is the per-residue pLDDT. The two are not
interchangeable, so the parser keeps them apart:

- `Protein::b_factor` always holds the raw column, as written in the file.
- `Protein::plddt` is populated **only** when the input is recognised as a
  predicted model. Experimental structures carry no pLDDT, and the confidence
  stage then skips rather than rejecting.

`--confidence-source` controls the decision:

| Value | Meaning |
|---|---|
| `auto` (default) | Decide from the file's own evidence, in the order below. |
| `plddt` | The column is a predicted confidence. For models whose headers were stripped. |
| `b-factor` | The column is experimental. The structure contributes no pLDDT; a `--confidence-json` sidecar still can. |

Under `auto` the evidence is weighed in this order, and the winning rule is
reported in `entries[].parse.confidence.reason`:

1. `experimental_metadata` — the file states a method (`EXPDTA`,
   `_exptl.method`, `_refine.*`, `_em_3d_reconstruction.*`). Read as B-factor.
   This wins over everything else, because deposited entries do mention
   AlphaFold in their titles while carrying refined B-factors.
2. `predictor_metadata` — the file names a predictor or a pLDDT metric
   (`TITLE ... ALPHAFOLD`, `_ma_qa_metric`). Read as pLDDT.
3. `outside_plddt_range` — values fall outside 0-100. Read as B-factor.
4. `constant_column` — the column never varies, so it is a placeholder.
   Read as B-factor.
5. `binned_column` — fewer than 8 distinct values over at least 16 residues,
   i.e. grouped-B refinement. The 80S ribosome 4V6X carries exactly three
   (10, 30, 70). Read as B-factor.
6. `per_residue_uniform` — every backbone atom of a residue carries the same
   value, which is how predictors write pLDDT and how refinement does not.
   Read as pLDDT. This is the rule that catches header-less design outputs.
7. `per_atom_variation` / `cannot_probe_per_residue` — otherwise, read as
   B-factor.

A column written on the 0-1 scale (some ESMFold output) is rescaled to
0-100; the multiplier appears as `scale_applied`.

The whole decision is echoed into the report, so a reject is always
traceable to what the parser believed about the input:

```json
"confidence": {
  "source": "auto",
  "b_column": "b_factor",
  "reason": "experimental_metadata",
  "residues_probed": 129,
  "uniform_fraction": 0.0,
  "min": 10.6,
  "max": 30.67,
  "predictor_metadata": false,
  "experimental_metadata": true,
  "distinct_values": 64,
  "scale_applied": 1.0
}
```

### Confidence files

`--confidence-json` accepts per-residue pLDDT arrays and AlphaFold 3
`atom_plddts` with `atom_chain_ids`. For AlphaFold 3, supply the
matching coordinate mmCIF. The loader validates atom order and projects
the scores onto the retained Cα atoms.

`--pae-json` accepts a square matrix, the AlphaFold DB JSON wrapper, or
the AlphaFold 3 confidence JSON. AlphaFold 3 token IDs are used to align
the matrix; unidentified or ambiguous residues produce an error.
Formats without IDs are positional and must already match the order of
retained residues.

Use `--modelcif-metrics FILE` to read ModelCIF local pLDDT and
residue-pair PAE categories, aligned by model and polymer identifiers.
Explicit JSON files take precedence over the corresponding ModelCIF
scores. Imported pLDDT is available to both the analysis and TSV export.

## Performance

Whole-run wall clock, release build, one input, best of three, same
machine. "Before" is the tree just before the salvage rewrite.

| Input | Residues | Before | After |
|---|---|---|---|
| 1AKI lysozyme | 129 | 0.016 s | 0.011 s |
| 6VSB spike trimer | 2 905 | 0.76 s | 0.09 s |
| 4V6X 80S ribosome | 13 338 | 55.6 s | 0.34 s |

What changed, in order of effect (ribosome numbers):

- **Salvage on slices.** Each candidate segment is analysed on a
  `Protein::slice` instead of a full-length mask over the whole input, and
  candidates run in parallel. 52.5 s -> 37 ms.
- **`graph_invariants` no longer runs the whole centrality suite.** It
  called `centrality::compute`, which includes exact Brandes betweenness
  at O(V·E), to read the k-core vector out of it. It now calls the O(E)
  k-core routine on the graph it already has. 1.21 s -> 15 ms.
- **One secondary-structure assignment per input.** `Batch::ensure_secondary`
  computes DSSP once and the secondary, flexible, structure-topology and
  motif stages all read it. Three of them used to recompute it, 270 ms
  each. The first stage to ask still pays the 270 ms.
- **Neighbour counts and adjacency on a grid.** `core::neighbors` replaces
  seven per-residue linear scans (packing density, packing, hydrophobic
  patches, confidence-geometry correlation, pLDDT core selection, and the
  adjacency builders in `graph_invariants` and `centrality`) and the O(N^2)
  contact count in `topology_basic`. Each was 135-155 ms; each is now
  under 10 ms. The grid results are checked against brute force on both
  test structures, adjacency lists included, so BFS-order-dependent
  metrics are bit-identical.

- **Neighbour scans on a cell list instead of a hash grid, scalar instead
  of gathered SIMD.** Details below. Steric clashes 21 -> 12 ms, contact
  graph 8 -> 5 ms.

- **One cell list for every grid, CSR graph end to end, DSSP bridges from
  the bond table.** Details below. DSSP 283 -> 5 ms.

What is left on the ribosome, out of 335 ms: Shrake-Rupley SASA for the SAP
filter 150 ms, parsing 77 ms, salvage 45 ms.

Per-filter timings for the geometry stage are printed under
`KIRA_PROTEIN_PRUNER_STATS=1`, indented under the stage line. Salvage runs
the same filters on every candidate and stays silent.

Two reported numbers changed for multimers as a result, both toward
consistency:

- `stage2.contacts_per_residue` (and the stability score derived from it)
  now counts intra-chain contacts only, like every other consumer of the
  cached contact graph. The previous fallback path counted contacts across
  chains too, so the same field meant different things depending on which
  code path ran. Spike: 4.90 -> 4.70; monomers are unchanged.
- Flexible regions inside a salvage candidate are now derived from the same
  assignment as the candidate's secondary-structure stats, the input's
  assignment restricted to the segment, instead of a second DSSP run on
  the isolated fragment. Edge residues near a cut can differ by one region.

### SIMD: what stayed and what went

The crate used to carry AVX2 and NEON paths in nine neighbour scans. All
nine had the same shape: filter candidates one by one in scalar code, copy
the survivors' coordinates into an eight-float buffer, run one vector
distance, then unpack the result lane by lane. `cargo bench --bench
simd_kernels` measures each vector path against the scalar code it
replaces, on the same entry point, with the vector path switched off through
`KIRA_PROTEIN_PRUNER_NO_SIMD` (or `cpu_features::set_simd_enabled` from
code). Medians, pinned to performance cores of an i7-12700:

| Kernel | Input | vector | scalar |
|---|---|---|---|
| contact graph, hash grid + gather | 4V6X | 9.04 ms | 8.18 ms |
| steric clashes, hash grid + gather | 4V6X | 20.9 ms | 20.9 ms |
| radius of gyration sums | 4V6X | 179 us | 199 us |
| pLDDT sum and low count | 4V6X | 3.44 ms | 3.40 ms |
| consecutive CA distances | 4V6X | 3.15 us | 12.3 us |

The gather kernels were slower than or equal to scalar, as the audit
predicted: the copy and the per-lane unpack cost what the arithmetic saved.
The two streaming kernels over contiguous arrays are the ones that pay, and
they stay: `ca_distances` (4x) and the gyration reductions (10-15%). The
pLDDT reduction is a wash and is kept only because it is the same shape.

The neighbour scans now run on `core::cell_list::CellList`: points sorted
by grid cell with a stable counting sort, so the candidates for one query
are nine contiguous ranges (three cells along z each) instead of 27 hash
lookups returning index lists. The scan itself is scalar. An AVX2 lane loop
over those same ranges was written and measured too, and lost: a rod holds
about six residues at the 8 A contact cutoff and two or three atoms at the
3 A clash horizon, so eight-wide steps almost never execute while their
setup is paid on every rod. Within a cell the sort keeps ascending index
and the rods are walked in the old cell order, so adjacency lists, and with
them every component- and BFS-order-dependent metric, are bit-identical to
the hash-grid builder; the full reports of all three test structures were
diffed to confirm it.

| Kernel, ribosome | hash grid + gather | cell list, scalar |
|---|---|---|
| contact graph, 8 A | 8.2 ms | 5.0 ms |
| steric clashes | 20.9 ms | 11.7 ms |
| pLDDT thresholding, core neighbour count inside | 5.3 ms | 3.4 ms |

Steric clashes also gained a distance horizon: no backbone pair further
apart than `2 * 1.7 A * vdw_scale - clash_tolerance` (3.0 A at the
defaults) can clash, so the cell is that size instead of a fixed 4.5 A and
every candidate is prefiltered on squared distance before the per-element
test. `worst_pairs` is now ordered by overlap and then by residue index, so
equal overlaps no longer depend on the order in which pairs were met.

Removed outright, about 2 000 lines: the `local_contacts` module (no
callers since the grid neighbour counts), the legacy O(N^2) interface scans
in `interface_area`, `interface_contact_density`, `buried_polar_interface`
and `shape_complementarity` (superseded by `InterfaceContext`), and the
O(N^2) fallback in `topology_basic`, which now builds the same intra-chain
graph the stage caches. The crate is down from 29 `unsafe fn` to 8, all in
the four streaming kernels. On aarch64 the neighbour scans are scalar; the
NEON paths that existed for them were the same gather pattern.

### One cell list, one graph type

Seven modules used to carry their own copy of the same hash-map grid
(`FxHashMap<(i32, i32, i32), Vec<usize>>` plus a `cell_key` and a 27-offset
table): the contact graph, steric and CB clashes, SAP, SASA, DSSP's H-bond
search, the interface context and the two surface-patch searches. Each
lookup hashed a three-integer key and each occupied cell was its own
allocation. All of them now build a `core::cell_list::CellList`: a dense
grid over the bounding box, points counting-sorted by cell, two
allocations for the grid and four for the points.

Pair searches use the half-shell walk (`for_each_forward_range`): every
cell is paired with itself and the 13 cells lexicographically after it, so
each candidate pair is tested once instead of twice with an index gate.
Per-point searches (`for_each_candidate`) walk the 27 cells as nine rods
of three cells contiguous in memory.

`core::contact_graph::ContactGraph` is now the only contact-graph type.
It is CSR (one offsets vector, one flat neighbour vector), it is built
straight from the half-shell edge list, its rows are sorted, and it is
what the batch caches and every stage reads. The `Vec<Vec<usize>>` form and
the build-then-convert path are gone. Sorted rows make the graph a
function of the coordinates alone; no stage's output changed, which was
checked by diffing the full reports of all three test structures.

DSSP's bridge search was also an O(N²) loop over residue pairs, testing
the four bridge patterns on 89 million pairs for the ribosome. Each pattern
needs an H-bond between the neighbourhoods of `i` and `j`, so the partners
of `i-1`, `i`, `i+1` in the bond table and its transpose are the only `j`
worth testing. Same predicate, same recording order, identical output.

Ribosome, per stage:

| Stage | before | after |
|---|---|---|
| DSSP (`stage2_5_secondary`) | 283 ms | 5 ms |
| SAP, SASA grid inside | 176 ms | 150 ms |
| interface | 15.2 ms | 8.4 ms |
| contact graph build (`cell_list/contact_graph` bench) | 5.0 ms | 2.7 ms |
| domain detection | 7.0 ms | 3.9 ms |
| CB clashes | 4.1 ms | 2.6 ms |

Whole run: ribosome 0.65 s -> 0.34 s, spike 0.12 s -> 0.09 s.

### Why there is no GPU backend

Earlier versions offered `--backend cuda` behind a `cuda` feature. It put
one operation on the GPU, the distances between consecutive CA atoms, and
created a CUDA context, JIT-loaded the PTX and allocated four buffers on
every call, once per chain. Measured on a GeForce GTX 1060 with the
pipeline otherwise as it is now:

| Input | scalar | `--backend cuda` |
|---|---|---|
| 1AKI, 1 chain | 0.009 ms | 253 ms |
| 6VSB, 3 chains | 0.019 ms | 272 ms |
| 4V6X, 84 chains | 0.133 ms | 4 646 ms |

Caching the context and reusing buffers would bring the ribosome down to
one initialisation of about 250 ms plus a few hundred microseconds per
chain. That is still a thousand times the scalar cost, and more than the
whole CPU pipeline for the same structure (0.34 s). The backend, the
kernel, the nvcc step in `build.rs` and the `cudarc`, `ocl` and `which`
dependencies are gone, together with the never-referenced `gpu`,
`opencl`, `avx2`, `neon` and `fast-deflate` Cargo features.

For a GPU to pay off, three things have to be true at once: a persistent
process that amortises the context over many structures (the CLI runs one
structure per invocation), a kernel with real work per byte transferred,
and a CPU cost that is still worth removing. The only stage that fits the
last two today is Shrake-Rupley SASA (150 ms on the ribosome, 92 probe
points times about fifty neighbours per atom). Everything else the audit
named as a GPU candidate is now milliseconds on the CPU: the contact graph
(2.7 ms), SAP's neighbour sums, betweenness (off the default path since
the `graph_invariants` fix), and the `topo_fragility` replicas, see
below. When a batch mode exists, SASA is where a GPU kernel would go,
behind the same `Backend` enum, with the context held in a `OnceLock`.

### Topological fragility: 96 replicas without the quadratic scans

`--fragility-enable` perturbs the CA trace 32 times at each of three
sigmas and recomputes the contact graph, the core set and the largest
hydrophobic surface patch on every replica. Each of those three was an
O(N²) scan, so the filter cost 15.6 s on the ribosome, which is what made
it look like GPU work. They now run on the cell list (the contact edges
through the half-shell walk, the two 10 Å counts through one
`ca_neighbor_counts` call shared by the core set and the surface proxy,
the patch search through `for_each_candidate`), and the replicas run in
parallel with rayon. Seeds are drawn up front in the original order and
the per-replica numbers are summed in replica order afterwards, so the
report is bit-identical to the serial version, which was checked with an
exact comparison on all three structures.

| Input | before | after |
|---|---|---|
| 1AKI | 5.6 ms | 2.0 ms |
| 6VSB | 1 109 ms | 29 ms |
| 4V6X | 15 622 ms | 117 ms |


## Batches

`run` takes any number of inputs: repeat `--input`, or list paths one per
line in a file given as `--input-list` (`#` starts a comment), or both.
All of them go through the pipeline as one batch: parsing runs in
parallel, the stages that work per structure run in parallel, and the
per-structure caches (contact graph, secondary structure) are filled for
the whole batch on first use. `--threads N` sizes the worker pool (0, the
default, uses every core). Six copies of the spike trimer take 0.14 s as
one batch against 0.58 s as six runs.

The report has one entry per input, in input order. A file that cannot be
read or parsed does not stop the batch: it is listed under `failed` with
its error, printed to stderr, and gets no entry. With a single input the
same failure is an error and the process exits non-zero, so a bad file can
never yield an empty but successful report. Every entry of a batch is
identical to what a single run of that file produces; the integration
tests check this.

With `--short` and more than one input the output is a JSON array of short
reports, each carrying its `input`.

Both commands accept gzip-compressed PDB and mmCIF inputs directly.
`run --jsonl` writes one record per input in input order. Each record
has `schema_version`, `input_id`, `input`, and `status`, followed by
a `report` or an `error`. Check the record status for input failures.
`--short` selects the compact payload, and `--report FILE` selects
the output destination for each output format.

Use `--input-manifest FILE` to assign IDs and confidence files per input.
The manifest contains one JSON object per line, with relative paths
resolved from the manifest directory.

```jsonl
{"id":"sample-1","path":"sample-1.cif.gz","confidence":{"plddt_json":"confidence.json","pae_json":"pae.json"}}
```

Both CLI TSV outputs include an `input_id` column. With a manifest it
matches the specified ID, and otherwise it is derived from the input path.

## Provenance

Every full report carries a `provenance` block: crate name and version,
the command line as received, each parsed input with its size and SHA-256,
the secondary-structure method and mmCIF reader in effect, whether the
vector kernels were enabled, the thread count, every command-line setting
as parsed (defaults filled in), and the effective geometry configuration
after the config file and the flags were applied. The short report carries
`crate_version` and `input_sha256`. A report with this block can be
reproduced from the block alone.

Two settings that used to live in environment variables are flags now, so
two people running the same command on the same file get the same
answer: `--ss-method` (formerly `KIRA_DSSP`) and `--mmcif-parser`
(formerly `KIRA_MMCIF_FAST`; `KIRA_MMCIF_MMAP` is gone, files over 8 MB
are always memory-mapped). The remaining environment variables only
affect what is printed to stderr or which kernel runs, never a number in
the report except in the last digits of two sums, and the provenance
block records the SIMD state.

## mmCIF readers

`--mmcif-parser` selects the reader. `full` uses `kira-mmcif`, while
`atom-site` reads the `_atom_site` loop directly. `auto` starts with the
full reader and falls back for supported parse errors. When the full
reader encounters alternate locations, the atom-site reader selects a
single residue conformer using Cα occupancy. The full JSON records the
reader used and the selected model number.

### Coordinate scope

By default the analysis uses the coordinates in the input file.
For a pre-expanded biological assembly, set `--assembly-id ID` or add
`"assembly_id":"ID"` to its manifest entry. Full reports expose
`parse.coordinate_scope` so interface metrics can be interpreted in the
correct context. Supply expanded coordinates from the data provider or a
tool such as Gemmi when assembly operators need to be applied.

## Modified residues and HETATM

A residue is kept by what its component is, not by which record type the
depositor used. HETATM records whose component is an amino acid are read
like ATOM records: selenomethionine (`MSE`), phosphoserine (`SEP`),
hydroxyproline (`HYP`), the other modified residues that
`kira_mmcif::residues` knows, and the force-field spellings of
protonation and disulfide states (`HIE`, `HID`, `HIP`, `HSD`, `HSE`,
`HSP`, `CYX`, `CYM`, `ASH`, `GLH`, `LYN`, `ARN`). Each maps to its parent
for every sequence-based metric, so a selenomethionine counts as
methionine in SAP and net charge. Water, ions, ligands and nucleotides are
still skipped, now by composition. `parse.hetatm_residues` reports how
many residues came in this way. Before this change lysozyme with its two
methionines written as `MSE` lost both residues and was rejected for the
resulting gaps.

The same table (`core::residues`) serves both readers and the writers;
there used to be three copies, and the PDB one only matched exact
upper-case names.

## Length invariant

Every per-residue vector of a `Protein` has exactly `n_res` entries and
every chain id points into `chain_labels`; `Protein::check_invariants`
states this and both readers call it before a structure enters the
pipeline, so a malformed file becomes a reported parse error rather than
an index panic in a later stage. Panics are no longer aborts
(`panic = "unwind"`): a parser that panics on one input of a batch is
caught and the input is reported under `failed`.

## Gates that natives must pass

Five high-resolution crystal structures (lysozyme 1AKI, ubiquitin 1UBQ,
crambin 1CRN, chymotrypsin inhibitor 2 2CI2, scorpion toxin II 1AHO) are
run by the integration tests and must come out `PASS`. Three default gates
rejected some of them and were changed:

- The helix-loop-helix requirement (`--stage2-5-min-hlh`) now defaults to
  0; `--design-mode scaffold` sets it to 1. An all-beta or alpha/beta fold
  is not a defect.
- The Ramachandran outlier fraction gate needs at least three outliers.
  Two outliers in 63 residues (2CI2, 3.2 %) are what a 2 A crystal
  structure shows.
- The hydrophobic surface fraction gate applies only when at least 20
  residues count as surface; with the CA neighbour proxy a small protein
  can have four, and two hydrophobic ones out of four are not a patch. The
  absolute patch-size gate is unchanged.

## Net charge

Histidine now contributes +0.1 as the module always documented, so a
His-tag or a histidine-rich design is counted; `net_charge` is the sum
rounded to the nearest integer, `net_charge_ph7` keeps the fraction and
the gates use it, and `histidine_count` is reported.

## Salvage structure output

`--emit-salvaged-mmcif DIR` writes backbone coordinates in the input frame
and retains author and polymer identifiers. `--emit-salvaged-pdb DIR`
also uses the input frame. PDB fragments carry a `REMARK 950 CHAIN_MAP`
when an author chain name needs to be mapped to one character. PDB residue
numbers above 9999 use hybrid-36 and can be loaded back by the pruner.

## Tests

`cargo test` runs the unit tests and the integration tests in `tests/`.
The integration tests run the built binary on the structures in the
repository and compare the full and short reports with the golden files
in `tests/golden/`, floats to a small tolerance and everything else
exactly; check the short-report schema; run the five natives; and check
batch behaviour and the provenance block. After an intentional change to
a report, `KIRA_UPDATE_GOLDEN=1 cargo test --test golden` rewrites the
golden files; review that diff as part of the change.

## Environment variables

- `KIRA_PROTEIN_PRUNER_STATS=1` prints per-stage timing in milliseconds, with
  per-filter lines under the geometry stage.
  PAE import timing covers reading, decoding and residue projection.
  In `per-residue-batch`, timings show wall time for parallel loading and
  feature computation, TSV formatting, and file writes. File write time
  measures calls to the filesystem and can include OS buffering.
- `KIRA_PROTEIN_PRUNER_NO_SIMD=1` runs the scalar code at every vector
  dispatch point; for comparing kernels on one machine.
- `KIRA_BT_TIMING=1` prints total execution time.

## CLI flags (run)

- `-i, --input <PATH>`: Input PDB or mmCIF file; repeat for a batch.
- `--input-list <FILE>`: One input path per line, `#` for comments.
- `--threads <N>`: Worker threads (0 = all cores).
- `--report <PATH>`: Write JSON report to file (stdout if omitted).
- `--short`: Emit a compact, design-oriented JSON report.
- `--max-broken-bonds <N>`: Max broken CA-CA bonds allowed.
- `--backend <scalar|simd>`: Kernel for consecutive CA-CA distances. See
  "Why there is no GPU backend" under Performance.
- `--bad-expand <N>`: Bad region expansion (residues).
- `--bad-max-region <N>`: Reject if a bad region exceeds this length.
- `--stage2-rg-min <F>`: Stage2 minimum Rg ratio, per chain (default 0.7).
- `--stage2-rg-max <F>`: Stage2 maximum Rg ratio, per chain (default 1.8).
- `--stage2-min-contacts <F>`: Stage2 min contacts per residue.
- `--stage2-max-fragments <N>`: Stage2 max contiguous runs allowed in any single chain.
- `--stage2-hard-reject`: Stage2 hard reject.
- `--stage2-1 <BOOL>`: Enable Stage2.1 domain detection.
- `--stage2-1-min-domain-residues <N>`: Stage2.1 minimum domain size.
- `--stage2-1-min-density <F>`: Stage2.1 minimum internal contact density.
- `--stage2-5-min-helix <N>`: Stage2.5 min helix length.
- `--stage2-5-min-strand <N>`: Stage2.5 min strand length.
- `--stage2-5-max-loop-fraction <F>`: Stage2.5 max loop fraction.
- `--stage2-5-min-hlh <N>`: Stage2.5 min helix-loop-helix patterns (default 1
  with `--design-mode scaffold`, else 0).
- `--stage2-5-long-loop-min-len <N>`: Stage2.5 min length for long loops.
- `--stage2-2 <BOOL>`: Enable Stage2.2 flexible region classifier.
- `--stage2-3 <BOOL>`: Enable Stage2.3 stability proxy scoring.
- `--stage2-4 <BOOL>`: Enable Stage2.4 designability class.
- `--structure-confidence <BOOL>`: Enable structure confidence validation stage.
- `--generative-sanity <BOOL>`: Enable generative output sanity stage.
- `--generative-constraints-json <PATH>`: Design constraints JSON for generative sanity checks.
- `--gen-max-clashes <N>`: Generative sanity max clashes.
- `--gen-max-severe-clashes <N>`: Generative sanity max severe clashes.
- `--gen-surface-neighbor-max <N>`: Surface neighbor max for surface detection.
- `--gen-max-hydrophobic-patch <N>`: Max hydrophobic surface patch size.
- `--gen-max-hydrophobic-fraction <F>`: Max hydrophobic surface fraction.
- `--gen-ss-tolerance <F>`: Secondary structure fraction tolerance.
- `--gen-min-len <N>`: Expected min length for generative output.
- `--gen-max-len <N>`: Expected max length for generative output.
- `--confidence-json <PATH>`: Confidence JSON sidecar (pLDDT).
- `--confidence-source <auto|plddt|b-factor>`: How to read the B column.
- `--ss-method <auto|dssp|ca-heuristic>`: Secondary-structure assigner.
- `--mmcif-parser <auto|full|atom-site>`: mmCIF reader; see "mmCIF readers".
- `--binder-filters <BOOL>`: Force the design-liability filters on or off (default: on only with `--design-mode`).
- `--pae-json <PATH>`: PAE JSON sidecar.
- `--plddt-mean-min <F>`: pLDDT mean minimum.
- `--plddt-core-mean-min <F>`: pLDDT core mean minimum.
- `--plddt-low-threshold <F>`: pLDDT low threshold.
- `--plddt-core-low-fraction-max <F>`: Core low-confidence fraction max.
- `--pae-total-max <F>`: PAE total max.
- `--pae-interface-max <F>`: PAE interface max.
- `--pae-high-threshold <F>`: PAE high threshold.
- `--pae-high-fraction-max <F>`: PAE high fraction max.
- `--confidence-geometry-corr <BOOL>`: Enable confidence-geometry correlation gate.
- `--confidence-corr-min <F>`: Correlation gate minimum.
- `--stage3-0 <BOOL>`: Enable Stage3.0 interface analysis.
- `--interface-enable <BOOL>`: Enable interface filters (area, contact density, buried polar, shape, energy).
- `--interface-area <BOOL>`: Enable interface area filter.
- `--interface-contact-density <BOOL>`: Enable interface contact density filter.
- `--interface-buried-polar <BOOL>`: Enable buried polar interface filter.
- `--interface-shape <BOOL>`: Enable shape complementarity filter.
- `--interface-energy <BOOL>`: Enable interface energy surrogate filter.
- `--interface-contact-cutoff <F>`: Interface contact cutoff (Å).
- `--interface-min-area <F>`: Minimum interface area proxy (Å^2).
- `--interface-min-contact-density <F>`: Minimum interface contact density.
- `--interface-max-unsat-polar <N>`: Max unsatisfied buried polar count.
- `--interface-min-shape-score <F>`: Minimum shape complementarity score.
- `--interface-min-energy-score <F>`: Minimum interface energy score.
- `--interface-energy-w-contact <F>`: Energy weight for contact density.
- `--interface-energy-w-shape <F>`: Energy weight for shape complementarity.
- `--interface-energy-w-clash <F>`: Energy weight for overlap (clash proxy).
- `--interface-energy-w-unsat <F>`: Energy weight for unsatisfied polar.
- `--stage3-1 <BOOL>`: Enable Stage3.1 core packing analysis.
- `--stage3-2 <BOOL>`: Enable Stage3.2 symmetry detection.
- `--stage3-3 <BOOL>`: Enable Stage3.3 motif contamination check.
- `--stage4-0 <BOOL>`: Enable Stage4.0 per-mode verdicts.
- `--stage4-1 <BOOL>`: Enable Stage4.1 recommendations.
- `--geom-enable <BOOL>`: Enable geometry filters.
- `--geom-steric <BOOL>`: Enable steric clash filter.
- `--geom-backbone <BOOL>`: Enable backbone geometry filter.
- `--geom-packing <BOOL>`: Enable packing density filter.
- `--geom-unsat-polar <BOOL>`: Enable unsatisfied polar filter.
- `--geom-hbonds <BOOL>`: Enable approximate H-bond filter.
- `--topo-enable <BOOL>`: Enable structure/topology sanity stage.
- `--topo-secondary-composition <BOOL>`: Enable secondary composition check.
- `--topo-secondary-continuity <BOOL>`: Enable secondary continuity check.
- `--topo-rg <BOOL>`: Enable radius-of-gyration check.
- `--topo-contact-map <BOOL>`: Enable contact map sanity check.
- `--topo-fold-integrity <BOOL>`: Enable fold integrity check.
- `--geom-vdw-scale <F>`: VDW scale for steric clashes.
- `--geom-max-clashes <N>`: Max allowed steric clashes.
- `--geom-max-severe-clashes <N>`: Max allowed severe clashes.
- `--geom-backbone-outlier-max <F>`: Backbone outlier fraction max.
- `--geom-void-fraction-max <F>`: Packing void fraction max.
- `--geom-unsat-polar-fraction-max <F>`: Unsatisfied buried polar fraction cap (default 0.35).
- `--geom-unsat-polar-max <N>`: Optional absolute cap on unsatisfied buried polar atoms (off by default).
- `--geom-min-hbonds <N>`: Minimum approximate HBonds.
- `--design-mode <scaffold|binder>`: Design mode.
- `--salvage-top-k <N>`: Salvage top-K candidates.
- `--salvage-min-len <N>`: Salvage minimum fragment length.
- `--salvage-min-score <F>`: Filter salvage candidates by minimum score.
- `--salvage-target-len <N>`: Salvage target length for scoring.
- `--salvage-max-loop-fraction <F>`: Salvage max loop fraction for scoring.
- `--salvage-min-loop-fraction <F>`: Salvage min loop fraction for scoring.
- `--emit-salvaged-pdb <DIR>`: Emit salvaged candidate PDBs into this directory.

Run `kira-protein-pruner run --help` to see defaults and full descriptions.

## Example use cases

- Screen AlphaFold outputs and reject models with poor geometry/topology.
- Identify scaffold-ready candidates and salvage compact fragments for redesign.

## Test data provenance

This directory contains protein structure files obtained from the
Protein Data Bank (PDB, https://www.rcsb.org).

PDB data are in the public domain (CC0 1.0).
Original authors retain attribution for experimental determination.

These files are included solely for testing and benchmarking purposes.

Root of the repository: 1AKI (hen egg-white lysozyme, X-ray 1.5 A), 6VSB
(SARS-CoV-2 spike, cryo-EM 3.5 A, PDB and mmCIF), 4V6X (human 80S
ribosome, cryo-EM). `tests/data/natives/`: 1UBQ (ubiquitin, X-ray
1.8 A), 1CRN (crambin, X-ray 1.5 A), 2CI2 (chymotrypsin inhibitor 2,
X-ray 2.0 A), 1AHO (scorpion toxin II, X-ray 0.96 A), used by the
native-structure guard in the integration tests.

## Publishing a release

The `publish.yml` workflow accepts a pushed version tag or a published GitHub
release. The tag must be `v` followed by the exact version in `Cargo.toml`.
The workflow checks the tagged source and Cargo package before publishing.
When a tag push and a GitHub release refer to the same version, the later run
checks crates.io and skips a version that was already published.
