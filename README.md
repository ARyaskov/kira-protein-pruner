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

### CUDA

Enable CUDA at build time and select the CUDA backend at runtime:

```bash
cargo build --features cuda
kira-protein-pruner run --input 1AKI.pdb --backend cuda
```

## Environment variables

- `KIRA_PROTEIN_PRUNER_STATS=1` prints per-stage timing in milliseconds.
- `KIRA_BT_TIMING=1` prints total execution time.

## CLI flags (run)

- `-i, --input <PATH>`: Input PDB or mmCIF file.
- `--report <PATH>`: Write JSON report to file (stdout if omitted).
- `--short`: Emit a compact, design-oriented JSON report.
- `--max-broken-bonds <N>`: Max broken CA-CA bonds allowed.
- `--backend <scalar|simd|cuda>`: Geometry backend.
- `--bad-expand <N>`: Bad region expansion (residues).
- `--bad-max-region <N>`: Reject if a bad region exceeds this length.
- `--stage2-rg-min <F>`: Stage2 Rg min multiplier.
- `--stage2-rg-max <F>`: Stage2 Rg max multiplier.
- `--stage2-min-contacts <F>`: Stage2 min contacts per residue.
- `--stage2-max-fragments <N>`: Stage2 max fragment count.
- `--stage2-hard-reject`: Stage2 hard reject.
- `--stage2-1 <BOOL>`: Enable Stage2.1 domain detection.
- `--stage2-1-min-domain-residues <N>`: Stage2.1 minimum domain size.
- `--stage2-1-min-density <F>`: Stage2.1 minimum internal contact density.
- `--stage2-5-min-helix <N>`: Stage2.5 min helix length.
- `--stage2-5-min-strand <N>`: Stage2.5 min strand length.
- `--stage2-5-max-loop-fraction <F>`: Stage2.5 max loop fraction.
- `--stage2-5-min-hlh <N>`: Stage2.5 min helix-loop-helix patterns.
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
- `--geom-unsat-polar-max <N>`: Unsatisfied polar max.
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
