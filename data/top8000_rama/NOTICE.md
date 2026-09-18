# Top8000 Ramachandran percentile contour grids

Source: Richardson Lab, Duke University —
<https://github.com/rlabduke/reference_data/tree/master/Top8000/Top8000_ramachandran_pct_contour_grids>

License: Creative Commons Attribution 4.0 International (see `LICENSE` in this
directory). The files are redistributed unmodified.

These are the six `rama8000-*.data` grids that MolProbity uses for
Ramachandran validation, one per residue class:

| File | Class | MolProbity allowed cutoff |
|---|---|---|
| `rama8000-general-noGPIVpreP.data` | general | 0.0005 |
| `rama8000-gly-sym.data` | glycine | 0.001 |
| `rama8000-cispro.data` | cis-proline | 0.002 |
| `rama8000-transpro.data` | trans-proline | 0.001 |
| `rama8000-prepro-noGP.data` | pre-proline | 0.001 |
| `rama8000-ileval-nopreP.data` | isoleucine / valine | 0.001 |

The favored cutoff is 0.02 for every class. Cutoffs are taken verbatim from
`mmtbx/validation/ramalyze.py` (`ramalyze.evalScore`) in cctbx.

Each grid is 180 × 180 bins of 2° over φ, ψ ∈ [−180°, 180°), wrapping. Cells
with zero density are omitted from the text files. `build.rs` packs the grids
into a dense binary table at compile time (`rama8000.bin` in `OUT_DIR`); the
crate never parses the text at run time.

References:

- Lovell S.C. et al., *Structure validation by Cα geometry: φ,ψ and Cβ
  deviation*, Proteins 2003, 50:437–450.
- Williams C.J. et al., *MolProbity: More and better reference data for
  improved all-atom structure validation*, Protein Science 2018, 27:293–315.
