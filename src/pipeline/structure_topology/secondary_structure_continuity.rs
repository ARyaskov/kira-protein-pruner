//! Secondary-structure continuity: are the helices and strands long enough
//! to be real, or is the assignment a scatter of one- and two-residue
//! fragments?
//!
//! With DSSP as the assigner, three classes are short *by definition* and
//! must not be counted against a structure:
//!
//!   * **B**, isolated β-bridge — one residue, always.
//!   * **G**, 3₁₀-helix — three residues per turn, typically 3–4 long.
//!   * **I**, π-helix — rare and short.
//!
//! Every native protein carries a few of these; lysozyme 1AKI has seven
//! isolated bridges and one 3₁₀ helix. Treating them as "fragmented
//! secondary structure" rejected the reference structure. The length gate
//! therefore applies to α-helix (H) and extended strand (E) only; the short
//! classes are counted and reported separately.
//!
//! When the CA heuristic assigned the labels (no eight-state codes), the
//! original behaviour applies: every helix and strand run is checked.

use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::secondary::dssp::DsspCode;
use crate::pipeline::structure_topology::StructureTopologyConfig;

#[derive(Debug, Serialize, Clone)]
pub struct SecondaryContinuityReport {
    /// α-helix runs shorter than `helix_min_len`.
    pub short_helix_segments: usize,
    /// Extended-strand runs shorter than `sheet_min_len`.
    pub short_sheet_segments: usize,
    /// Isolated β-bridges (DSSP `B`). Informational; never a reject.
    pub isolated_bridges: usize,
    /// 3₁₀- and π-helix runs (DSSP `G`/`I`). Informational; never a reject.
    pub short_helix_classes: usize,
    /// `(start, end, label)` of up to five offending runs, internal indices.
    pub worst_segments: Vec<(usize, usize, u8)>,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

pub fn compute_secondary_continuity(
    protein: &Protein,
    mask: &[u8],
    cfg: &StructureTopologyConfig,
) -> SecondaryContinuityReport {
    let assignment = crate::pipeline::secondary::assign_secondary(protein, mask);
    compute_secondary_continuity_with(protein, mask, &assignment, cfg)
}

/// Continuity check on a precomputed assignment.
pub fn compute_secondary_continuity_with(
    protein: &Protein,
    mask: &[u8],
    assignment: &crate::pipeline::secondary::SecondaryAssignment,
    cfg: &StructureTopologyConfig,
) -> SecondaryContinuityReport {
    let labels = &assignment.labels;
    let codes = assignment.codes.as_ref();

    let mut short_helix_segments = 0usize;
    let mut short_sheet_segments = 0usize;
    let mut isolated_bridges = 0usize;
    let mut short_helix_classes = 0usize;
    let mut worst_segments = Vec::new();

    let mut i = 0usize;
    while i < labels.len() {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            i += 1;
            continue;
        }
        let label = labels[i];
        if label == 0 {
            i += 1;
            continue;
        }
        let chain_id = protein.chain_id[i];
        let start = i;
        let mut len = 1usize;
        i += 1;
        while i < labels.len()
            && labels[i] == label
            && protein.chain_id[i] == chain_id
            && mask.get(i).copied().unwrap_or(1) == 0
        {
            len += 1;
            i += 1;
        }
        let end = start + len - 1;

        // With DSSP codes, a run made entirely of the intrinsically short
        // classes is not a fragment: it is what those classes look like.
        if let Some(codes) = codes {
            let all_short_class = (start..=end).all(|k| {
                matches!(codes[k], DsspCode::B | DsspCode::G | DsspCode::I)
            });
            if all_short_class {
                if label == 2 {
                    isolated_bridges += 1;
                } else {
                    short_helix_classes += 1;
                }
                continue;
            }
        }

        let min_len = if label == 1 {
            cfg.helix_min_len
        } else {
            cfg.sheet_min_len
        };
        if len < min_len {
            if label == 1 {
                short_helix_segments += 1;
            } else {
                short_sheet_segments += 1;
            }
            if worst_segments.len() < 5 {
                worst_segments.push((start, end, label));
            }
        }
    }

    let mut passes = true;
    let mut reject_reason = None;
    if short_helix_segments + short_sheet_segments > 0 {
        passes = false;
        reject_reason = Some("secondary_structure:fragmented".to_string());
    }

    SecondaryContinuityReport {
        short_helix_segments,
        short_sheet_segments,
        isolated_bridges,
        short_helix_classes,
        worst_segments,
        passes_thresholds: passes,
        reject_reason,
    }
}
