use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::structure_topology::StructureTopologyConfig;

#[derive(Debug, Serialize, Clone)]
pub struct SecondaryContinuityReport {
    pub short_helix_segments: usize,
    pub short_sheet_segments: usize,
    pub worst_segments: Vec<(usize, usize, u8)>,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

pub fn compute_secondary_continuity(
    protein: &Protein,
    mask: &[u8],
    cfg: &StructureTopologyConfig,
) -> SecondaryContinuityReport {
    let labels = crate::pipeline::secondary::compute_secondary_labels(protein, mask);
    let mut short_helix_segments = 0usize;
    let mut short_sheet_segments = 0usize;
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
                worst_segments.push((start, start + len - 1, label));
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
        worst_segments,
        passes_thresholds: passes,
        reject_reason,
    }
}
