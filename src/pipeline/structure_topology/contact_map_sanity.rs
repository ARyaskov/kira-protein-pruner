use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::structure_topology::StructureTopologyConfig;

#[derive(Debug, Serialize, Clone)]
pub struct ContactMapReport {
    pub total_contacts: usize,
    pub long_range_contacts: usize,
    pub long_range_fraction: f32,
    pub long_range_per_residue: f32,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

/// Legacy entry point — builds the contact graph itself.
pub fn compute_contact_map_sanity(
    protein: &Protein,
    mask: &[u8],
    cfg: &StructureTopologyConfig,
) -> ContactMapReport {
    let graph = crate::core::contact_graph::build_contact_graph(protein, mask, cfg.contact_cutoff);
    compute_contact_map_sanity_with_graph(protein, mask, &graph, cfg)
}

/// Preferred entry point: takes a pre-built CA-CA graph from the batch cache.
pub fn compute_contact_map_sanity_with_graph(
    protein: &Protein,
    mask: &[u8],
    graph: &crate::core::contact_graph::ContactGraph,
    cfg: &StructureTopologyConfig,
) -> ContactMapReport {
    let mut total_contacts = 0usize;
    let mut long_range_contacts = 0usize;
    for i in 0..graph.n_res() {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        for j in graph.neighbors(i) {
            if j > i {
                total_contacts += 1;
                if j - i >= cfg.long_range_sep {
                    long_range_contacts += 1;
                }
            }
        }
    }
    let n_res = protein.n_res.max(1) as f32;
    let long_range_fraction = if total_contacts > 0 {
        long_range_contacts as f32 / total_contacts as f32
    } else {
        0.0
    };
    let long_range_per_residue = long_range_contacts as f32 / n_res;
    let mut passes = true;
    let mut reject_reason = None;
    if long_range_per_residue < cfg.min_long_range_per_residue {
        passes = false;
        reject_reason = Some("contact_map:insufficient_long_range".to_string());
    }

    ContactMapReport {
        total_contacts,
        long_range_contacts,
        long_range_fraction,
        long_range_per_residue,
        passes_thresholds: passes,
        reject_reason,
    }
}
