use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::structure_topology::StructureTopologyConfig;

#[derive(Debug, Serialize, Clone)]
pub struct FoldIntegrityReport {
    pub component_count: usize,
    pub largest_component_fraction: f32,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

/// Legacy entry point — builds the contact graph itself.
pub fn compute_fold_integrity(
    protein: &Protein,
    mask: &[u8],
    cfg: &StructureTopologyConfig,
) -> FoldIntegrityReport {
    let graph = crate::core::contact_graph::build_contact_graph(protein, mask, cfg.contact_cutoff);
    compute_fold_integrity_with_graph(protein, mask, &graph, cfg)
}

/// Preferred entry point: takes a pre-built CA-CA graph from the batch cache.
pub fn compute_fold_integrity_with_graph(
    protein: &Protein,
    mask: &[u8],
    graph: &[Vec<usize>],
    cfg: &StructureTopologyConfig,
) -> FoldIntegrityReport {
    let mut visited = vec![false; protein.n_res];
    let mut component_sizes = Vec::new();

    for i in 0..protein.n_res {
        if mask.get(i).copied().unwrap_or(1) != 0 || visited[i] {
            continue;
        }
        let mut stack = vec![i];
        visited[i] = true;
        let mut size = 0usize;
        while let Some(node) = stack.pop() {
            size += 1;
            for &nbr in &graph[node] {
                if mask.get(nbr).copied().unwrap_or(1) != 0 {
                    continue;
                }
                if cfg.fold_ignore_sequential {
                    if node.max(nbr) - node.min(nbr) <= 1 {
                        continue;
                    }
                }
                if !visited[nbr] {
                    visited[nbr] = true;
                    stack.push(nbr);
                }
            }
        }
        component_sizes.push(size);
    }

    let total = component_sizes.iter().sum::<usize>().max(1) as f32;
    let component_count = component_sizes.len();
    let largest = component_sizes.into_iter().max().unwrap_or(0) as f32;
    let largest_component_fraction = largest / total;
    let mut passes = true;
    let mut reject_reason = None;
    if component_count > 1 && largest_component_fraction < cfg.fold_largest_component_min {
        passes = false;
        reject_reason = Some("fold_integrity:disconnected".to_string());
    }

    FoldIntegrityReport {
        component_count,
        largest_component_fraction,
        passes_thresholds: passes,
        reject_reason,
    }
}
