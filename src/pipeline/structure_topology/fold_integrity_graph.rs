use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::structure_topology::StructureTopologyConfig;

#[derive(Debug, Serialize, Clone)]
pub struct FoldIntegrityReport {
    /// Connected components of the intra-chain contact graph, summed over
    /// chains. An intact n-chain assembly has exactly n.
    pub component_count: usize,
    /// Worst chain's largest component as a fraction of that chain's
    /// residues. 1.0 means every chain is one connected fold. The graph is
    /// intra-chain, so an assembly-wide fraction would be capped at
    /// `1 / n_chains` and reject every multimer; this per-chain value is
    /// what the gate uses.
    pub largest_component_fraction: f32,
    /// Chains with at least one unmasked residue.
    pub chain_count: usize,
    /// Worst chain's component count; 1 means that chain is connected.
    pub max_components_per_chain: usize,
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
    graph: &crate::core::contact_graph::ContactGraph,
    cfg: &StructureTopologyConfig,
) -> FoldIntegrityReport {
    let mut visited = vec![false; protein.n_res];
    // (chain id, component size) so the numbers can be folded per chain.
    let mut component_sizes: Vec<(u8, usize)> = Vec::new();

    for i in 0..protein.n_res {
        if mask.get(i).copied().unwrap_or(1) != 0 || visited[i] {
            continue;
        }
        let chain_id = protein.chain_id[i];
        let mut stack = vec![i];
        visited[i] = true;
        let mut size = 0usize;
        while let Some(node) = stack.pop() {
            size += 1;
            for nbr in graph.neighbors(node) {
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
        component_sizes.push((chain_id, size));
    }

    let component_count = component_sizes.len();

    // Fold the components per chain: largest / total for each chain, then
    // take the worst chain.
    let mut per_chain: std::collections::BTreeMap<u8, (usize, usize, usize)> =
        std::collections::BTreeMap::new();
    for &(chain_id, size) in &component_sizes {
        let e = per_chain.entry(chain_id).or_insert((0, 0, 0));
        e.0 += size;
        e.1 = e.1.max(size);
        e.2 += 1;
    }
    let chain_count = per_chain.len();
    let mut largest_component_fraction = if chain_count == 0 { 0.0 } else { 1.0f32 };
    let mut max_components_per_chain = 0usize;
    for (_, (total, largest, count)) in per_chain {
        let frac = largest as f32 / total.max(1) as f32;
        if frac < largest_component_fraction {
            largest_component_fraction = frac;
        }
        if count > max_components_per_chain {
            max_components_per_chain = count;
        }
    }

    let mut passes = true;
    let mut reject_reason = None;
    if max_components_per_chain > 1
        && largest_component_fraction < cfg.fold_largest_component_min
    {
        passes = false;
        reject_reason = Some("fold_integrity:disconnected".to_string());
    }

    FoldIntegrityReport {
        component_count,
        largest_component_fraction,
        chain_count,
        max_components_per_chain,
        passes_thresholds: passes,
        reject_reason,
    }
}
