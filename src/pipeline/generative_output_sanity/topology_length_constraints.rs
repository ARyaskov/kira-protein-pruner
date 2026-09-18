use serde::Serialize;

use crate::core::{Protein, contact_graph};
use crate::pipeline::generative_output_sanity::{DesignConstraints, GenerativeSanityConfig};

const CONTACT_CUTOFF: f32 = 8.0;

#[derive(Debug, Serialize, Clone)]
pub struct TopologyLengthReport {
    pub length: usize,
    pub estimated_domain_count: usize,
    pub reject_code: Option<String>,
}

pub fn compute_topology_length_constraints(
    protein: &Protein,
    mask: &[u8],
    constraints: &DesignConstraints,
    cfg: &GenerativeSanityConfig,
) -> TopologyLengthReport {
    let length = protein.n_res;

    let mut reject_code = None;
    if let Some(min_len) = constraints.expected_min_len.or(cfg.min_len) {
        if length < min_len {
            reject_code = Some("gen_sanity:length_mismatch".to_string());
        }
    }
    if reject_code.is_none() {
        if let Some(max_len) = constraints.expected_max_len.or(cfg.max_len) {
            if length > max_len {
                reject_code = Some("gen_sanity:length_mismatch".to_string());
            }
        }
    }

    let mut domain_count = 1usize;
    if constraints.expected_domain_count.is_some() {
        let graph =
            contact_graph::build_contact_graph_with_chains(protein, mask, CONTACT_CUTOFF, true);
        domain_count = count_components_without_sequential(protein, mask, &graph);
        if let Some(expected) = constraints.expected_domain_count {
            if domain_count != expected {
                reject_code = Some("gen_sanity:topology_mismatch".to_string());
            }
        }
    }

    TopologyLengthReport {
        length,
        estimated_domain_count: domain_count,
        reject_code,
    }
}

fn count_components_without_sequential(
    protein: &Protein,
    mask: &[u8],
    graph: &crate::core::contact_graph::ContactGraph,
) -> usize {
    let n = protein.n_res;
    let mut visited = vec![false; n];
    let mut components = 0usize;
    for i in 0..n {
        if mask.get(i).copied().unwrap_or(1) != 0 || visited[i] {
            continue;
        }
        components += 1;
        let mut stack = vec![i];
        visited[i] = true;
        while let Some(node) = stack.pop() {
            for nbr in graph.neighbors(node) {
                if protein.chain_id[node] != protein.chain_id[nbr] {
                    continue;
                }
                if (node as isize - nbr as isize).abs() <= 1 {
                    continue;
                }
                if mask.get(nbr).copied().unwrap_or(1) != 0 || visited[nbr] {
                    continue;
                }
                visited[nbr] = true;
                stack.push(nbr);
            }
        }
    }
    components.max(1)
}
