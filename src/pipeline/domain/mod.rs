use anyhow::{Result, anyhow};
use serde::Serialize;
use std::path::PathBuf;

use crate::core::{Batch, RunReport, Stage};

const CONTACT_CUTOFF: f32 = 8.0;
const DEFAULT_MIN_DOMAIN_RESIDUES: usize = 80;
const DEFAULT_MIN_DENSITY: f32 = 0.02;

#[derive(Debug, Serialize, Clone, Copy, PartialEq, Eq)]
pub enum DomainClass {
    SingleDomain,
    MultiDomain,
}

#[derive(Debug, Serialize, Clone)]
pub struct DomainSpan {
    #[serde(rename = "chain", serialize_with = "serialize_chain_id")]
    pub chain_id: u8,
    pub start_res: usize,
    pub end_res: usize,
    pub residue_count: usize,
}

#[derive(Debug, Serialize, Clone)]
pub struct Stage2DomainStats {
    pub domain_count: usize,
    pub domains: Vec<DomainSpan>,
    pub domain_class: DomainClass,
}

pub struct Stage2Domain {
    min_domain_residues: usize,
    min_density: f32,
}

impl Stage2Domain {
    pub fn new(min_domain_residues: usize, min_density: f32) -> Self {
        Self {
            min_domain_residues,
            min_density,
        }
    }
}

impl Default for Stage2Domain {
    fn default() -> Self {
        Self {
            min_domain_residues: DEFAULT_MIN_DOMAIN_RESIDUES,
            min_density: DEFAULT_MIN_DENSITY,
        }
    }
}

impl Stage for Stage2Domain {
    fn name(&self) -> &'static str {
        "stage2_1_domain"
    }

    fn run(&self, _inputs: &[PathBuf], batch: &mut Batch, report: &mut RunReport) -> Result<()> {
        if report.entries.len() != batch.proteins.len() {
            return Err(anyhow!(
                "report entries ({}) do not match proteins ({})",
                report.entries.len(),
                batch.proteins.len()
            ));
        }
        if batch.bad_masks.len() != batch.proteins.len() {
            return Err(anyhow!("missing bad-region masks"));
        }

        for idx in 0..batch.proteins.len() {
            let (graph, stats) = {
                let mask = batch.bad_masks[idx].clone();
                let protein = batch.proteins[idx].clone();
                let graph = batch
                    .ensure_contact_graph_chain(idx, &protein, &mask, CONTACT_CUTOFF)
                    .clone();
                let stats = compute_domain_stats_with_graph(
                    &protein,
                    &mask,
                    &graph,
                    self.min_domain_residues,
                    self.min_density,
                )?;
                (graph, stats)
            };
            let _ = graph;
            report.entries[idx].stage2_1 = Some(stats);
        }

        Ok(())
    }
}

/// Legacy entry point — builds the contact graph itself.
pub(crate) fn compute_domain_stats(
    protein: &crate::core::Protein,
    mask: &[u8],
    min_domain_residues: usize,
    min_density: f32,
) -> Result<Stage2DomainStats> {
    if mask.len() != protein.n_res {
        return Err(anyhow!("bad mask length mismatch"));
    }
    let graph = crate::core::contact_graph::build_contact_graph(protein, mask, CONTACT_CUTOFF);
    compute_domain_stats_with_graph(protein, mask, &graph, min_domain_residues, min_density)
}

/// Preferred entry point: accepts a pre-built contact graph, eliminating
/// the O(N²) re-build that previously ran in every consumer of the same
/// 8-Å graph.
pub(crate) fn compute_domain_stats_with_graph(
    protein: &crate::core::Protein,
    mask: &[u8],
    graph: &[Vec<usize>],
    min_domain_residues: usize,
    min_density: f32,
) -> Result<Stage2DomainStats> {
    if mask.len() != protein.n_res {
        return Err(anyhow!("bad mask length mismatch"));
    }

    let chain_ranges = chain_ranges(protein);
    let mut visited = vec![false; protein.n_res];
    let mut domains = Vec::new();

    for (chain_id, start, end) in &chain_ranges {
        let mut i = *start;
        while i < *end {
            if visited[i] || mask[i] != 0 {
                i += 1;
                continue;
            }
            let mut stack = vec![i];
            visited[i] = true;
            let mut nodes = Vec::new();
            while let Some(node) = stack.pop() {
                nodes.push(node);
                for &nbr in &graph[node] {
                    if !visited[nbr] && mask[nbr] == 0 {
                        visited[nbr] = true;
                        stack.push(nbr);
                    }
                }
            }

            let residue_count = nodes.len();
            if residue_count >= min_domain_residues {
                let density = component_density(&graph, &nodes);
                if density >= min_density {
                    let (min_idx, max_idx) = min_max(&nodes);
                    let start_res = min_idx - *start;
                    let end_res = max_idx - *start;
                    domains.push(DomainSpan {
                        chain_id: *chain_id,
                        start_res,
                        end_res,
                        residue_count,
                    });
                }
            }
            i += 1;
        }
    }

    let domain_count = domains.len();
    let domain_class = if domain_count > 1 {
        DomainClass::MultiDomain
    } else {
        DomainClass::SingleDomain
    };

    Ok(Stage2DomainStats {
        domain_count,
        domains,
        domain_class,
    })
}

fn component_density(graph: &[Vec<usize>], nodes: &[usize]) -> f32 {
    if nodes.len() < 2 {
        return 0.0;
    }
    let mut in_comp = vec![false; graph.len()];
    for &idx in nodes {
        in_comp[idx] = true;
    }
    let mut edges = 0usize;
    for &i in nodes {
        for &j in &graph[i] {
            if j > i && in_comp[j] {
                edges += 1;
            }
        }
    }
    let possible = nodes.len() * (nodes.len() - 1) / 2;
    edges as f32 / possible as f32
}

fn min_max(nodes: &[usize]) -> (usize, usize) {
    let mut min_idx = usize::MAX;
    let mut max_idx = 0usize;
    for &idx in nodes {
        if idx < min_idx {
            min_idx = idx;
        }
        if idx > max_idx {
            max_idx = idx;
        }
    }
    (min_idx, max_idx)
}

fn chain_ranges(protein: &crate::core::Protein) -> Vec<(u8, usize, usize)> {
    let mut ranges = Vec::new();
    let mut start = 0usize;
    while start < protein.n_res {
        let chain_id = protein.chain_id[start];
        let mut end = start + 1;
        while end < protein.n_res && protein.chain_id[end] == chain_id {
            end += 1;
        }
        ranges.push((chain_id, start, end));
        start = end;
    }
    ranges
}

fn serialize_chain_id<S>(chain_id: &u8, serializer: S) -> Result<S::Ok, S::Error>
where
    S: serde::Serializer,
{
    let c = *chain_id as char;
    let s = c.to_string();
    serializer.serialize_str(&s)
}
