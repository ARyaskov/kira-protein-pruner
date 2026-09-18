use anyhow::{Result, anyhow};
use rayon::prelude::*;
use serde::Serialize;
use std::path::PathBuf;

use crate::core::cell_list::CellList;
use crate::core::{Batch, RunReport, Stage};
use crate::pipeline::interface::{InterfaceConfig, InterfaceReport, run_interface_stage};

const CONTACT_CUTOFF: f32 = 8.0;
const SURFACE_CONTACT_MAX: usize = 4;
const SURFACE_NEIGHBOR_DIST: f32 = 10.0;
const PATCH_CONTACT_CUTOFF: f32 = 9.0;
const MIN_PATCH_RESIDUES: usize = 12;
const PATCH_AREA_SCALE: f32 = 120.0;

#[derive(Debug, Serialize, Clone)]
pub struct InterfacePatch {
    pub residue_count: usize,
    pub area_proxy_score: f32,
    pub centroid: [f32; 3],
}

#[derive(Debug, Serialize, Clone)]
pub struct Stage3InterfaceStats {
    pub surface_residue_count: usize,
    pub surface_fraction: f32,
    pub interface_patches: Vec<InterfacePatch>,
    pub has_candidate_interface: bool,
    pub interface_filters: Option<InterfaceReport>,
}

pub struct Stage3Interface {
    interface_cfg: Option<InterfaceConfig>,
}

impl Stage3Interface {
    pub fn new() -> Self {
        Self {
            interface_cfg: None,
        }
    }

    pub fn with_interface_filters(cfg: InterfaceConfig) -> Self {
        Self {
            interface_cfg: Some(cfg),
        }
    }
}

impl Stage for Stage3Interface {
    fn name(&self) -> &'static str {
        "stage3_0_interface"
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
            let protein = batch.proteins[idx].clone();
            let mask = batch.bad_masks[idx].clone();
            let _ = batch.ensure_contact_graph_chain(idx, &protein, &mask, CONTACT_CUTOFF);
        }

        let cfg = self.interface_cfg.as_ref();
        let graphs: Vec<&crate::core::contact_graph::ContactGraph> = batch
            .contact_graph_chain
            .iter()
            .map(|g| g.as_ref().expect("populated above"))
            .collect();
        let results: Vec<Result<Stage3InterfaceStats>> = batch
            .proteins
            .par_iter()
            .zip(batch.bad_masks.par_iter())
            .zip(graphs.par_iter())
            .map(|((protein, mask), graph)| {
                compute_interface_stats_with_graph(
                    protein,
                    mask,
                    Some(graph),
                    cfg,
                )
            })
            .collect();
        for (idx, stats) in results.into_iter().enumerate() {
            report.entries[idx].stage3_0 = Some(stats?);
        }

        Ok(())
    }
}

pub(crate) fn compute_interface_stats(
    protein: &crate::core::Protein,
    mask: &[u8],
) -> Result<Stage3InterfaceStats> {
    compute_interface_stats_with_graph(protein, mask, None, None)
}

pub(crate) fn compute_interface_stats_with_graph(
    protein: &crate::core::Protein,
    mask: &[u8],
    graph: Option<&crate::core::contact_graph::ContactGraph>,
    interface_cfg: Option<&InterfaceConfig>,
) -> Result<Stage3InterfaceStats> {
    if mask.len() != protein.n_res {
        return Err(anyhow!("bad mask length mismatch"));
    }
    let n = protein.n_res;
    let valid_count = mask.iter().filter(|v| **v == 0).count();
    if valid_count == 0 {
        return Ok(Stage3InterfaceStats {
            surface_residue_count: 0,
            surface_fraction: 0.0,
            interface_patches: Vec::new(),
            has_candidate_interface: false,
            interface_filters: interface_cfg
                .filter(|cfg| cfg.enable_interface_stage)
                .map(|cfg| run_interface_stage(protein, mask, cfg)),
        });
    }

    let emit_stats = crate::core::stats::enabled();

    let graph_storage;
    let contact_graph = if let Some(graph) = graph {
        graph
    } else {
        let start = std::time::Instant::now();
        graph_storage = crate::core::contact_graph::build_contact_graph(protein, mask, CONTACT_CUTOFF);
        if emit_stats {
            eprintln!(
                "stage3_0_interface: contact_graph {:.3} ms",
                start.elapsed().as_secs_f64() * 1000.0
            );
        }
        &graph_storage
    };

    let grid = CellList::build(
        &protein.ca_x,
        &protein.ca_y,
        &protein.ca_z,
        |i| mask[i] == 0,
        SURFACE_NEIGHBOR_DIST,
    );
    let grid_chains: Vec<u8> = grid.idx.iter().map(|&j| protein.chain_id[j as usize]).collect();

    let mut surface = vec![false; n];
    let mut surface_indices = Vec::new();
    for i in 0..n {
        if mask[i] != 0 {
            continue;
        }
        let contact_count = contact_graph.degree(i);
        // Closest same-chain CA within the search distance, or the search
        // distance itself when there is none.
        let mut min_dist2 = SURFACE_NEIGHBOR_DIST * SURFACE_NEIGHBOR_DIST;
        grid.for_each_candidate(protein.ca_x[i], protein.ca_y[i], protein.ca_z[i], |p, d2| {
            if grid.idx[p] as usize != i && grid_chains[p] == protein.chain_id[i] && d2 < min_dist2 {
                min_dist2 = d2;
            }
        });
        let nearest = min_dist2.sqrt();
        if contact_count <= SURFACE_CONTACT_MAX || nearest > SURFACE_NEIGHBOR_DIST {
            surface[i] = true;
            surface_indices.push(i);
        }
    }

    let surface_residue_count = surface_indices.len();
    let surface_fraction = surface_residue_count as f32 / valid_count as f32;

    let patch_grid = CellList::build(
        &protein.ca_x,
        &protein.ca_y,
        &protein.ca_z,
        |i| surface[i],
        PATCH_CONTACT_CUTOFF,
    );
    let patch_cutoff2 = PATCH_CONTACT_CUTOFF * PATCH_CONTACT_CUTOFF;

    let mut visited = vec![false; n];
    let mut interface_patches = Vec::new();
    for &start in &surface_indices {
        if visited[start] {
            continue;
        }
        let mut stack = vec![start];
        visited[start] = true;
        let mut nodes = Vec::new();
        while let Some(node) = stack.pop() {
            nodes.push(node);
            patch_grid.for_each_candidate(
                protein.ca_x[node],
                protein.ca_y[node],
                protein.ca_z[node],
                |p, d2| {
                    let nbr = patch_grid.idx[p] as usize;
                    if nbr != node && d2 <= patch_cutoff2 && surface[nbr] && !visited[nbr] {
                        visited[nbr] = true;
                        stack.push(nbr);
                    }
                },
            );
        }
        if nodes.len() >= MIN_PATCH_RESIDUES {
            let centroid = centroid_coords(protein, &nodes);
            let area_proxy_score = (nodes.len() as f32 / PATCH_AREA_SCALE).clamp(0.0, 1.0);
            interface_patches.push(InterfacePatch {
                residue_count: nodes.len(),
                area_proxy_score,
                centroid,
            });
        }
    }

    let has_candidate_interface = interface_patches.iter().any(|p| p.residue_count >= 20);

    Ok(Stage3InterfaceStats {
        surface_residue_count,
        surface_fraction,
        interface_patches,
        has_candidate_interface,
        interface_filters: interface_cfg
            .filter(|cfg| cfg.enable_interface_stage)
            .map(|cfg| run_interface_stage(protein, mask, cfg)),
    })
}

fn centroid_coords(protein: &crate::core::Protein, nodes: &[usize]) -> [f32; 3] {
    let mut sum_x = 0.0f32;
    let mut sum_y = 0.0f32;
    let mut sum_z = 0.0f32;
    for &idx in nodes {
        sum_x += protein.ca_x[idx];
        sum_y += protein.ca_y[idx];
        sum_z += protein.ca_z[idx];
    }
    let inv = 1.0f32 / nodes.len().max(1) as f32;
    [sum_x * inv, sum_y * inv, sum_z * inv]
}
