use anyhow::{Result, anyhow};
use rayon::prelude::*;
use serde::Serialize;
use std::path::PathBuf;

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
        let graphs: Vec<&Vec<Vec<usize>>> = batch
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
                    Some(graph.as_slice()),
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
    graph: Option<&[Vec<usize>]>,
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

    let emit_stats = std::env::var("KIRA_PROTEIN_PRUNER_STATS").is_ok();

    let mut graph_storage: Option<Vec<Vec<usize>>> = None;
    let contact_graph = if let Some(graph) = graph {
        graph
    } else {
        let start = std::time::Instant::now();
        graph_storage = Some(crate::core::contact_graph::build_contact_graph(
            protein,
            mask,
            CONTACT_CUTOFF,
        ));
        if emit_stats {
            eprintln!(
                "stage3_0_interface: contact_graph {:.3} ms",
                start.elapsed().as_secs_f64() * 1000.0
            );
        }
        graph_storage.as_deref().unwrap()
    };

    let grid_start = std::time::Instant::now();
    let grid = SpatialGrid::new(protein, mask, SURFACE_NEIGHBOR_DIST);
    if emit_stats {
        eprintln!(
            "stage3_0_interface: surface_grid {:.3} ms",
            grid_start.elapsed().as_secs_f64() * 1000.0
        );
    }

    let mut surface = vec![false; n];
    let mut surface_indices = Vec::new();
    for i in 0..n {
        if mask[i] != 0 {
            continue;
        }
        let contact_count = contact_graph[i].len();
        let nearest = grid.nearest_neighbor_dist(protein, mask, i, SURFACE_NEIGHBOR_DIST);
        if contact_count <= SURFACE_CONTACT_MAX || nearest > SURFACE_NEIGHBOR_DIST {
            surface[i] = true;
            surface_indices.push(i);
        }
    }

    let surface_residue_count = surface_indices.len();
    let surface_fraction = surface_residue_count as f32 / valid_count as f32;

    let patch_start = std::time::Instant::now();
    let patch_grid = SpatialGrid::new_surface(protein, &surface_indices, PATCH_CONTACT_CUTOFF);
    if emit_stats {
        eprintln!(
            "stage3_0_interface: patch_grid {:.3} ms",
            patch_start.elapsed().as_secs_f64() * 1000.0
        );
    }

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
            for nbr in patch_grid.neighbors_within(protein, node, PATCH_CONTACT_CUTOFF) {
                if surface[nbr] && !visited[nbr] {
                    visited[nbr] = true;
                    stack.push(nbr);
                }
            }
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

struct SpatialGrid {
    cell_size: f32,
    cells: rustc_hash::FxHashMap<(i32, i32, i32), Vec<usize>>,
}

impl SpatialGrid {
    fn new(protein: &crate::core::Protein, mask: &[u8], cell_size: f32) -> Self {
        let mut cells: rustc_hash::FxHashMap<(i32, i32, i32), Vec<usize>> =
            rustc_hash::FxHashMap::default();
        for i in 0..protein.n_res {
            if mask[i] != 0 {
                continue;
            }
            let key = cell_key(protein.ca_x[i], protein.ca_y[i], protein.ca_z[i], cell_size);
            cells.entry(key).or_default().push(i);
        }
        Self { cell_size, cells }
    }

    fn new_surface(protein: &crate::core::Protein, surface: &[usize], cell_size: f32) -> Self {
        let mut cells: rustc_hash::FxHashMap<(i32, i32, i32), Vec<usize>> =
            rustc_hash::FxHashMap::default();
        for &i in surface {
            let key = cell_key(protein.ca_x[i], protein.ca_y[i], protein.ca_z[i], cell_size);
            cells.entry(key).or_default().push(i);
        }
        Self { cell_size, cells }
    }

    fn nearest_neighbor_dist(
        &self,
        protein: &crate::core::Protein,
        mask: &[u8],
        idx: usize,
        max_dist: f32,
    ) -> f32 {
        let mut min_dist2 = max_dist * max_dist;
        let base = cell_key(
            protein.ca_x[idx],
            protein.ca_y[idx],
            protein.ca_z[idx],
            self.cell_size,
        );
        let chain_id = protein.chain_id[idx];
        for (dx, dy, dz) in neighbor_cells() {
            let key = (base.0 + dx, base.1 + dy, base.2 + dz);
            if let Some(indices) = self.cells.get(&key) {
                for &j in indices {
                    if j == idx || mask[j] != 0 || protein.chain_id[j] != chain_id {
                        continue;
                    }
                    let dx = protein.ca_x[j] - protein.ca_x[idx];
                    let dy = protein.ca_y[j] - protein.ca_y[idx];
                    let dz = protein.ca_z[j] - protein.ca_z[idx];
                    let dist2 = dx * dx + dy * dy + dz * dz;
                    if dist2 < min_dist2 {
                        min_dist2 = dist2;
                    }
                }
            }
        }
        min_dist2.sqrt()
    }

    fn neighbors_within(
        &self,
        protein: &crate::core::Protein,
        idx: usize,
        cutoff: f32,
    ) -> Vec<usize> {
        let cutoff2 = cutoff * cutoff;
        let base = cell_key(
            protein.ca_x[idx],
            protein.ca_y[idx],
            protein.ca_z[idx],
            self.cell_size,
        );
        let mut out = Vec::new();
        for (dx, dy, dz) in neighbor_cells() {
            let key = (base.0 + dx, base.1 + dy, base.2 + dz);
            if let Some(indices) = self.cells.get(&key) {
                for &j in indices {
                    if j == idx {
                        continue;
                    }
                    let dx = protein.ca_x[j] - protein.ca_x[idx];
                    let dy = protein.ca_y[j] - protein.ca_y[idx];
                    let dz = protein.ca_z[j] - protein.ca_z[idx];
                    let dist2 = dx * dx + dy * dy + dz * dz;
                    if dist2 <= cutoff2 {
                        out.push(j);
                    }
                }
            }
        }
        out
    }
}

fn cell_key(x: f32, y: f32, z: f32, cell: f32) -> (i32, i32, i32) {
    (
        (x / cell).floor() as i32,
        (y / cell).floor() as i32,
        (z / cell).floor() as i32,
    )
}

fn neighbor_cells() -> [(i32, i32, i32); 27] {
    let mut cells = [(0, 0, 0); 27];
    let mut idx = 0usize;
    for dx in -1..=1 {
        for dy in -1..=1 {
            for dz in -1..=1 {
                cells[idx] = (dx, dy, dz);
                idx += 1;
            }
        }
    }
    cells
}
