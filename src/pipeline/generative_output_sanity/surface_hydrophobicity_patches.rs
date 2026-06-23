use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::generative_output_sanity::GenerativeSanityConfig;
use rustc_hash::FxHashMap as HashMap;

const SURFACE_NEIGHBOR_DIST: f32 = 10.0;
const PATCH_DIST: f32 = 8.0;

#[derive(Debug, Serialize, Clone)]
pub struct HydrophobicPatchReport {
    pub largest_patch_size: usize,
    pub hydrophobic_surface_fraction: f32,
    pub reject_code: Option<String>,
}

pub fn compute_surface_hydrophobicity_patches(
    protein: &Protein,
    mask: &[u8],
    cfg: &GenerativeSanityConfig,
) -> HydrophobicPatchReport {
    let n = protein.n_res;
    let mut surface = vec![false; n];
    let mut surface_indices = Vec::new();
    let mut hydrophobic_surface = 0usize;

    for i in 0..n {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        let neighbors = local_contacts(protein, mask, i, SURFACE_NEIGHBOR_DIST);
        if neighbors <= cfg.surface_neighbor_max {
            surface[i] = true;
            surface_indices.push(i);
            if is_hydrophobic(protein.aa[i]) {
                hydrophobic_surface += 1;
            }
        }
    }

    let surface_total = surface_indices.len().max(1);
    let hydrophobic_fraction = hydrophobic_surface as f32 / surface_total as f32;

    let grid = SpatialGrid::new_surface(protein, &surface_indices, PATCH_DIST);
    let mut visited = vec![false; n];
    let mut largest = 0usize;
    for &start in &surface_indices {
        if visited[start] || !is_hydrophobic(protein.aa[start]) {
            continue;
        }
        let mut stack = vec![start];
        visited[start] = true;
        let mut count = 0usize;
        while let Some(node) = stack.pop() {
            if !surface[node] || !is_hydrophobic(protein.aa[node]) {
                continue;
            }
            count += 1;
            for nbr in grid.neighbors_within(protein, node, PATCH_DIST) {
                if !visited[nbr] && surface[nbr] && is_hydrophobic(protein.aa[nbr]) {
                    visited[nbr] = true;
                    stack.push(nbr);
                }
            }
        }
        if count > largest {
            largest = count;
        }
    }

    let mut reject_code = None;
    if largest >= cfg.max_hydrophobic_patch || hydrophobic_fraction >= cfg.max_hydrophobic_fraction
    {
        reject_code = Some("gen_sanity:hydrophobic_patch".to_string());
    }

    HydrophobicPatchReport {
        largest_patch_size: largest,
        hydrophobic_surface_fraction: hydrophobic_fraction,
        reject_code,
    }
}

fn local_contacts(protein: &Protein, mask: &[u8], idx: usize, radius: f32) -> usize {
    crate::core::simd::local_contacts::count_local_contacts_same_chain(protein, mask, idx, radius)
}

fn is_hydrophobic(aa: u8) -> bool {
    matches!(aa, 0 | 4 | 7 | 9 | 10 | 17 | 18 | 19)
}

struct SpatialGrid {
    cell_size: f32,
    cells: HashMap<(i32, i32, i32), Vec<usize>>,
}

impl SpatialGrid {
    fn new_surface(protein: &Protein, surface: &[usize], cell_size: f32) -> Self {
        let mut cells: HashMap<(i32, i32, i32), Vec<usize>> = HashMap::default();
        for &i in surface {
            let key = cell_key(protein.ca_x[i], protein.ca_y[i], protein.ca_z[i], cell_size);
            cells.entry(key).or_default().push(i);
        }
        Self { cell_size, cells }
    }

    fn neighbors_within(&self, protein: &Protein, idx: usize, cutoff: f32) -> Vec<usize> {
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
