use serde::Serialize;

use crate::core::Protein;
use crate::core::cell_list::CellList;
use crate::pipeline::generative_output_sanity::GenerativeSanityConfig;

const SURFACE_NEIGHBOR_DIST: f32 = 10.0;
const PATCH_DIST: f32 = 8.0;
/// Surface residues needed before the hydrophobic fraction gate applies.
const MIN_SURFACE_FOR_FRACTION: usize = 20;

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
    let counts =
        crate::core::neighbors::ca_neighbor_counts(protein, mask, SURFACE_NEIGHBOR_DIST, true);

    for i in 0..n {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        let neighbors = counts[i] as usize;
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

    let grid = CellList::build(
        &protein.ca_x,
        &protein.ca_y,
        &protein.ca_z,
        |i| surface[i],
        PATCH_DIST,
    );
    let patch_dist2 = PATCH_DIST * PATCH_DIST;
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
            grid.for_each_candidate(
                protein.ca_x[node],
                protein.ca_y[node],
                protein.ca_z[node],
                |p, d2| {
                    let nbr = grid.idx[p] as usize;
                    if nbr == node || d2 > patch_dist2 {
                        return;
                    }
                    if !visited[nbr] && surface[nbr] && is_hydrophobic(protein.aa[nbr]) {
                        visited[nbr] = true;
                        stack.push(nbr);
                    }
                },
            );
        }
        if count > largest {
            largest = count;
        }
    }

    // The fraction is only meaningful over a real surface; with the CA
    // neighbour proxy a small protein may have a handful of surface
    // residues, and two hydrophobic ones out of four are not a patch.
    let mut reject_code = None;
    let fraction_gate = surface_indices.len() >= MIN_SURFACE_FOR_FRACTION
        && hydrophobic_fraction >= cfg.max_hydrophobic_fraction;
    if largest >= cfg.max_hydrophobic_patch || fraction_gate {
        reject_code = Some("gen_sanity:hydrophobic_patch".to_string());
    }

    HydrophobicPatchReport {
        largest_patch_size: largest,
        hydrophobic_surface_fraction: hydrophobic_fraction,
        reject_code,
    }
}

fn is_hydrophobic(aa: u8) -> bool {
    matches!(aa, 0 | 4 | 7 | 9 | 10 | 17 | 18 | 19)
}
