use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::generative_output_sanity::GenerativeSanityConfig;
use std::collections::HashMap;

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
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            unsafe {
                return local_contacts_avx2(protein, mask, idx, radius);
            }
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            unsafe {
                return local_contacts_neon(protein, mask, idx, radius);
            }
        }
    }
    local_contacts_scalar(protein, mask, idx, radius)
}

fn local_contacts_scalar(protein: &Protein, mask: &[u8], idx: usize, radius: f32) -> usize {
    let r2 = radius * radius;
    let mut count = 0usize;
    let ax = protein.ca_x[idx];
    let ay = protein.ca_y[idx];
    let az = protein.ca_z[idx];
    let chain_id = protein.chain_id[idx];
    for j in 0..protein.n_res {
        if j == idx || mask.get(j).copied().unwrap_or(1) != 0 {
            continue;
        }
        if protein.chain_id[j] != chain_id {
            continue;
        }
        let dx = protein.ca_x[j] - ax;
        let dy = protein.ca_y[j] - ay;
        let dz = protein.ca_z[j] - az;
        let dist2 = dx * dx + dy * dy + dz * dz;
        if dist2 <= r2 {
            count += 1;
        }
    }
    count
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(unsafe_op_in_unsafe_fn)]
unsafe fn local_contacts_avx2(protein: &Protein, mask: &[u8], idx: usize, radius: f32) -> usize {
    use std::arch::x86_64::*;
    let r2 = radius * radius;
    let ax = _mm256_set1_ps(protein.ca_x[idx]);
    let ay = _mm256_set1_ps(protein.ca_y[idx]);
    let az = _mm256_set1_ps(protein.ca_z[idx]);
    let chain_id = protein.chain_id[idx];
    let mut count = 0usize;
    let n = protein.n_res;
    let mut j = 0usize;
    let mut dist2_buf = [0.0f32; 8];
    while j + 8 <= n {
        let x = _mm256_loadu_ps(protein.ca_x.as_ptr().add(j));
        let y = _mm256_loadu_ps(protein.ca_y.as_ptr().add(j));
        let z = _mm256_loadu_ps(protein.ca_z.as_ptr().add(j));
        let dx = _mm256_sub_ps(x, ax);
        let dy = _mm256_sub_ps(y, ay);
        let dz = _mm256_sub_ps(z, az);
        let dist2 = _mm256_add_ps(
            _mm256_mul_ps(dx, dx),
            _mm256_add_ps(_mm256_mul_ps(dy, dy), _mm256_mul_ps(dz, dz)),
        );
        _mm256_storeu_ps(dist2_buf.as_mut_ptr(), dist2);
        for lane in 0..8 {
            let idx_j = j + lane;
            if idx_j == idx || mask.get(idx_j).copied().unwrap_or(1) != 0 {
                continue;
            }
            if protein.chain_id[idx_j] != chain_id {
                continue;
            }
            if dist2_buf[lane] <= r2 {
                count += 1;
            }
        }
        j += 8;
    }
    while j < n {
        if j != idx && mask.get(j).copied().unwrap_or(1) == 0 && protein.chain_id[j] == chain_id {
            let dx = protein.ca_x[j] - protein.ca_x[idx];
            let dy = protein.ca_y[j] - protein.ca_y[idx];
            let dz = protein.ca_z[j] - protein.ca_z[idx];
            let dist2 = dx * dx + dy * dy + dz * dz;
            if dist2 <= r2 {
                count += 1;
            }
        }
        j += 1;
    }
    count
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
#[allow(unsafe_op_in_unsafe_fn)]
unsafe fn local_contacts_neon(protein: &Protein, mask: &[u8], idx: usize, radius: f32) -> usize {
    use std::arch::aarch64::*;
    let r2 = radius * radius;
    let ax = vdupq_n_f32(protein.ca_x[idx]);
    let ay = vdupq_n_f32(protein.ca_y[idx]);
    let az = vdupq_n_f32(protein.ca_z[idx]);
    let chain_id = protein.chain_id[idx];
    let mut count = 0usize;
    let n = protein.n_res;
    let mut j = 0usize;
    let mut dist2_buf = [0.0f32; 4];
    while j + 4 <= n {
        let x = vld1q_f32(protein.ca_x.as_ptr().add(j));
        let y = vld1q_f32(protein.ca_y.as_ptr().add(j));
        let z = vld1q_f32(protein.ca_z.as_ptr().add(j));
        let dx = vsubq_f32(x, ax);
        let dy = vsubq_f32(y, ay);
        let dz = vsubq_f32(z, az);
        let dist2 = vaddq_f32(
            vmulq_f32(dx, dx),
            vaddq_f32(vmulq_f32(dy, dy), vmulq_f32(dz, dz)),
        );
        vst1q_f32(dist2_buf.as_mut_ptr(), dist2);
        for lane in 0..4 {
            let idx_j = j + lane;
            if idx_j == idx || mask.get(idx_j).copied().unwrap_or(1) != 0 {
                continue;
            }
            if protein.chain_id[idx_j] != chain_id {
                continue;
            }
            if dist2_buf[lane] <= r2 {
                count += 1;
            }
        }
        j += 4;
    }
    while j < n {
        if j != idx && mask.get(j).copied().unwrap_or(1) == 0 && protein.chain_id[j] == chain_id {
            let dx = protein.ca_x[j] - protein.ca_x[idx];
            let dy = protein.ca_y[j] - protein.ca_y[idx];
            let dz = protein.ca_z[j] - protein.ca_z[idx];
            let dist2 = dx * dx + dy * dy + dz * dz;
            if dist2 <= r2 {
                count += 1;
            }
        }
        j += 1;
    }
    count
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
        let mut cells: HashMap<(i32, i32, i32), Vec<usize>> = HashMap::new();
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
