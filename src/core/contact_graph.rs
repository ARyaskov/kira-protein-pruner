#![allow(unsafe_op_in_unsafe_fn)]

use crate::core::Protein;
use std::collections::HashMap;

pub fn build_contact_graph(protein: &Protein, mask: &[u8], cutoff: f32) -> Vec<Vec<usize>> {
    build_contact_graph_with_chains(protein, mask, cutoff, true)
}

pub fn build_contact_graph_with_chains(
    protein: &Protein,
    mask: &[u8],
    cutoff: f32,
    same_chain: bool,
) -> Vec<Vec<usize>> {
    let n = protein.n_res;
    let mut graph = vec![Vec::new(); n];
    if n == 0 || mask.len() != n {
        return graph;
    }
    let cutoff2 = cutoff * cutoff;
    let cell_size = cutoff;
    let mut grid: HashMap<(i32, i32, i32), Vec<usize>> = HashMap::new();
    for i in 0..n {
        if mask[i] != 0 {
            continue;
        }
        let key = cell_key(protein.ca_x[i], protein.ca_y[i], protein.ca_z[i], cell_size);
        grid.entry(key).or_default().push(i);
    }

    for i in 0..n {
        if mask[i] != 0 {
            continue;
        }
        let chain_id = protein.chain_id[i];
        let ax = protein.ca_x[i];
        let ay = protein.ca_y[i];
        let az = protein.ca_z[i];
        let base = cell_key(ax, ay, az, cell_size);
        for (dx_cell, dy_cell, dz_cell) in neighbor_cells() {
            let key = (base.0 + dx_cell, base.1 + dy_cell, base.2 + dz_cell);
            if let Some(indices) = grid.get(&key) {
                process_indices_simd(
                    protein,
                    mask,
                    cutoff2,
                    i,
                    chain_id,
                    ax,
                    ay,
                    az,
                    indices.as_slice(),
                    same_chain,
                    &mut graph,
                );
            }
        }
    }
    graph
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

fn process_indices_simd(
    protein: &Protein,
    mask: &[u8],
    cutoff2: f32,
    i: usize,
    chain_id: u8,
    ax: f32,
    ay: f32,
    az: f32,
    indices: &[usize],
    same_chain: bool,
    graph: &mut [Vec<usize>],
) {
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            unsafe {
                return process_indices_avx2(
                    protein, mask, cutoff2, i, chain_id, ax, ay, az, indices, same_chain, graph,
                );
            }
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            unsafe {
                return process_indices_neon(
                    protein, mask, cutoff2, i, chain_id, ax, ay, az, indices, same_chain, graph,
                );
            }
        }
    }
    process_indices_scalar(
        protein, mask, cutoff2, i, chain_id, ax, ay, az, indices, same_chain, graph,
    );
}

fn process_indices_scalar(
    protein: &Protein,
    mask: &[u8],
    cutoff2: f32,
    i: usize,
    chain_id: u8,
    ax: f32,
    ay: f32,
    az: f32,
    indices: &[usize],
    same_chain: bool,
    graph: &mut [Vec<usize>],
) {
    for &j in indices {
        if j <= i || mask[j] != 0 {
            continue;
        }
        if same_chain && protein.chain_id[j] != chain_id {
            continue;
        }
        let dx = protein.ca_x[j] - ax;
        let dy = protein.ca_y[j] - ay;
        let dz = protein.ca_z[j] - az;
        let dist2 = dx * dx + dy * dy + dz * dz;
        if dist2 < cutoff2 {
            graph[i].push(j);
            graph[j].push(i);
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn process_indices_avx2(
    protein: &Protein,
    mask: &[u8],
    cutoff2: f32,
    i: usize,
    chain_id: u8,
    ax: f32,
    ay: f32,
    az: f32,
    indices: &[usize],
    same_chain: bool,
    graph: &mut [Vec<usize>],
) {
    use std::arch::x86_64::*;
    let mut buf_x = [0.0f32; 8];
    let mut buf_y = [0.0f32; 8];
    let mut buf_z = [0.0f32; 8];
    let mut buf_idx = [0usize; 8];
    let mut lanes = 0usize;

    for &j in indices {
        if j <= i || mask[j] != 0 {
            continue;
        }
        if same_chain && protein.chain_id[j] != chain_id {
            continue;
        }
        buf_x[lanes] = protein.ca_x[j];
        buf_y[lanes] = protein.ca_y[j];
        buf_z[lanes] = protein.ca_z[j];
        buf_idx[lanes] = j;
        lanes += 1;
        if lanes == 8 {
            let axv = _mm256_set1_ps(ax);
            let ayv = _mm256_set1_ps(ay);
            let azv = _mm256_set1_ps(az);
            let bx = _mm256_loadu_ps(buf_x.as_ptr());
            let by = _mm256_loadu_ps(buf_y.as_ptr());
            let bz = _mm256_loadu_ps(buf_z.as_ptr());
            let dx = _mm256_sub_ps(bx, axv);
            let dy = _mm256_sub_ps(by, ayv);
            let dz = _mm256_sub_ps(bz, azv);
            let dist2 = _mm256_add_ps(
                _mm256_add_ps(_mm256_mul_ps(dx, dx), _mm256_mul_ps(dy, dy)),
                _mm256_mul_ps(dz, dz),
            );
            let mut dist2_buf = [0.0f32; 8];
            _mm256_storeu_ps(dist2_buf.as_mut_ptr(), dist2);
            for lane in 0..8 {
                if dist2_buf[lane] < cutoff2 {
                    let j_idx = buf_idx[lane];
                    graph[i].push(j_idx);
                    graph[j_idx].push(i);
                }
            }
            lanes = 0;
        }
    }

    for lane in 0..lanes {
        let dx = buf_x[lane] - ax;
        let dy = buf_y[lane] - ay;
        let dz = buf_z[lane] - az;
        let dist2 = dx * dx + dy * dy + dz * dz;
        if dist2 < cutoff2 {
            let j_idx = buf_idx[lane];
            graph[i].push(j_idx);
            graph[j_idx].push(i);
        }
    }
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn process_indices_neon(
    protein: &Protein,
    mask: &[u8],
    cutoff2: f32,
    i: usize,
    chain_id: u8,
    ax: f32,
    ay: f32,
    az: f32,
    indices: &[usize],
    same_chain: bool,
    graph: &mut [Vec<usize>],
) {
    use std::arch::aarch64::*;
    let mut buf_x = [0.0f32; 4];
    let mut buf_y = [0.0f32; 4];
    let mut buf_z = [0.0f32; 4];
    let mut buf_idx = [0usize; 4];
    let mut lanes = 0usize;

    for &j in indices {
        if j <= i || mask[j] != 0 {
            continue;
        }
        if same_chain && protein.chain_id[j] != chain_id {
            continue;
        }
        buf_x[lanes] = protein.ca_x[j];
        buf_y[lanes] = protein.ca_y[j];
        buf_z[lanes] = protein.ca_z[j];
        buf_idx[lanes] = j;
        lanes += 1;
        if lanes == 4 {
            let axv = vdupq_n_f32(ax);
            let ayv = vdupq_n_f32(ay);
            let azv = vdupq_n_f32(az);
            let bx = vld1q_f32(buf_x.as_ptr());
            let by = vld1q_f32(buf_y.as_ptr());
            let bz = vld1q_f32(buf_z.as_ptr());
            let dx = vsubq_f32(bx, axv);
            let dy = vsubq_f32(by, ayv);
            let dz = vsubq_f32(bz, azv);
            let dist2 = vaddq_f32(
                vaddq_f32(vmulq_f32(dx, dx), vmulq_f32(dy, dy)),
                vmulq_f32(dz, dz),
            );
            let mut dist2_buf = [0.0f32; 4];
            vst1q_f32(dist2_buf.as_mut_ptr(), dist2);
            for lane in 0..4 {
                if dist2_buf[lane] < cutoff2 {
                    let j_idx = buf_idx[lane];
                    graph[i].push(j_idx);
                    graph[j_idx].push(i);
                }
            }
            lanes = 0;
        }
    }

    for lane in 0..lanes {
        let dx = buf_x[lane] - ax;
        let dy = buf_y[lane] - ay;
        let dz = buf_z[lane] - az;
        let dist2 = dx * dx + dy * dy + dz * dz;
        if dist2 < cutoff2 {
            let j_idx = buf_idx[lane];
            graph[i].push(j_idx);
            graph[j_idx].push(i);
        }
    }
}
