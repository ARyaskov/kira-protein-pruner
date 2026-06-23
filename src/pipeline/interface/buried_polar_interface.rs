
use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::interface::InterfaceConfig;

const HBOND_MAX_DIST: f32 = 3.5;
const BURIED_NEIGHBOR_DIST: f32 = 8.0;
const BURIED_NEIGHBOR_MIN: usize = 10;

#[derive(Debug, Serialize, Clone)]
pub struct BuriedPolarInterfaceReport {
    pub unsatisfied_buried_polar_count: usize,
    pub interface_residue_count: usize,
    pub fraction_per_interface_residue: f32,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

/// Preferred entry point: reuse the shared `InterfaceContext` for the
/// interface mask. Buried-ness and H-bond detection still need protein
/// coordinates, so we keep `protein`/`mask` as parameters.
pub fn compute_buried_polar_interface_from_ctx(
    protein: &Protein,
    mask: &[u8],
    cfg: &InterfaceConfig,
    ctx: &crate::pipeline::interface::InterfaceContext,
) -> BuriedPolarInterfaceReport {
    let interface_residue_count = ctx.n_interface_residues();
    if interface_residue_count == 0 {
        return BuriedPolarInterfaceReport {
            unsatisfied_buried_polar_count: 0,
            interface_residue_count: 0,
            fraction_per_interface_residue: 0.0,
            passes_thresholds: true,
            reject_reason: None,
        };
    }

    let mut unsatisfied = 0usize;
    for i in 0..protein.n_res {
        if !ctx.interface_mask[i] {
            continue;
        }
        if !is_buried(protein, mask, i) {
            continue;
        }
        if !has_cross_chain_hbond(protein, mask, i, &ctx.interface_mask) {
            unsatisfied += 1;
        }
    }

    let fraction = unsatisfied as f32 / interface_residue_count as f32;
    let mut passes = true;
    let mut reject_reason = None;
    if unsatisfied > cfg.max_unsat_polar {
        passes = false;
        reject_reason = Some("interface_polar:unsatisfied".to_string());
    }

    BuriedPolarInterfaceReport {
        unsatisfied_buried_polar_count: unsatisfied,
        interface_residue_count,
        fraction_per_interface_residue: fraction,
        passes_thresholds: passes,
        reject_reason,
    }
}

/// Legacy entry point — builds the context itself.
pub fn compute_buried_polar_interface(
    protein: &Protein,
    mask: &[u8],
    cfg: &InterfaceConfig,
) -> BuriedPolarInterfaceReport {
    let ctx = crate::pipeline::interface::InterfaceContext::build(protein, mask, cfg.contact_cutoff);
    compute_buried_polar_interface_from_ctx(protein, mask, cfg, &ctx)
}

#[allow(dead_code)]
fn interface_residues(protein: &Protein, mask: &[u8], cutoff: f32) -> (Vec<bool>, usize) {
    let cutoff2 = cutoff * cutoff;
    let mut interface = vec![false; protein.n_res];
    let mut proc_fn: fn(&Protein, &[u8], usize, f32, &mut [bool]) = interface_for_i_scalar;
    #[cfg(target_arch = "x86_64")]
    {
        if crate::core::simd::cpu_features::has_avx2() {
            proc_fn = interface_for_i_avx2;
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if crate::core::simd::cpu_features::has_neon() {
            proc_fn = interface_for_i_neon;
        }
    }

    for i in 0..protein.n_res {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        proc_fn(protein, mask, i, cutoff2, interface.as_mut_slice());
    }
    let count = interface.iter().filter(|v| **v).count();
    (interface, count)
}

#[allow(dead_code)]
fn is_buried(protein: &Protein, mask: &[u8], idx: usize) -> bool {
    let cutoff2 = BURIED_NEIGHBOR_DIST * BURIED_NEIGHBOR_DIST;
    let mut count_fn: fn(&Protein, &[u8], usize, f32) -> usize = buried_neighbor_count_scalar;
    #[cfg(target_arch = "x86_64")]
    {
        if crate::core::simd::cpu_features::has_avx2() {
            count_fn = buried_neighbor_count_avx2;
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if crate::core::simd::cpu_features::has_neon() {
            count_fn = buried_neighbor_count_neon;
        }
    }
    count_fn(protein, mask, idx, cutoff2) >= BURIED_NEIGHBOR_MIN
}

#[allow(dead_code)]
fn has_cross_chain_hbond(protein: &Protein, mask: &[u8], idx: usize, interface: &[bool]) -> bool {
    let cutoff2 = HBOND_MAX_DIST * HBOND_MAX_DIST;
    let chain_id = protein.chain_id[idx];
    for j in 0..protein.n_res {
        if j == idx {
            continue;
        }
        if !interface[j] {
            continue;
        }
        if mask.get(j).copied().unwrap_or(1) != 0 {
            continue;
        }
        if protein.chain_id[j] == chain_id {
            continue;
        }
        let n_o_dist2 = dist2(
            protein.n_x[idx],
            protein.n_y[idx],
            protein.n_z[idx],
            protein.o_x[j],
            protein.o_y[j],
            protein.o_z[j],
        );
        if n_o_dist2 <= cutoff2 {
            return true;
        }
        let o_n_dist2 = dist2(
            protein.o_x[idx],
            protein.o_y[idx],
            protein.o_z[idx],
            protein.n_x[j],
            protein.n_y[j],
            protein.n_z[j],
        );
        if o_n_dist2 <= cutoff2 {
            return true;
        }
    }
    false
}

#[inline]
fn dist2(x1: f32, y1: f32, z1: f32, x2: f32, y2: f32, z2: f32) -> f32 {
    let dx = x2 - x1;
    let dy = y2 - y1;
    let dz = z2 - z1;
    dx * dx + dy * dy + dz * dz
}

#[allow(dead_code)]
fn interface_for_i_scalar(
    protein: &Protein,
    mask: &[u8],
    i: usize,
    cutoff2: f32,
    interface: &mut [bool],
) {
    let n = protein.n_res;
    let chain_id = protein.chain_id[i];
    let ax = protein.ca_x[i];
    let ay = protein.ca_y[i];
    let az = protein.ca_z[i];
    for j in (i + 1)..n {
        if mask.get(j).copied().unwrap_or(1) != 0 {
            continue;
        }
        if protein.chain_id[j] == chain_id {
            continue;
        }
        let dx = protein.ca_x[j] - ax;
        let dy = protein.ca_y[j] - ay;
        let dz = protein.ca_z[j] - az;
        let dist2 = dx * dx + dy * dy + dz * dz;
        if dist2 < cutoff2 {
            interface[i] = true;
            interface[j] = true;
        }
    }
}

#[cfg(target_arch = "x86_64")]
fn interface_for_i_avx2(
    protein: &Protein,
    mask: &[u8],
    i: usize,
    cutoff2: f32,
    interface: &mut [bool],
) {
    unsafe { interface_for_i_avx2_impl(protein, mask, i, cutoff2, interface) }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(unsafe_op_in_unsafe_fn, dead_code)]
unsafe fn interface_for_i_avx2_impl(
    protein: &Protein,
    mask: &[u8],
    i: usize,
    cutoff2: f32,
    interface: &mut [bool],
) {
    use std::arch::x86_64::*;
    let n = protein.n_res;
    let chain_id = protein.chain_id[i];
    let ax = protein.ca_x[i];
    let ay = protein.ca_y[i];
    let az = protein.ca_z[i];

    let mut buf_x = [0.0f32; 8];
    let mut buf_y = [0.0f32; 8];
    let mut buf_z = [0.0f32; 8];
    let mut buf_idx = [0usize; 8];
    let mut lanes = 0usize;

    for j in (i + 1)..n {
        if mask.get(j).copied().unwrap_or(1) != 0 {
            continue;
        }
        if protein.chain_id[j] == chain_id {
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
                    interface[i] = true;
                    interface[buf_idx[lane]] = true;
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
            interface[i] = true;
            interface[buf_idx[lane]] = true;
        }
    }
}

#[cfg(target_arch = "aarch64")]
fn interface_for_i_neon(
    protein: &Protein,
    mask: &[u8],
    i: usize,
    cutoff2: f32,
    interface: &mut [bool],
) {
    unsafe { interface_for_i_neon_impl(protein, mask, i, cutoff2, interface) }
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
#[allow(unsafe_op_in_unsafe_fn, dead_code)]
unsafe fn interface_for_i_neon_impl(
    protein: &Protein,
    mask: &[u8],
    i: usize,
    cutoff2: f32,
    interface: &mut [bool],
) {
    use std::arch::aarch64::*;
    let n = protein.n_res;
    let chain_id = protein.chain_id[i];
    let ax = protein.ca_x[i];
    let ay = protein.ca_y[i];
    let az = protein.ca_z[i];

    let mut buf_x = [0.0f32; 4];
    let mut buf_y = [0.0f32; 4];
    let mut buf_z = [0.0f32; 4];
    let mut buf_idx = [0usize; 4];
    let mut lanes = 0usize;

    for j in (i + 1)..n {
        if mask.get(j).copied().unwrap_or(1) != 0 {
            continue;
        }
        if protein.chain_id[j] == chain_id {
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
                    interface[i] = true;
                    interface[buf_idx[lane]] = true;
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
            interface[i] = true;
            interface[buf_idx[lane]] = true;
        }
    }
}

#[allow(dead_code)]
fn buried_neighbor_count_scalar(protein: &Protein, mask: &[u8], idx: usize, cutoff2: f32) -> usize {
    let chain_id = protein.chain_id[idx];
    let ax = protein.ca_x[idx];
    let ay = protein.ca_y[idx];
    let az = protein.ca_z[idx];
    let mut neighbors = 0usize;
    for j in 0..protein.n_res {
        if j == idx {
            continue;
        }
        if mask.get(j).copied().unwrap_or(1) != 0 {
            continue;
        }
        if protein.chain_id[j] != chain_id {
            continue;
        }
        let dx = protein.ca_x[j] - ax;
        let dy = protein.ca_y[j] - ay;
        let dz = protein.ca_z[j] - az;
        let dist2 = dx * dx + dy * dy + dz * dz;
        if dist2 <= cutoff2 {
            neighbors += 1;
            if neighbors >= BURIED_NEIGHBOR_MIN {
                return neighbors;
            }
        }
    }
    neighbors
}

#[cfg(target_arch = "x86_64")]
fn buried_neighbor_count_avx2(protein: &Protein, mask: &[u8], idx: usize, cutoff2: f32) -> usize {
    unsafe { buried_neighbor_count_avx2_impl(protein, mask, idx, cutoff2) }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(unsafe_op_in_unsafe_fn, dead_code)]
unsafe fn buried_neighbor_count_avx2_impl(
    protein: &Protein,
    mask: &[u8],
    idx: usize,
    cutoff2: f32,
) -> usize {
    use std::arch::x86_64::*;
    let chain_id = protein.chain_id[idx];
    let ax = protein.ca_x[idx];
    let ay = protein.ca_y[idx];
    let az = protein.ca_z[idx];
    let mut neighbors = 0usize;

    let mut buf_x = [0.0f32; 8];
    let mut buf_y = [0.0f32; 8];
    let mut buf_z = [0.0f32; 8];
    let mut lanes = 0usize;

    for j in 0..protein.n_res {
        if j == idx {
            continue;
        }
        if mask.get(j).copied().unwrap_or(1) != 0 {
            continue;
        }
        if protein.chain_id[j] != chain_id {
            continue;
        }
        buf_x[lanes] = protein.ca_x[j];
        buf_y[lanes] = protein.ca_y[j];
        buf_z[lanes] = protein.ca_z[j];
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
                if dist2_buf[lane] <= cutoff2 {
                    neighbors += 1;
                    if neighbors >= BURIED_NEIGHBOR_MIN {
                        return neighbors;
                    }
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
        if dist2 <= cutoff2 {
            neighbors += 1;
            if neighbors >= BURIED_NEIGHBOR_MIN {
                return neighbors;
            }
        }
    }
    neighbors
}

#[cfg(target_arch = "aarch64")]
fn buried_neighbor_count_neon(protein: &Protein, mask: &[u8], idx: usize, cutoff2: f32) -> usize {
    unsafe { buried_neighbor_count_neon_impl(protein, mask, idx, cutoff2) }
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
#[allow(unsafe_op_in_unsafe_fn, dead_code)]
unsafe fn buried_neighbor_count_neon_impl(
    protein: &Protein,
    mask: &[u8],
    idx: usize,
    cutoff2: f32,
) -> usize {
    use std::arch::aarch64::*;
    let chain_id = protein.chain_id[idx];
    let ax = protein.ca_x[idx];
    let ay = protein.ca_y[idx];
    let az = protein.ca_z[idx];
    let mut neighbors = 0usize;

    let mut buf_x = [0.0f32; 4];
    let mut buf_y = [0.0f32; 4];
    let mut buf_z = [0.0f32; 4];
    let mut lanes = 0usize;

    for j in 0..protein.n_res {
        if j == idx {
            continue;
        }
        if mask.get(j).copied().unwrap_or(1) != 0 {
            continue;
        }
        if protein.chain_id[j] != chain_id {
            continue;
        }
        buf_x[lanes] = protein.ca_x[j];
        buf_y[lanes] = protein.ca_y[j];
        buf_z[lanes] = protein.ca_z[j];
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
                if dist2_buf[lane] <= cutoff2 {
                    neighbors += 1;
                    if neighbors >= BURIED_NEIGHBOR_MIN {
                        return neighbors;
                    }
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
        if dist2 <= cutoff2 {
            neighbors += 1;
            if neighbors >= BURIED_NEIGHBOR_MIN {
                return neighbors;
            }
        }
    }
    neighbors
}
