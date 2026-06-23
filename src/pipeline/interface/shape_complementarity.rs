
use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::interface::InterfaceConfig;

const GOOD_MIN_DIST: f32 = 4.0;
const GOOD_MAX_DIST: f32 = 8.0;
const OVERLAP_DIST: f32 = 3.0;
const GAP_DIST: f32 = 10.0;

#[derive(Debug, Serialize, Clone)]
pub struct ShapeComplementarityReport {
    pub shape_score: f32,
    pub interface_residue_count: usize,
    pub overlap_count: usize,
    pub gap_count: usize,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

/// Preferred entry point: shape complementarity from a pre-built
/// `InterfaceContext`. Uses the context's `min_cross_chain_dist2` directly
/// instead of redundantly re-scanning cross-chain pairs.
pub fn compute_shape_complementarity_from_ctx(
    ctx: &crate::pipeline::interface::InterfaceContext,
    cfg: &InterfaceConfig,
) -> ShapeComplementarityReport {
    let interface_residue_count = ctx.n_interface_residues();
    if interface_residue_count == 0 {
        return ShapeComplementarityReport {
            shape_score: 0.0,
            interface_residue_count: 0,
            overlap_count: 0,
            gap_count: 0,
            passes_thresholds: true,
            reject_reason: None,
        };
    }

    let mut good = 0usize;
    let mut overlap = 0usize;
    let mut gap = 0usize;
    let overlap2 = OVERLAP_DIST * OVERLAP_DIST;
    let gap2 = GAP_DIST * GAP_DIST;
    let good_min2 = GOOD_MIN_DIST * GOOD_MIN_DIST;
    let good_max2 = GOOD_MAX_DIST * GOOD_MAX_DIST;
    for (i, &is_iface) in ctx.interface_mask.iter().enumerate() {
        if !is_iface {
            continue;
        }
        let d2 = ctx.min_cross_chain_dist2[i];
        if !d2.is_finite() || d2 >= gap2 {
            gap += 1;
        } else if d2 <= overlap2 {
            overlap += 1;
        } else if d2 >= good_min2 && d2 <= good_max2 {
            good += 1;
        }
    }

    let mut score = (good as f32 - 0.5 * overlap as f32) / interface_residue_count as f32;
    if score.is_nan() {
        score = 0.0;
    }
    score = score.clamp(0.0, 1.0);

    let mut passes = true;
    let mut reject_reason = None;
    if score < cfg.min_shape_score {
        passes = false;
        reject_reason = Some("interface_shape:poor_fit".to_string());
    }

    ShapeComplementarityReport {
        shape_score: score,
        interface_residue_count,
        overlap_count: overlap,
        gap_count: gap,
        passes_thresholds: passes,
        reject_reason,
    }
}

/// Legacy entry point — builds the context itself.
pub fn compute_shape_complementarity(
    protein: &Protein,
    mask: &[u8],
    cfg: &InterfaceConfig,
) -> ShapeComplementarityReport {
    let ctx = crate::pipeline::interface::InterfaceContext::build(protein, mask, cfg.contact_cutoff);
    compute_shape_complementarity_from_ctx(&ctx, cfg)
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
fn min_cross_chain_dist(protein: &Protein, mask: &[u8], idx: usize, interface: &[bool]) -> f32 {
    let mut min_fn: fn(&Protein, &[u8], usize, &[bool]) -> f32 = min_cross_chain_dist_scalar;
    #[cfg(target_arch = "x86_64")]
    {
        if crate::core::simd::cpu_features::has_avx2() {
            min_fn = min_cross_chain_dist_avx2;
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if crate::core::simd::cpu_features::has_neon() {
            min_fn = min_cross_chain_dist_neon;
        }
    }
    min_fn(protein, mask, idx, interface).sqrt()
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
fn min_cross_chain_dist_scalar(
    protein: &Protein,
    mask: &[u8],
    idx: usize,
    interface: &[bool],
) -> f32 {
    let chain_id = protein.chain_id[idx];
    let ax = protein.ca_x[idx];
    let ay = protein.ca_y[idx];
    let az = protein.ca_z[idx];
    let mut min_dist2 = f32::INFINITY;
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
        let dx = protein.ca_x[j] - ax;
        let dy = protein.ca_y[j] - ay;
        let dz = protein.ca_z[j] - az;
        let dist2 = dx * dx + dy * dy + dz * dz;
        if dist2 < min_dist2 {
            min_dist2 = dist2;
        }
    }
    min_dist2
}

#[cfg(target_arch = "x86_64")]
fn min_cross_chain_dist_avx2(
    protein: &Protein,
    mask: &[u8],
    idx: usize,
    interface: &[bool],
) -> f32 {
    unsafe { min_cross_chain_dist_avx2_impl(protein, mask, idx, interface) }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(unsafe_op_in_unsafe_fn, dead_code)]
unsafe fn min_cross_chain_dist_avx2_impl(
    protein: &Protein,
    mask: &[u8],
    idx: usize,
    interface: &[bool],
) -> f32 {
    use std::arch::x86_64::*;
    let chain_id = protein.chain_id[idx];
    let ax = protein.ca_x[idx];
    let ay = protein.ca_y[idx];
    let az = protein.ca_z[idx];
    let mut min_dist2 = f32::INFINITY;

    let mut buf_x = [0.0f32; 8];
    let mut buf_y = [0.0f32; 8];
    let mut buf_z = [0.0f32; 8];
    let mut lanes = 0usize;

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
                if dist2_buf[lane] < min_dist2 {
                    min_dist2 = dist2_buf[lane];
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
        if dist2 < min_dist2 {
            min_dist2 = dist2;
        }
    }

    min_dist2
}

#[cfg(target_arch = "aarch64")]
fn min_cross_chain_dist_neon(
    protein: &Protein,
    mask: &[u8],
    idx: usize,
    interface: &[bool],
) -> f32 {
    unsafe { min_cross_chain_dist_neon_impl(protein, mask, idx, interface) }
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
#[allow(unsafe_op_in_unsafe_fn, dead_code)]
unsafe fn min_cross_chain_dist_neon_impl(
    protein: &Protein,
    mask: &[u8],
    idx: usize,
    interface: &[bool],
) -> f32 {
    use std::arch::aarch64::*;
    let chain_id = protein.chain_id[idx];
    let ax = protein.ca_x[idx];
    let ay = protein.ca_y[idx];
    let az = protein.ca_z[idx];
    let mut min_dist2 = f32::INFINITY;

    let mut buf_x = [0.0f32; 4];
    let mut buf_y = [0.0f32; 4];
    let mut buf_z = [0.0f32; 4];
    let mut lanes = 0usize;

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
                if dist2_buf[lane] < min_dist2 {
                    min_dist2 = dist2_buf[lane];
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
        if dist2 < min_dist2 {
            min_dist2 = dist2;
        }
    }

    min_dist2
}
