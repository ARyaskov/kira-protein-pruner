//! Per-residue local contact counts (used by packing, buried-polar, and
//! confidence-correlation filters).
//!
//! Edition 2024 makes `unsafe fn` bodies require explicit `unsafe { … }`
//! wrappers around unsafe operations (`unsafe_op_in_unsafe_fn` is warn-by-default).
//! The SIMD bodies below wrap their intrinsic blocks accordingly.

use crate::core::Protein;

#[inline]
fn is_masked(mask: &[u8], idx: usize) -> bool {
    mask.get(idx).copied().unwrap_or(1) != 0
}

pub fn count_local_contacts_same_chain(
    protein: &Protein,
    mask: &[u8],
    idx: usize,
    radius: f32,
) -> usize {
    if idx >= protein.n_res {
        return 0;
    }
    let r2 = radius * radius;
    #[cfg(target_arch = "x86_64")]
    if crate::core::simd::cpu_features::has_avx2() {
        // SAFETY: cached `is_x86_feature_detected!("avx2")` is true on this CPU.
        return unsafe { count_local_contacts_same_chain_avx2(protein, mask, idx, radius, r2) };
    }
    #[cfg(target_arch = "aarch64")]
    if crate::core::simd::cpu_features::has_neon() {
        // SAFETY: cached `is_aarch64_feature_detected!("neon")` is true on this CPU.
        return unsafe { count_local_contacts_same_chain_neon(protein, mask, idx, radius, r2) };
    }
    count_local_contacts_same_chain_scalar(protein, mask, idx, radius, r2)
}

#[inline]
fn count_local_contacts_same_chain_scalar(
    protein: &Protein,
    mask: &[u8],
    idx: usize,
    radius: f32,
    r2: f32,
) -> usize {
    let mut count = 0usize;
    let ax = protein.ca_x[idx];
    let ay = protein.ca_y[idx];
    let az = protein.ca_z[idx];
    let chain_id = protein.chain_id[idx];

    for j in 0..protein.n_res {
        if j == idx || is_masked(mask, j) || protein.chain_id[j] != chain_id {
            continue;
        }
        let dx = protein.ca_x[j] - ax;
        if dx.abs() > radius {
            continue;
        }
        let dy = protein.ca_y[j] - ay;
        if dy.abs() > radius {
            continue;
        }
        let dz = protein.ca_z[j] - az;
        if dz.abs() > radius {
            continue;
        }
        if dx * dx + dy * dy + dz * dz <= r2 {
            count += 1;
        }
    }
    count
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(unsafe_op_in_unsafe_fn)]
unsafe fn count_local_contacts_same_chain_avx2(
    protein: &Protein,
    mask: &[u8],
    idx: usize,
    radius: f32,
    r2: f32,
) -> usize {
    use std::arch::x86_64::*;

    let mut count = 0usize;
    let ax = protein.ca_x[idx];
    let ay = protein.ca_y[idx];
    let az = protein.ca_z[idx];
    let chain_id = protein.chain_id[idx];

    let axv = _mm256_set1_ps(ax);
    let ayv = _mm256_set1_ps(ay);
    let azv = _mm256_set1_ps(az);
    let r2v = _mm256_set1_ps(r2);
    let mut buf_x = [0.0f32; 8];
    let mut buf_y = [0.0f32; 8];
    let mut buf_z = [0.0f32; 8];
    let mut lanes = 0usize;

    for j in 0..protein.n_res {
        if j == idx || is_masked(mask, j) || protein.chain_id[j] != chain_id {
            continue;
        }
        let dx = protein.ca_x[j] - ax;
        if dx.abs() > radius {
            continue;
        }
        let dy = protein.ca_y[j] - ay;
        if dy.abs() > radius {
            continue;
        }
        let dz = protein.ca_z[j] - az;
        if dz.abs() > radius {
            continue;
        }

        buf_x[lanes] = protein.ca_x[j];
        buf_y[lanes] = protein.ca_y[j];
        buf_z[lanes] = protein.ca_z[j];
        lanes += 1;

        if lanes == 8 {
            let x = _mm256_loadu_ps(buf_x.as_ptr());
            let y = _mm256_loadu_ps(buf_y.as_ptr());
            let z = _mm256_loadu_ps(buf_z.as_ptr());
            let dx = _mm256_sub_ps(x, axv);
            let dy = _mm256_sub_ps(y, ayv);
            let dz = _mm256_sub_ps(z, azv);
            let dist2 = _mm256_add_ps(
                _mm256_mul_ps(dx, dx),
                _mm256_add_ps(_mm256_mul_ps(dy, dy), _mm256_mul_ps(dz, dz)),
            );
            let cmp = _mm256_cmp_ps(dist2, r2v, _CMP_LE_OQ);
            count += (_mm256_movemask_ps(cmp) as u32).count_ones() as usize;
            lanes = 0;
        }
    }

    for lane in 0..lanes {
        let dx = buf_x[lane] - ax;
        let dy = buf_y[lane] - ay;
        let dz = buf_z[lane] - az;
        if dx * dx + dy * dy + dz * dz <= r2 {
            count += 1;
        }
    }
    count
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
#[allow(unsafe_op_in_unsafe_fn)]
unsafe fn count_local_contacts_same_chain_neon(
    protein: &Protein,
    mask: &[u8],
    idx: usize,
    radius: f32,
    r2: f32,
) -> usize {
    use std::arch::aarch64::*;

    let mut count = 0usize;
    let ax = protein.ca_x[idx];
    let ay = protein.ca_y[idx];
    let az = protein.ca_z[idx];
    let chain_id = protein.chain_id[idx];

    let axv = vdupq_n_f32(ax);
    let ayv = vdupq_n_f32(ay);
    let azv = vdupq_n_f32(az);
    let r2v = vdupq_n_f32(r2);
    let mut buf_x = [0.0f32; 4];
    let mut buf_y = [0.0f32; 4];
    let mut buf_z = [0.0f32; 4];
    let mut lanes = 0usize;

    for j in 0..protein.n_res {
        if j == idx || is_masked(mask, j) || protein.chain_id[j] != chain_id {
            continue;
        }
        let dx = protein.ca_x[j] - ax;
        if dx.abs() > radius {
            continue;
        }
        let dy = protein.ca_y[j] - ay;
        if dy.abs() > radius {
            continue;
        }
        let dz = protein.ca_z[j] - az;
        if dz.abs() > radius {
            continue;
        }

        buf_x[lanes] = protein.ca_x[j];
        buf_y[lanes] = protein.ca_y[j];
        buf_z[lanes] = protein.ca_z[j];
        lanes += 1;

        if lanes == 4 {
            let x = vld1q_f32(buf_x.as_ptr());
            let y = vld1q_f32(buf_y.as_ptr());
            let z = vld1q_f32(buf_z.as_ptr());
            let dx = vsubq_f32(x, axv);
            let dy = vsubq_f32(y, ayv);
            let dz = vsubq_f32(z, azv);
            let dist2 = vaddq_f32(
                vmulq_f32(dx, dx),
                vaddq_f32(vmulq_f32(dy, dy), vmulq_f32(dz, dz)),
            );
            let cmp = vcleq_f32(dist2, r2v);
            count += (vgetq_lane_u32(cmp, 0) == u32::MAX) as usize;
            count += (vgetq_lane_u32(cmp, 1) == u32::MAX) as usize;
            count += (vgetq_lane_u32(cmp, 2) == u32::MAX) as usize;
            count += (vgetq_lane_u32(cmp, 3) == u32::MAX) as usize;
            lanes = 0;
        }
    }

    for lane in 0..lanes {
        let dx = buf_x[lane] - ax;
        let dy = buf_y[lane] - ay;
        let dz = buf_z[lane] - az;
        if dx * dx + dy * dy + dz * dz <= r2 {
            count += 1;
        }
    }
    count
}
