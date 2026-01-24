use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::geometry::GeometryConfig;

#[derive(Debug, Serialize, Clone)]
pub struct PackingDensityReport {
    pub void_fraction: f32,
    pub packing_score: f32,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

pub fn compute_packing_density(
    protein: &Protein,
    mask: &[u8],
    cfg: &GeometryConfig,
) -> PackingDensityReport {
    let mut total = 0usize;
    let mut low_density = 0usize;
    for i in 0..protein.n_res {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        total += 1;
        let neighbors = local_contacts(protein, mask, i, 10.0);
        if neighbors < 6 {
            low_density += 1;
        }
    }
    let total = total.max(1);
    let void_fraction = low_density as f32 / total as f32;
    let packing_score = (1.0 - void_fraction).clamp(0.0, 1.0);
    let mut passes = true;
    let mut reject_reason = None;
    if void_fraction > cfg.packing_void_fraction_max {
        passes = false;
        reject_reason = Some("packing_density:too_loose".to_string());
    }
    PackingDensityReport {
        void_fraction,
        packing_score,
        passes_thresholds: passes,
        reject_reason,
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
