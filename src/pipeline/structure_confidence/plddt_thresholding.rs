use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::structure_confidence::StructureConfidenceConfig;

const CORE_NEIGHBOR_DIST: f32 = 8.0;
const CORE_NEIGHBOR_MIN: usize = 8;

#[derive(Debug, Serialize, Clone)]
pub struct PlddtReport {
    pub mean_plddt: f32,
    pub p10_plddt: f32,
    pub low_fraction: f32,
    pub core_mean_plddt: f32,
    pub core_low_fraction: f32,
    pub passes_thresholds: bool,
    pub reject_code: Option<String>,
}

pub fn compute_plddt_thresholding(
    protein: &Protein,
    mask: &[u8],
    plddt: &[f32],
    cfg: &StructureConfidenceConfig,
) -> PlddtReport {
    let mut values = Vec::new();
    for i in 0..protein.n_res {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        let v = plddt.get(i).copied().unwrap_or(f32::NAN);
        if v.is_nan() {
            continue;
        }
        values.push(v);
    }
    let (sum, low) = sum_and_low_count(values.as_slice(), cfg.low_threshold);
    let count = values.len().max(1) as f32;
    let mean = sum / count;
    let low_fraction = low as f32 / count;
    let mut values_sorted = values.clone();
    let p10 = percentile(&mut values_sorted, 0.10);

    let mut core_vals = Vec::new();
    for i in 0..protein.n_res {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        if !is_core(protein, mask, i) {
            continue;
        }
        let v = plddt.get(i).copied().unwrap_or(f32::NAN);
        if v.is_nan() {
            continue;
        }
        core_vals.push(v);
    }
    let (core_sum, core_low) = sum_and_low_count(core_vals.as_slice(), cfg.low_threshold);
    let core_count = core_vals.len().max(1) as f32;
    let core_mean = core_sum / core_count;
    let core_low_fraction = core_low as f32 / core_count;

    let mut passes = true;
    let mut reject_code = None;
    if mean < cfg.mean_min {
        passes = false;
        reject_code = Some("confidence:mean_low".to_string());
    } else if core_mean < cfg.core_mean_min {
        passes = false;
        reject_code = Some("confidence:core_low".to_string());
    } else if core_low_fraction > cfg.core_low_fraction_max {
        passes = false;
        reject_code = Some("confidence:too_many_low_regions".to_string());
    }

    PlddtReport {
        mean_plddt: mean,
        p10_plddt: p10,
        low_fraction,
        core_mean_plddt: core_mean,
        core_low_fraction,
        passes_thresholds: passes,
        reject_code,
    }
}

fn percentile(values: &mut Vec<f32>, q: f32) -> f32 {
    if values.is_empty() {
        return 0.0;
    }
    values.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let idx = ((values.len() - 1) as f32 * q).round() as usize;
    values[idx.min(values.len() - 1)]
}

fn sum_and_low_count(values: &[f32], threshold: f32) -> (f32, usize) {
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            unsafe {
                return sum_and_low_count_avx2(values, threshold);
            }
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            unsafe {
                return sum_and_low_count_neon(values, threshold);
            }
        }
    }
    let mut sum = 0.0f32;
    let mut low = 0usize;
    for &v in values {
        sum += v;
        if v < threshold {
            low += 1;
        }
    }
    (sum, low)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(unsafe_op_in_unsafe_fn)]
unsafe fn sum_and_low_count_avx2(values: &[f32], threshold: f32) -> (f32, usize) {
    use std::arch::x86_64::*;
    let mut sum = _mm256_setzero_ps();
    let thr = _mm256_set1_ps(threshold);
    let mut low = 0usize;
    let mut i = 0usize;
    let n = values.len();
    while i + 8 <= n {
        let v = _mm256_loadu_ps(values.as_ptr().add(i));
        sum = _mm256_add_ps(sum, v);
        let mask = _mm256_cmp_ps(v, thr, _CMP_LT_OQ);
        let bits = _mm256_movemask_ps(mask) as u32;
        low += bits.count_ones() as usize;
        i += 8;
    }
    let mut buf = [0.0f32; 8];
    _mm256_storeu_ps(buf.as_mut_ptr(), sum);
    let mut total = buf.iter().sum::<f32>();
    while i < n {
        let v = values[i];
        total += v;
        if v < threshold {
            low += 1;
        }
        i += 1;
    }
    (total, low)
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
#[allow(unsafe_op_in_unsafe_fn)]
unsafe fn sum_and_low_count_neon(values: &[f32], threshold: f32) -> (f32, usize) {
    use std::arch::aarch64::*;
    let mut sum = vdupq_n_f32(0.0);
    let thr = vdupq_n_f32(threshold);
    let mut low = 0usize;
    let mut i = 0usize;
    let n = values.len();
    let mut mask_buf = [0u32; 4];
    while i + 4 <= n {
        let v = vld1q_f32(values.as_ptr().add(i));
        sum = vaddq_f32(sum, v);
        let mask = vcltq_f32(v, thr);
        vst1q_u32(mask_buf.as_mut_ptr(), vreinterpretq_u32_f32(mask));
        for lane in 0..4 {
            if mask_buf[lane] != 0 {
                low += 1;
            }
        }
        i += 4;
    }
    let mut buf = [0.0f32; 4];
    vst1q_f32(buf.as_mut_ptr(), sum);
    let mut total = buf.iter().sum::<f32>();
    while i < n {
        let v = values[i];
        total += v;
        if v < threshold {
            low += 1;
        }
        i += 1;
    }
    (total, low)
}

fn is_core(protein: &Protein, mask: &[u8], idx: usize) -> bool {
    let r2 = CORE_NEIGHBOR_DIST * CORE_NEIGHBOR_DIST;
    let mut neighbors = 0usize;
    let chain_id = protein.chain_id[idx];
    let ax = protein.ca_x[idx];
    let ay = protein.ca_y[idx];
    let az = protein.ca_z[idx];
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
            neighbors += 1;
            if neighbors >= CORE_NEIGHBOR_MIN {
                return true;
            }
        }
    }
    false
}
