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
    if values.is_empty() {
        // No finite confidence on any unmasked residue. That is "no
        // information", not "confidence 0": report NaN and do not reject.
        return PlddtReport {
            mean_plddt: f32::NAN,
            p10_plddt: f32::NAN,
            low_fraction: f32::NAN,
            core_mean_plddt: f32::NAN,
            core_low_fraction: f32::NAN,
            passes_thresholds: true,
            reject_code: None,
        };
    }
    let (sum, low) = sum_and_low_count(values.as_slice(), cfg.low_threshold);
    let count = values.len().max(1) as f32;
    let mean = sum / count;
    let low_fraction = low as f32 / count;
    let mut values_sorted = values.clone();
    let p10 = percentile(&mut values_sorted, 0.10);

    let mut core_vals = Vec::new();
    let core_counts =
        crate::core::neighbors::ca_neighbor_counts(protein, mask, CORE_NEIGHBOR_DIST, true);
    for (i, &neighbors) in core_counts.iter().enumerate() {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        if neighbors < CORE_NEIGHBOR_MIN as u32 {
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

fn percentile(values: &mut [f32], q: f32) -> f32 {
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
        if crate::core::simd::cpu_features::has_avx2() {
            unsafe {
                return sum_and_low_count_avx2(values, threshold);
            }
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if crate::core::simd::cpu_features::has_neon() {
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
unsafe fn sum_and_low_count_avx2(values: &[f32], threshold: f32) -> (f32, usize) {
    use std::arch::x86_64::*;
    let mut sum = _mm256_setzero_ps();
    let thr = _mm256_set1_ps(threshold);
    let mut low = 0usize;
    let (chunks, remainder) = values.as_chunks::<8>();
    for chunk in chunks {
        // SAFETY: `chunk` holds exactly eight contiguous f32 values.
        let v = unsafe { _mm256_loadu_ps(chunk.as_ptr()) };
        sum = _mm256_add_ps(sum, v);
        let mask = _mm256_cmp_ps(v, thr, _CMP_LT_OQ);
        low += (_mm256_movemask_ps(mask) as u32).count_ones() as usize;
    }
    let mut buf = [0.0f32; 8];
    // SAFETY: `buf` has room for the eight lanes.
    unsafe { _mm256_storeu_ps(buf.as_mut_ptr(), sum) };
    let mut total = buf.iter().sum::<f32>();
    for &v in remainder {
        total += v;
        if v < threshold {
            low += 1;
        }
    }
    (total, low)
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn sum_and_low_count_neon(values: &[f32], threshold: f32) -> (f32, usize) {
    use std::arch::aarch64::*;
    let mut sum = vdupq_n_f32(0.0);
    let thr = vdupq_n_f32(threshold);
    let mut low = 0usize;
    let (chunks, remainder) = values.as_chunks::<4>();
    for chunk in chunks {
        // SAFETY: `chunk` holds exactly four contiguous f32 values.
        let v = unsafe { vld1q_f32(chunk.as_ptr()) };
        sum = vaddq_f32(sum, v);
        let mask = vcltq_f32(v, thr);
        let mut mask_buf = [0u32; 4];
        // SAFETY: `mask_buf` has room for the four lanes.
        unsafe { vst1q_u32(mask_buf.as_mut_ptr(), mask) };
        low += mask_buf.iter().filter(|&&m| m != 0).count();
    }
    let mut buf = [0.0f32; 4];
    // SAFETY: `buf` has room for the four lanes.
    unsafe { vst1q_f32(buf.as_mut_ptr(), sum) };
    let mut total = buf.iter().sum::<f32>();
    for &v in remainder {
        total += v;
        if v < threshold {
            low += 1;
        }
    }
    (total, low)
}
