use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::structure_topology::StructureTopologyConfig;

#[derive(Debug, Serialize, Clone)]
pub struct RadiusOfGyrationReport {
    pub rg: f32,
    pub rg_expected: f32,
    pub ratio: f32,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

pub fn compute_radius_of_gyration(
    protein: &Protein,
    mask: &[u8],
    cfg: &StructureTopologyConfig,
) -> RadiusOfGyrationReport {
    let mut indices = Vec::new();
    for i in 0..protein.n_res {
        if mask.get(i).copied().unwrap_or(1) == 0 {
            indices.push(i);
        }
    }
    if indices.is_empty() {
        return RadiusOfGyrationReport {
            rg: 0.0,
            rg_expected: 0.0,
            ratio: 0.0,
            passes_thresholds: true,
            reject_reason: None,
        };
    }

    let mut xs = Vec::with_capacity(indices.len());
    let mut ys = Vec::with_capacity(indices.len());
    let mut zs = Vec::with_capacity(indices.len());
    for &i in &indices {
        xs.push(protein.ca_x[i]);
        ys.push(protein.ca_y[i]);
        zs.push(protein.ca_z[i]);
    }
    let mut mean_x = sum_vec(&xs);
    let mut mean_y = sum_vec(&ys);
    let mut mean_z = sum_vec(&zs);
    let inv = 1.0f32 / xs.len() as f32;
    mean_x *= inv;
    mean_y *= inv;
    mean_z *= inv;

    let rg_sum = sum_sq_centered(&xs, &ys, &zs, mean_x, mean_y, mean_z);
    let rg = (rg_sum / indices.len() as f32).sqrt();
    let n = indices.len() as f32;
    let rg_expected = cfg.rg_a * n.powf(cfg.rg_b);
    let ratio = if rg_expected > 0.0 {
        rg / rg_expected
    } else {
        0.0
    };
    let mut passes = true;
    let mut reject_reason = None;
    if ratio > cfg.rg_max_ratio {
        passes = false;
        reject_reason = Some("rg:too_large".to_string());
    } else if ratio < cfg.rg_min_ratio {
        passes = false;
        reject_reason = Some("rg:too_small".to_string());
    }

    RadiusOfGyrationReport {
        rg,
        rg_expected,
        ratio,
        passes_thresholds: passes,
        reject_reason,
    }
}

fn sum_vec(values: &[f32]) -> f32 {
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            unsafe {
                return sum_vec_avx2(values);
            }
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            unsafe {
                return sum_vec_neon(values);
            }
        }
    }
    values.iter().copied().sum()
}

fn sum_sq_centered(xs: &[f32], ys: &[f32], zs: &[f32], mx: f32, my: f32, mz: f32) -> f32 {
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            unsafe {
                return sum_sq_centered_avx2(xs, ys, zs, mx, my, mz);
            }
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            unsafe {
                return sum_sq_centered_neon(xs, ys, zs, mx, my, mz);
            }
        }
    }
    xs.iter()
        .zip(ys.iter())
        .zip(zs.iter())
        .map(|((x, y), z)| {
            let dx = *x - mx;
            let dy = *y - my;
            let dz = *z - mz;
            dx * dx + dy * dy + dz * dz
        })
        .sum()
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(unsafe_op_in_unsafe_fn)]
unsafe fn sum_vec_avx2(values: &[f32]) -> f32 {
    use std::arch::x86_64::*;
    let mut sum = _mm256_setzero_ps();
    let mut i = 0usize;
    let n = values.len();
    while i + 8 <= n {
        let v = _mm256_loadu_ps(values.as_ptr().add(i));
        sum = _mm256_add_ps(sum, v);
        i += 8;
    }
    let mut buf = [0.0f32; 8];
    _mm256_storeu_ps(buf.as_mut_ptr(), sum);
    let mut total = buf.iter().sum::<f32>();
    while i < n {
        total += values[i];
        i += 1;
    }
    total
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
#[allow(unsafe_op_in_unsafe_fn)]
unsafe fn sum_vec_neon(values: &[f32]) -> f32 {
    use std::arch::aarch64::*;
    let mut sum = vdupq_n_f32(0.0);
    let mut i = 0usize;
    let n = values.len();
    while i + 4 <= n {
        let v = vld1q_f32(values.as_ptr().add(i));
        sum = vaddq_f32(sum, v);
        i += 4;
    }
    let mut buf = [0.0f32; 4];
    vst1q_f32(buf.as_mut_ptr(), sum);
    let mut total = buf.iter().sum::<f32>();
    while i < n {
        total += values[i];
        i += 1;
    }
    total
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(unsafe_op_in_unsafe_fn)]
unsafe fn sum_sq_centered_avx2(
    xs: &[f32],
    ys: &[f32],
    zs: &[f32],
    mx: f32,
    my: f32,
    mz: f32,
) -> f32 {
    use std::arch::x86_64::*;
    let mut sum = _mm256_setzero_ps();
    let mxv = _mm256_set1_ps(mx);
    let myv = _mm256_set1_ps(my);
    let mzv = _mm256_set1_ps(mz);
    let mut i = 0usize;
    let n = xs.len();
    while i + 8 <= n {
        let x = _mm256_sub_ps(_mm256_loadu_ps(xs.as_ptr().add(i)), mxv);
        let y = _mm256_sub_ps(_mm256_loadu_ps(ys.as_ptr().add(i)), myv);
        let z = _mm256_sub_ps(_mm256_loadu_ps(zs.as_ptr().add(i)), mzv);
        let dist2 = _mm256_add_ps(
            _mm256_mul_ps(x, x),
            _mm256_add_ps(_mm256_mul_ps(y, y), _mm256_mul_ps(z, z)),
        );
        sum = _mm256_add_ps(sum, dist2);
        i += 8;
    }
    let mut buf = [0.0f32; 8];
    _mm256_storeu_ps(buf.as_mut_ptr(), sum);
    let mut total = buf.iter().sum::<f32>();
    while i < n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        let dz = zs[i] - mz;
        total += dx * dx + dy * dy + dz * dz;
        i += 1;
    }
    total
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
#[allow(unsafe_op_in_unsafe_fn)]
unsafe fn sum_sq_centered_neon(
    xs: &[f32],
    ys: &[f32],
    zs: &[f32],
    mx: f32,
    my: f32,
    mz: f32,
) -> f32 {
    use std::arch::aarch64::*;
    let mut sum = vdupq_n_f32(0.0);
    let mxv = vdupq_n_f32(mx);
    let myv = vdupq_n_f32(my);
    let mzv = vdupq_n_f32(mz);
    let mut i = 0usize;
    let n = xs.len();
    while i + 4 <= n {
        let x = vsubq_f32(vld1q_f32(xs.as_ptr().add(i)), mxv);
        let y = vsubq_f32(vld1q_f32(ys.as_ptr().add(i)), myv);
        let z = vsubq_f32(vld1q_f32(zs.as_ptr().add(i)), mzv);
        let dist2 = vaddq_f32(vmulq_f32(x, x), vaddq_f32(vmulq_f32(y, y), vmulq_f32(z, z)));
        sum = vaddq_f32(sum, dist2);
        i += 4;
    }
    let mut buf = [0.0f32; 4];
    vst1q_f32(buf.as_mut_ptr(), sum);
    let mut total = buf.iter().sum::<f32>();
    while i < n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        let dz = zs[i] - mz;
        total += dx * dx + dy * dy + dz * dz;
        i += 1;
    }
    total
}
