use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::structure_topology::StructureTopologyConfig;

#[derive(Debug, Serialize, Clone)]
pub struct RadiusOfGyrationReport {
    /// Radius of gyration of the whole unmasked structure. For a single
    /// chain this is the value that is gated; for an assembly it is
    /// informational only.
    pub rg: f32,
    /// Expectation for a globular chain of this length. For an assembly this
    /// is the expectation for the *worst chain*, not for the assembly, so
    /// that `ratio` stays comparable across inputs.
    pub rg_expected: f32,
    /// The gated ratio: the largest per-chain `rg / rg_expected`.
    pub ratio: f32,
    /// Per-chain breakdown plus the assembly numbers and asphericity.
    pub gyration: crate::core::GyrationReport,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

/// Gyration analysis with a per-chain gate.
///
/// The single-chain scaling law does not describe an assembly, so gating on
/// the assembly radius rejects every multimer (the spike trimer 6VSB used to
/// fail here at ratio 1.70 and the 80S ribosome at 2.17). The gate therefore
/// runs on the least compact chain; the assembly value is still reported.
/// See `core::gyration` for the law and its calibration.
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
            gyration: crate::core::GyrationReport::default(),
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

    let gyration = crate::core::compute_gyration(
        protein,
        mask,
        cfg.rg_a,
        cfg.rg_b,
        cfg.rg_min_chain_residues,
    );
    // Gate on the least compact chain. When no chain is long enough for the
    // law to mean anything, fall back to the whole-structure value so short
    // designs are still checked.
    let (ratio, rg_expected) = if gyration.max_chain_ratio.is_finite() {
        let worst = gyration
            .chains
            .iter()
            .filter(|c| c.residues >= cfg.rg_min_chain_residues)
            .max_by(|a, b| a.ratio.total_cmp(&b.ratio));
        (
            gyration.max_chain_ratio,
            worst.map(|c| c.rg_expected).unwrap_or(0.0),
        )
    } else {
        let expected = crate::core::gyration::expected_rg_with(indices.len(), cfg.rg_a, cfg.rg_b);
        let r = if expected > 0.0 { rg / expected } else { 0.0 };
        (r, expected)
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
        gyration,
        passes_thresholds: passes,
        reject_reason,
    }
}

fn sum_vec(values: &[f32]) -> f32 {
    #[cfg(target_arch = "x86_64")]
    {
        if crate::core::simd::cpu_features::has_avx2() {
            unsafe {
                return sum_vec_avx2(values);
            }
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if crate::core::simd::cpu_features::has_neon() {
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
        if crate::core::simd::cpu_features::has_avx2() {
            unsafe {
                return sum_sq_centered_avx2(xs, ys, zs, mx, my, mz);
            }
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if crate::core::simd::cpu_features::has_neon() {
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
unsafe fn sum_vec_avx2(values: &[f32]) -> f32 {
    use std::arch::x86_64::*;
    let mut sum = _mm256_setzero_ps();
    let mut chunks = values.chunks_exact(8);
    for chunk in &mut chunks {
        // SAFETY: `chunk` holds exactly eight contiguous f32 values.
        let v = unsafe { _mm256_loadu_ps(chunk.as_ptr()) };
        sum = _mm256_add_ps(sum, v);
    }
    let mut buf = [0.0f32; 8];
    // SAFETY: `buf` has room for the eight lanes.
    unsafe { _mm256_storeu_ps(buf.as_mut_ptr(), sum) };
    let mut total = buf.iter().sum::<f32>();
    for &v in chunks.remainder() {
        total += v;
    }
    total
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn sum_vec_neon(values: &[f32]) -> f32 {
    use std::arch::aarch64::*;
    let mut sum = vdupq_n_f32(0.0);
    let mut chunks = values.chunks_exact(4);
    for chunk in &mut chunks {
        // SAFETY: `chunk` holds exactly four contiguous f32 values.
        let v = unsafe { vld1q_f32(chunk.as_ptr()) };
        sum = vaddq_f32(sum, v);
    }
    let mut buf = [0.0f32; 4];
    // SAFETY: `buf` has room for the four lanes.
    unsafe { vst1q_f32(buf.as_mut_ptr(), sum) };
    let mut total = buf.iter().sum::<f32>();
    for &v in chunks.remainder() {
        total += v;
    }
    total
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn sum_sq_centered_avx2(
    xs: &[f32],
    ys: &[f32],
    zs: &[f32],
    mx: f32,
    my: f32,
    mz: f32,
) -> f32 {
    use std::arch::x86_64::*;
    let n = xs.len().min(ys.len()).min(zs.len());
    let mut sum = _mm256_setzero_ps();
    let mxv = _mm256_set1_ps(mx);
    let myv = _mm256_set1_ps(my);
    let mzv = _mm256_set1_ps(mz);
    let mut i = 0usize;
    while i + 8 <= n {
        // SAFETY: `i + 8 <= n` and `n` is within every slice.
        let (x, y, z) = unsafe {
            (
                _mm256_loadu_ps(xs.as_ptr().add(i)),
                _mm256_loadu_ps(ys.as_ptr().add(i)),
                _mm256_loadu_ps(zs.as_ptr().add(i)),
            )
        };
        let x = _mm256_sub_ps(x, mxv);
        let y = _mm256_sub_ps(y, myv);
        let z = _mm256_sub_ps(z, mzv);
        let dist2 = _mm256_add_ps(
            _mm256_mul_ps(x, x),
            _mm256_add_ps(_mm256_mul_ps(y, y), _mm256_mul_ps(z, z)),
        );
        sum = _mm256_add_ps(sum, dist2);
        i += 8;
    }
    let mut buf = [0.0f32; 8];
    // SAFETY: `buf` has room for the eight lanes.
    unsafe { _mm256_storeu_ps(buf.as_mut_ptr(), sum) };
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
unsafe fn sum_sq_centered_neon(
    xs: &[f32],
    ys: &[f32],
    zs: &[f32],
    mx: f32,
    my: f32,
    mz: f32,
) -> f32 {
    use std::arch::aarch64::*;
    let n = xs.len().min(ys.len()).min(zs.len());
    let mut sum = vdupq_n_f32(0.0);
    let mxv = vdupq_n_f32(mx);
    let myv = vdupq_n_f32(my);
    let mzv = vdupq_n_f32(mz);
    let mut i = 0usize;
    while i + 4 <= n {
        // SAFETY: `i + 4 <= n` and `n` is within every slice.
        let (x, y, z) = unsafe {
            (
                vld1q_f32(xs.as_ptr().add(i)),
                vld1q_f32(ys.as_ptr().add(i)),
                vld1q_f32(zs.as_ptr().add(i)),
            )
        };
        let x = vsubq_f32(x, mxv);
        let y = vsubq_f32(y, myv);
        let z = vsubq_f32(z, mzv);
        let dist2 = vaddq_f32(vmulq_f32(x, x), vaddq_f32(vmulq_f32(y, y), vmulq_f32(z, z)));
        sum = vaddq_f32(sum, dist2);
        i += 4;
    }
    let mut buf = [0.0f32; 4];
    // SAFETY: `buf` has room for the four lanes.
    unsafe { vst1q_f32(buf.as_mut_ptr(), sum) };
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
