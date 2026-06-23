
use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::interface::InterfaceConfig;

#[derive(Debug, Serialize, Clone)]
pub struct InterfaceAreaReport {
    pub interface_area: f32,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

/// Compute interface area from a pre-built `InterfaceContext`. This is the
/// preferred entry point: the context's pair list is reused across all four
/// interface filters, so we avoid the previous 4× redundant O(N) scan.
///
/// The 20.0 Å² factor per CA-CA contact is a rough literature-derived proxy
/// (Jones & Thornton 1996 sees ~8-12 Å² per heavy-atom contact; we apply
/// a coarser CA-level factor here). This is a known limitation of backbone-
/// only interface analysis — true Sc requires all-atom SASA.
pub fn compute_interface_area_from_ctx(
    ctx: &crate::pipeline::interface::InterfaceContext,
    cfg: &InterfaceConfig,
) -> InterfaceAreaReport {
    let contacts = ctx.n_cross_chain_pairs();
    let interface_area = contacts as f32 * 20.0;
    let mut passes = true;
    let mut reject_reason = None;
    if interface_area < cfg.min_interface_area {
        passes = false;
        reject_reason = Some("interface_area:too_small".to_string());
    }
    InterfaceAreaReport {
        interface_area,
        passes_thresholds: passes,
        reject_reason,
    }
}

/// Legacy entry point retained for callers that haven't migrated yet. It now
/// builds an `InterfaceContext` internally and delegates — no behaviour
/// change, but every call still pays the build cost once.
pub fn compute_interface_area(
    protein: &Protein,
    mask: &[u8],
    cfg: &InterfaceConfig,
) -> InterfaceAreaReport {
    let ctx = crate::pipeline::interface::InterfaceContext::build(protein, mask, cfg.contact_cutoff);
    compute_interface_area_from_ctx(&ctx, cfg)
}

#[allow(dead_code)]
fn interface_contacts(protein: &Protein, mask: &[u8], cutoff: f32) -> usize {
    let cutoff2 = cutoff * cutoff;
    let mut count_fn: fn(&Protein, &[u8], usize, f32) -> usize = count_contacts_for_i_scalar;
    #[cfg(target_arch = "x86_64")]
    {
        if crate::core::simd::cpu_features::has_avx2() {
            count_fn = count_contacts_for_i_avx2;
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if crate::core::simd::cpu_features::has_neon() {
            count_fn = count_contacts_for_i_neon;
        }
    }

    let mut contacts = 0usize;
    for i in 0..protein.n_res {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        contacts += count_fn(protein, mask, i, cutoff2);
    }
    contacts
}

#[allow(dead_code)]
fn count_contacts_for_i_scalar(protein: &Protein, mask: &[u8], i: usize, cutoff2: f32) -> usize {
    let n = protein.n_res;
    let chain_id = protein.chain_id[i];
    let ax = protein.ca_x[i];
    let ay = protein.ca_y[i];
    let az = protein.ca_z[i];
    let mut contacts = 0usize;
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
            contacts += 1;
        }
    }
    contacts
}

#[cfg(target_arch = "x86_64")]
fn count_contacts_for_i_avx2(protein: &Protein, mask: &[u8], i: usize, cutoff2: f32) -> usize {
    unsafe { count_contacts_for_i_avx2_impl(protein, mask, i, cutoff2) }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(unsafe_op_in_unsafe_fn, dead_code)]
unsafe fn count_contacts_for_i_avx2_impl(
    protein: &Protein,
    mask: &[u8],
    i: usize,
    cutoff2: f32,
) -> usize {
    use std::arch::x86_64::*;
    let n = protein.n_res;
    let chain_id = protein.chain_id[i];
    let ax = protein.ca_x[i];
    let ay = protein.ca_y[i];
    let az = protein.ca_z[i];
    let mut contacts = 0usize;

    let mut buf_x = [0.0f32; 8];
    let mut buf_y = [0.0f32; 8];
    let mut buf_z = [0.0f32; 8];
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
                    contacts += 1;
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
            contacts += 1;
        }
    }
    contacts
}

#[cfg(target_arch = "aarch64")]
fn count_contacts_for_i_neon(protein: &Protein, mask: &[u8], i: usize, cutoff2: f32) -> usize {
    unsafe { count_contacts_for_i_neon_impl(protein, mask, i, cutoff2) }
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
#[allow(unsafe_op_in_unsafe_fn, dead_code)]
unsafe fn count_contacts_for_i_neon_impl(
    protein: &Protein,
    mask: &[u8],
    i: usize,
    cutoff2: f32,
) -> usize {
    use std::arch::aarch64::*;
    let n = protein.n_res;
    let chain_id = protein.chain_id[i];
    let ax = protein.ca_x[i];
    let ay = protein.ca_y[i];
    let az = protein.ca_z[i];
    let mut contacts = 0usize;

    let mut buf_x = [0.0f32; 4];
    let mut buf_y = [0.0f32; 4];
    let mut buf_z = [0.0f32; 4];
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
                    contacts += 1;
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
            contacts += 1;
        }
    }
    contacts
}
