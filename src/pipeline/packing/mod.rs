#![allow(unsafe_op_in_unsafe_fn)]

use anyhow::{Result, anyhow};
use serde::Serialize;
use std::path::PathBuf;

use crate::core::{Batch, RunReport, Stage};

const DENSITY_RADIUS: f32 = 10.0;
const CORE_CONTACT_MIN: usize = 8;
const CAVITY_DENSITY_MAX: usize = 3;
const DENSITY_SCALE: f32 = 12.0;

#[derive(Debug, Serialize, Clone)]
pub struct Stage3PackingStats {
    pub mean_core_density: f32,
    pub min_core_density: f32,
    pub cavity_count: usize,
    pub largest_cavity_score: f32,
    pub core_packing_score: f32,
    pub packing_warning: Option<String>,
}

pub struct Stage3Packing;

impl Stage3Packing {
    pub fn new() -> Self {
        Self
    }
}

impl Stage for Stage3Packing {
    fn name(&self) -> &'static str {
        "stage3_1_packing"
    }

    fn run(&self, _inputs: &[PathBuf], batch: &mut Batch, report: &mut RunReport) -> Result<()> {
        if report.entries.len() != batch.proteins.len() {
            return Err(anyhow!(
                "report entries ({}) do not match proteins ({})",
                report.entries.len(),
                batch.proteins.len()
            ));
        }
        if batch.bad_masks.len() != batch.proteins.len() {
            return Err(anyhow!("missing bad-region masks"));
        }

        for idx in 0..batch.proteins.len() {
            let protein = &batch.proteins[idx];
            let mask = &batch.bad_masks[idx];
            let stats = compute_packing_stats(protein, mask)?;
            report.entries[idx].stage3_1 = Some(stats);
        }

        Ok(())
    }
}

pub(crate) fn compute_packing_stats(
    protein: &crate::core::Protein,
    mask: &[u8],
) -> Result<Stage3PackingStats> {
    if mask.len() != protein.n_res {
        return Err(anyhow!("bad mask length mismatch"));
    }
    let n = protein.n_res;
    if n == 0 {
        return Ok(Stage3PackingStats {
            mean_core_density: 0.0,
            min_core_density: 0.0,
            cavity_count: 0,
            largest_cavity_score: 0.0,
            core_packing_score: 0.0,
            packing_warning: Some("no_residues".to_string()),
        });
    }

    let mut core_densities = Vec::new();
    let mut cavity_run = 0usize;
    let mut largest_cavity_run = 0usize;
    let mut cavity_count = 0usize;

    let mut last_chain = None;
    // Local density in a fixed-radius sphere approximates packing quality.
    for i in 0..n {
        if mask[i] != 0 {
            continue;
        }
        if last_chain.map_or(true, |chain| chain != protein.chain_id[i]) {
            cavity_run = 0;
            last_chain = Some(protein.chain_id[i]);
        }
        let contact_count = local_contacts(protein, mask, i, DENSITY_RADIUS);
        if contact_count >= CORE_CONTACT_MIN {
            core_densities.push(contact_count as f32);
            if contact_count <= CAVITY_DENSITY_MAX {
                cavity_run += 1;
                if cavity_run == 1 {
                    cavity_count += 1;
                }
                if cavity_run > largest_cavity_run {
                    largest_cavity_run = cavity_run;
                }
            } else {
                cavity_run = 0;
            }
        }
    }

    let mean_core_density = if core_densities.is_empty() {
        0.0
    } else {
        core_densities.iter().sum::<f32>() / core_densities.len() as f32
    };
    let min_core_density = if core_densities.is_empty() {
        0.0
    } else {
        core_densities
            .iter()
            .cloned()
            .fold(f32::INFINITY, f32::min)
            .min(DENSITY_SCALE)
    };

    let mean_norm = (mean_core_density / DENSITY_SCALE).clamp(0.0, 1.0);
    let min_norm = (min_core_density / DENSITY_SCALE).clamp(0.0, 1.0);
    let largest_cavity_score = (largest_cavity_run as f32 / 10.0).clamp(0.0, 1.0);
    let core_packing_score = (0.6 * mean_norm + 0.4 * min_norm).clamp(0.0, 1.0);

    let mut warning = None;
    if core_packing_score < 0.45 {
        warning = Some("core_underpacked".to_string());
    } else if cavity_count >= 3 || largest_cavity_run >= 6 {
        warning = Some("cavities_detected".to_string());
    }

    Ok(Stage3PackingStats {
        mean_core_density,
        min_core_density,
        cavity_count,
        largest_cavity_score,
        core_packing_score,
        packing_warning: warning,
    })
}

fn local_contacts(protein: &crate::core::Protein, mask: &[u8], idx: usize, radius: f32) -> usize {
    let r2 = radius * radius;
    let mut count_fn: fn(&crate::core::Protein, &[u8], usize, f32) -> usize = local_contacts_scalar;
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            count_fn = local_contacts_avx2;
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            count_fn = local_contacts_neon;
        }
    }
    count_fn(protein, mask, idx, r2)
}

fn local_contacts_scalar(
    protein: &crate::core::Protein,
    mask: &[u8],
    idx: usize,
    r2: f32,
) -> usize {
    let mut count = 0usize;
    let ax = protein.ca_x[idx];
    let ay = protein.ca_y[idx];
    let az = protein.ca_z[idx];
    let chain_id = protein.chain_id[idx];
    for j in 0..protein.n_res {
        if j == idx || mask[j] != 0 {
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
fn local_contacts_avx2(protein: &crate::core::Protein, mask: &[u8], idx: usize, r2: f32) -> usize {
    unsafe { local_contacts_avx2_impl(protein, mask, idx, r2) }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn local_contacts_avx2_impl(
    protein: &crate::core::Protein,
    mask: &[u8],
    idx: usize,
    r2: f32,
) -> usize {
    use std::arch::x86_64::*;
    let mut count = 0usize;
    let ax = protein.ca_x[idx];
    let ay = protein.ca_y[idx];
    let az = protein.ca_z[idx];
    let chain_id = protein.chain_id[idx];

    let mut buf_x = [0.0f32; 8];
    let mut buf_y = [0.0f32; 8];
    let mut buf_z = [0.0f32; 8];
    let mut lanes = 0usize;

    for j in 0..protein.n_res {
        if j == idx || mask[j] != 0 {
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
                if dist2_buf[lane] <= r2 {
                    count += 1;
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
        if dist2 <= r2 {
            count += 1;
        }
    }
    count
}

#[cfg(target_arch = "aarch64")]
fn local_contacts_neon(protein: &crate::core::Protein, mask: &[u8], idx: usize, r2: f32) -> usize {
    unsafe { local_contacts_neon_impl(protein, mask, idx, r2) }
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn local_contacts_neon_impl(
    protein: &crate::core::Protein,
    mask: &[u8],
    idx: usize,
    r2: f32,
) -> usize {
    use std::arch::aarch64::*;
    let mut count = 0usize;
    let ax = protein.ca_x[idx];
    let ay = protein.ca_y[idx];
    let az = protein.ca_z[idx];
    let chain_id = protein.chain_id[idx];

    let mut buf_x = [0.0f32; 4];
    let mut buf_y = [0.0f32; 4];
    let mut buf_z = [0.0f32; 4];
    let mut lanes = 0usize;

    for j in 0..protein.n_res {
        if j == idx || mask[j] != 0 {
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
                if dist2_buf[lane] <= r2 {
                    count += 1;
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
        if dist2 <= r2 {
            count += 1;
        }
    }
    count
}
