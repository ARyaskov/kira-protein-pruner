//! Edition-2024 note: SIMD intrinsic functions in this file opt out of the
//! `unsafe_op_in_unsafe_fn` lint locally via `#[allow(...)]`. Wrapping each
//! of the ~50 individual intrinsic calls in `unsafe {}` would obscure the
//! safety contract, which is the same for the whole body (caller has already
//! verified the relevant CPU feature via the cached `cpu_features` module).

use anyhow::{Result, anyhow};
use serde::Serialize;
use std::path::PathBuf;

use crate::core::{Batch, RunReport, Stage};

const CONTACT_CUTOFF: f32 = 8.0;
const MIN_LARGEST_FRAGMENT_FRACTION: f32 = 0.6;
const MAX_VOLUME_PER_RESIDUE: f32 = 2000.0;

#[derive(Debug, Serialize, Clone)]
pub struct Stage2Stats {
    pub radius_of_gyration: f32,
    pub contacts_per_residue: f32,
    pub fragment_count: usize,
    pub largest_fragment_fraction: f32,
}

pub struct Stage2Topology {
    rg_min_mult: f32,
    rg_max_mult: f32,
    min_contacts: f32,
    max_fragments: usize,
    hard_reject: bool,
}

impl Stage2Topology {
    pub fn new(
        rg_min_mult: f32,
        rg_max_mult: f32,
        min_contacts: f32,
        max_fragments: usize,
        hard_reject: bool,
    ) -> Self {
        Self {
            rg_min_mult,
            rg_max_mult,
            min_contacts,
            max_fragments,
            hard_reject,
        }
    }
}

impl Stage for Stage2Topology {
    fn name(&self) -> &'static str {
        "stage2_topology"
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
            let (stats, reject_reason) = compute_topology_stats(
                protein,
                mask,
                self.rg_min_mult,
                self.rg_max_mult,
                self.min_contacts,
                self.max_fragments,
                None,
            )?;
            let entry = &mut report.entries[idx];
            entry.stage2 = Some(stats);
            if batch.contact_graph_chain.len() != batch.proteins.len() {
                batch.contact_graph_chain = vec![None; batch.proteins.len()];
            }
            if batch.contact_graph_chain[idx].is_none() {
                batch.contact_graph_chain[idx] = Some(
                    crate::core::contact_graph::build_contact_graph(protein, mask, CONTACT_CUTOFF),
                );
            }
            if let Some(reason) = reject_reason {
                entry.reject = true;
                if entry.reject_reason.is_none() {
                    entry.reject_reason = Some(reason);
                }
                if self.hard_reject {
                }
            }
        }

        Ok(())
    }
}

pub(crate) fn compute_topology_stats(
    protein: &crate::core::Protein,
    mask: &[u8],
    rg_min_mult: f32,
    rg_max_mult: f32,
    min_contacts: f32,
    max_fragments: usize,
    contact_graph: Option<&[Vec<usize>]>,
) -> Result<(Stage2Stats, Option<String>)> {
    let n_res = protein.n_res;
    if n_res == 0 {
        let stats = Stage2Stats {
            radius_of_gyration: 0.0,
            contacts_per_residue: 0.0,
            fragment_count: 0,
            largest_fragment_fraction: 0.0,
        };
        return Ok((stats, Some("no_residues".to_string())));
    }
    if mask.len() != n_res {
        return Err(anyhow!("bad mask length mismatch"));
    }

    let mut valid_indices = Vec::with_capacity(n_res);
    for i in 0..n_res {
        if mask[i] == 0 {
            valid_indices.push(i);
        }
    }
    let n_valid = valid_indices.len();
    if n_valid == 0 {
        let stats = Stage2Stats {
            radius_of_gyration: 0.0,
            contacts_per_residue: 0.0,
            fragment_count: 0,
            largest_fragment_fraction: 0.0,
        };
        return Ok((stats, Some("no_valid_residues".to_string())));
    }

    let mut mean_x = 0.0f32;
    let mut mean_y = 0.0f32;
    let mut mean_z = 0.0f32;
    for &i in &valid_indices {
        mean_x += protein.ca_x[i];
        mean_y += protein.ca_y[i];
        mean_z += protein.ca_z[i];
    }
    let inv = 1.0f32 / n_valid as f32;
    mean_x *= inv;
    mean_y *= inv;
    mean_z *= inv;

    let mut rg_sum = 0.0f32;
    let mut min_x = f32::INFINITY;
    let mut min_y = f32::INFINITY;
    let mut min_z = f32::INFINITY;
    let mut max_x = f32::NEG_INFINITY;
    let mut max_y = f32::NEG_INFINITY;
    let mut max_z = f32::NEG_INFINITY;

    for &i in &valid_indices {
        let x = protein.ca_x[i];
        let y = protein.ca_y[i];
        let z = protein.ca_z[i];
        let dx = x - mean_x;
        let dy = y - mean_y;
        let dz = z - mean_z;
        rg_sum += dx * dx + dy * dy + dz * dz;

        if x < min_x {
            min_x = x;
        }
        if y < min_y {
            min_y = y;
        }
        if z < min_z {
            min_z = z;
        }
        if x > max_x {
            max_x = x;
        }
        if y > max_y {
            max_y = y;
        }
        if z > max_z {
            max_z = z;
        }
    }
    let radius_of_gyration = (rg_sum / n_valid as f32).sqrt();

    let dx = (max_x - min_x).max(0.0);
    let dy = (max_y - min_y).max(0.0);
    let dz = (max_z - min_z).max(0.0);
    let volume = dx * dy * dz;
    let volume_per_residue = volume / n_valid as f32;

    let mut contacts = 0usize;
    if let Some(graph) = contact_graph {
        for &ia in &valid_indices {
            if ia >= graph.len() {
                continue;
            }
            for &ib in &graph[ia] {
                if ib > ia && mask[ib] == 0 {
                    contacts += 1;
                }
            }
        }
    } else {
        let cutoff2 = CONTACT_CUTOFF * CONTACT_CUTOFF;
        let mut count_fn: fn(&crate::core::Protein, &[usize], usize, f32) -> usize =
            count_contacts_for_a_scalar;
        #[cfg(target_arch = "x86_64")]
        {
            if crate::core::simd::cpu_features::has_avx2() {
                count_fn = count_contacts_for_a_avx2;
            }
        }
        #[cfg(target_arch = "aarch64")]
        {
            if crate::core::simd::cpu_features::has_neon() {
                count_fn = count_contacts_for_a_neon;
            }
        }

        for a in 0..n_valid {
            contacts += count_fn(protein, valid_indices.as_slice(), a, cutoff2);
        }
    }
    let contacts_per_residue = contacts as f32 / n_valid as f32;

    let mut fragment_count = 0usize;
    let mut largest_fragment = 0usize;
    let mut start = 0usize;
    while start < n_res {
        let chain_id = protein.chain_id[start];
        let mut end = start + 1;
        while end < n_res && protein.chain_id[end] == chain_id {
            end += 1;
        }
        let mut i = start;
        while i < end {
            if mask[i] != 0 {
                i += 1;
                continue;
            }
            fragment_count += 1;
            let mut len = 1usize;
            i += 1;
            while i < end && mask[i] == 0 {
                len += 1;
                i += 1;
            }
            if len > largest_fragment {
                largest_fragment = len;
            }
        }
        start = end;
    }
    let largest_fragment_fraction = largest_fragment as f32 / n_valid as f32;

    let stats = Stage2Stats {
        radius_of_gyration,
        contacts_per_residue,
        fragment_count,
        largest_fragment_fraction,
    };

    let mut reject_reason = None;
    let n_valid_f = n_valid as f32;
    let expected_min = rg_min_mult * n_valid_f.cbrt();
    let expected_max = rg_max_mult * n_valid_f.cbrt();

    if radius_of_gyration < expected_min || radius_of_gyration > expected_max {
        reject_reason = Some("rg_out_of_range".to_string());
    } else if contacts_per_residue < min_contacts {
        reject_reason = Some("low_contact_density".to_string());
    } else if volume_per_residue > MAX_VOLUME_PER_RESIDUE {
        reject_reason = Some("volume_too_large".to_string());
    } else if fragment_count > max_fragments {
        reject_reason = Some("too_many_fragments".to_string());
    } else if largest_fragment_fraction < MIN_LARGEST_FRAGMENT_FRACTION {
        reject_reason = Some("fragment_too_small".to_string());
    }

    Ok((stats, reject_reason))
}

fn count_contacts_for_a_scalar(
    protein: &crate::core::Protein,
    indices: &[usize],
    a: usize,
    cutoff2: f32,
) -> usize {
    let ia = indices[a];
    let ax = protein.ca_x[ia];
    let ay = protein.ca_y[ia];
    let az = protein.ca_z[ia];
    let mut contacts = 0usize;
    for b in (a + 1)..indices.len() {
        let ib = indices[b];
        let dx = protein.ca_x[ib] - ax;
        let dy = protein.ca_y[ib] - ay;
        let dz = protein.ca_z[ib] - az;
        let dist2 = dx * dx + dy * dy + dz * dz;
        if dist2 < cutoff2 {
            contacts += 1;
        }
    }
    contacts
}

#[cfg(target_arch = "x86_64")]
fn count_contacts_for_a_avx2(
    protein: &crate::core::Protein,
    indices: &[usize],
    a: usize,
    cutoff2: f32,
) -> usize {
    unsafe { count_contacts_for_a_avx2_impl(protein, indices, a, cutoff2) }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(unsafe_op_in_unsafe_fn)]
unsafe fn count_contacts_for_a_avx2_impl(
    protein: &crate::core::Protein,
    indices: &[usize],
    a: usize,
    cutoff2: f32,
) -> usize {
    use std::arch::x86_64::*;
    let ia = indices[a];
    let ax = protein.ca_x[ia];
    let ay = protein.ca_y[ia];
    let az = protein.ca_z[ia];
    let mut contacts = 0usize;

    let mut buf_x = [0.0f32; 8];
    let mut buf_y = [0.0f32; 8];
    let mut buf_z = [0.0f32; 8];
    let mut lanes = 0usize;

    for b in (a + 1)..indices.len() {
        let ib = indices[b];
        buf_x[lanes] = protein.ca_x[ib];
        buf_y[lanes] = protein.ca_y[ib];
        buf_z[lanes] = protein.ca_z[ib];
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
fn count_contacts_for_a_neon(
    protein: &crate::core::Protein,
    indices: &[usize],
    a: usize,
    cutoff2: f32,
) -> usize {
    unsafe { count_contacts_for_a_neon_impl(protein, indices, a, cutoff2) }
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
#[allow(unsafe_op_in_unsafe_fn)]
unsafe fn count_contacts_for_a_neon_impl(
    protein: &crate::core::Protein,
    indices: &[usize],
    a: usize,
    cutoff2: f32,
) -> usize {
    use std::arch::aarch64::*;
    let ia = indices[a];
    let ax = protein.ca_x[ia];
    let ay = protein.ca_y[ia];
    let az = protein.ca_z[ia];
    let mut contacts = 0usize;

    let mut buf_x = [0.0f32; 4];
    let mut buf_y = [0.0f32; 4];
    let mut buf_z = [0.0f32; 4];
    let mut lanes = 0usize;

    for b in (a + 1)..indices.len() {
        let ib = indices[b];
        buf_x[lanes] = protein.ca_x[ib];
        buf_y[lanes] = protein.ca_y[ib];
        buf_z[lanes] = protein.ca_z[ib];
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
