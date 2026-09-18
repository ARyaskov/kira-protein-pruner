use anyhow::{Result, anyhow};
use serde::Serialize;
use std::path::PathBuf;

use crate::core::{Batch, RunReport, Stage};

#[derive(Debug, Clone, Copy)]
pub enum Backend {
    Scalar,
    Simd,
}

#[derive(Debug, Serialize, Clone)]
pub struct Stage1Stats {
    /// Peptide bonds that exist in the numbering but are geometrically wrong
    /// (CA–CA outside 3.0–4.6 Å). These are modelling errors.
    pub broken_bonds: u32,
    /// Consecutive residues in the file whose author numbering is *not*
    /// consecutive, i.e. the deposition does not model the residues between
    /// them. A disordered surface loop left out of a crystal structure shows
    /// up here, and the long CA–CA distance across it is expected rather than
    /// broken. Counted separately so that an experimental structure with
    /// unmodelled loops is not rejected for bad geometry.
    pub unmodelled_gaps: u32,
    /// `broken_bonds + unmodelled_gaps`, i.e. every CA–CA step that exceeded
    /// the peptide-bond window, however it was classified.
    pub long_steps_total: u32,
    /// Mean CA–CA distance over bonds that are expected to exist.
    pub mean_dist: f32,
    /// Largest |d − 3.8| over bonds that are expected to exist. Gaps are
    /// excluded, so a single unmodelled loop no longer dominates this number.
    pub max_dev: f32,
    pub backend: String,
    pub warning: Option<String>,
}

#[derive(Debug, Clone, Default)]
pub struct Stage1Cache {
    pub chains: Vec<ChainDistances>,
}

#[derive(Debug, Clone)]
pub struct ChainDistances {
    pub chain_id: u8,
    pub start: usize,
    pub len: usize,
    pub distances: Vec<f32>,
    /// `sequential[i]` is true when the step from residue `start + i` to
    /// `start + i + 1` is a peptide bond the numbering says should exist.
    /// False marks an unmodelled gap, which downstream stages must not treat
    /// as broken geometry.
    pub sequential: Vec<bool>,
}

pub struct Stage1Geometry {
    max_broken_bonds: u32,
    backend: Backend,
}

impl Stage1Geometry {
    pub fn new(max_broken_bonds: u32, backend: Backend) -> Self {
        Self {
            max_broken_bonds,
            backend,
        }
    }
}

impl Stage for Stage1Geometry {
    fn name(&self) -> &'static str {
        "stage1_geometry"
    }

    fn run(&self, _inputs: &[PathBuf], batch: &mut Batch, report: &mut RunReport) -> Result<()> {
        if report.entries.len() != batch.proteins.len() {
            return Err(anyhow!(
                "report entries ({}) do not match proteins ({})",
                report.entries.len(),
                batch.proteins.len()
            ));
        }

        if batch.stage1_cache.len() != batch.proteins.len() {
            batch.stage1_cache = vec![Stage1Cache::default(); batch.proteins.len()];
        }

        for (idx, protein) in batch.proteins.iter().enumerate() {
            let (stats, reject, cache) =
                compute_stats(protein, self.backend, self.max_broken_bonds)?;
            let entry = &mut report.entries[idx];
            entry.stage1 = Some(stats);
            entry.reject = entry.reject || reject;
            if reject && entry.reject_reason.is_none() {
                entry.reject_reason = Some("too_many_broken_bonds".to_string());
            }
            batch.stage1_cache[idx] = cache;
        }
        Ok(())
    }
}

fn compute_stats(
    protein: &crate::core::Protein,
    backend: Backend,
    max_broken_bonds: u32,
) -> Result<(Stage1Stats, bool, Stage1Cache)> {
    let mut broken = 0u32;
    let mut gaps = 0u32;
    let mut sum = 0.0f32;
    let mut count = 0usize;
    let mut max_dev = 0.0f32;
    let mut warning: Option<String> = None;
    let mut actual_backend = backend;
    let mut chains = Vec::new();

    let n = protein.n_res;
    if n < 2 {
        let stats = Stage1Stats {
            broken_bonds: 0,
            unmodelled_gaps: 0,
            long_steps_total: 0,
            mean_dist: 0.0,
            max_dev: 0.0,
            backend: backend_name(actual_backend),
            warning,
        };
        let cache = Stage1Cache { chains };
        return Ok((stats, false, cache));
    }

    let mut start = 0usize;
    while start < n {
        let chain_id = protein.chain_id[start];
        let mut end = start + 1;
        while end < n && protein.chain_id[end] == chain_id {
            end += 1;
        }
        let seg_len = end - start;
        if seg_len >= 2 {
            let (distances, used_backend, seg_warning) = distances_for_segment(
                &protein.ca_x[start..end],
                &protein.ca_y[start..end],
                &protein.ca_z[start..end],
                backend,
            )?;
            if seg_warning.is_some() {
                actual_backend = Backend::Scalar;
                if warning.is_none() {
                    warning = seg_warning;
                }
            } else {
                actual_backend = used_backend;
            }
            let mut sequential = Vec::with_capacity(distances.len());
            for (i, dist) in distances.iter().enumerate() {
                let dist = *dist;
                let expected = protein.is_sequential(start + i);
                sequential.push(expected);
                if !expected {
                    // Unmodelled gap: the residues between these two are
                    // simply absent from the deposition.
                    if dist < 3.0 || dist > 4.6 {
                        gaps += 1;
                    }
                    continue;
                }
                sum += dist;
                count += 1;
                let dev = (dist - 3.8).abs();
                if dev > max_dev {
                    max_dev = dev;
                }
                if dist < 3.0 || dist > 4.6 {
                    broken += 1;
                }
            }
            chains.push(ChainDistances {
                chain_id,
                start,
                len: seg_len,
                distances,
                sequential,
            });
        }
        start = end;
    }

    let mean_dist = if count > 0 { sum / count as f32 } else { 0.0 };
    let reject = broken > max_broken_bonds;

    let stats = Stage1Stats {
        broken_bonds: broken,
        unmodelled_gaps: gaps,
        long_steps_total: broken + gaps,
        mean_dist,
        max_dev,
        backend: backend_name(actual_backend),
        warning,
    };
    let cache = Stage1Cache { chains };
    Ok((stats, reject, cache))
}

fn distances_for_segment(
    ca_x: &[f32],
    ca_y: &[f32],
    ca_z: &[f32],
    backend: Backend,
) -> Result<(Vec<f32>, Backend, Option<String>)> {
    match backend {
        Backend::Scalar => Ok((scalar_distances(ca_x, ca_y, ca_z), Backend::Scalar, None)),
        Backend::Simd => {
            if let Some(dists) = simd_distances(ca_x, ca_y, ca_z) {
                Ok((dists, Backend::Simd, None))
            } else {
                let warning = Some("SIMD backend not available, used scalar".to_string());
                Ok((scalar_distances(ca_x, ca_y, ca_z), Backend::Scalar, warning))
            }
        }
    }
}

fn scalar_distances(ca_x: &[f32], ca_y: &[f32], ca_z: &[f32]) -> Vec<f32> {
    let len = ca_x.len().saturating_sub(1);
    let mut out = Vec::with_capacity(len);
    for i in 0..len {
        let dx = ca_x[i + 1] - ca_x[i];
        let dy = ca_y[i + 1] - ca_y[i];
        let dz = ca_z[i + 1] - ca_z[i];
        let dist = (dx * dx + dy * dy + dz * dz).sqrt();
        out.push(dist);
    }
    out
}

fn simd_distances(ca_x: &[f32], ca_y: &[f32], ca_z: &[f32]) -> Option<Vec<f32>> {
    #[cfg(target_arch = "x86_64")]
    {
        if crate::core::simd::cpu_features::has_avx2() {
            // SAFETY: guarded by runtime feature detection.
            let dists = unsafe { crate::core::simd::avx2::ca_distances(ca_x, ca_y, ca_z) };
            return Some(dists);
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if crate::core::simd::cpu_features::has_neon() {
            // SAFETY: guarded by runtime feature detection.
            let dists = unsafe { crate::core::simd::neon::ca_distances(ca_x, ca_y, ca_z) };
            return Some(dists);
        }
    }
    let _ = (ca_x, ca_y, ca_z);
    None
}

fn backend_name(backend: Backend) -> String {
    match backend {
        Backend::Scalar => "scalar".to_string(),
        Backend::Simd => "simd".to_string(),
    }
}
