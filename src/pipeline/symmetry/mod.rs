use anyhow::{Result, anyhow};
use rayon::prelude::*;
use serde::Serialize;
use std::path::PathBuf;

use crate::core::{Batch, RunReport, Stage};

const MIN_REPEAT_LEN: usize = 12;
const MAX_REPEAT_LEN: usize = 24;
const RMSD_THRESHOLD: f32 = 2.5;

#[derive(Debug, Serialize, Clone, Copy, PartialEq, Eq)]
pub enum SymmetryHint {
    None,
    RepeatLike,
    PseudoSymmetric,
}

#[derive(Debug, Serialize, Clone)]
pub struct Stage3SymmetryStats {
    pub repeat_count: usize,
    pub repeat_length_estimate: usize,
    pub has_symmetry: bool,
    pub symmetry_hint: SymmetryHint,
}

pub struct Stage3Symmetry;

impl Stage3Symmetry {
    pub fn new() -> Self {
        Self
    }
}

impl Stage for Stage3Symmetry {
    fn name(&self) -> &'static str {
        "stage3_2_symmetry"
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

        let results: Vec<Result<Stage3SymmetryStats>> = batch
            .proteins
            .par_iter()
            .zip(batch.bad_masks.par_iter())
            .map(|(protein, mask)| compute_symmetry_stats(protein, mask))
            .collect();
        for (idx, stats) in results.into_iter().enumerate() {
            report.entries[idx].stage3_2 = Some(stats?);
        }

        Ok(())
    }
}

pub(crate) fn compute_symmetry_stats(
    protein: &crate::core::Protein,
    mask: &[u8],
) -> Result<Stage3SymmetryStats> {
    if mask.len() != protein.n_res {
        return Err(anyhow!("bad mask length mismatch"));
    }
    let mut repeat_count = 0usize;
    let mut repeat_length_estimate = 0usize;
    let mut pseudo = false;

    let chain_ranges = chain_ranges(protein);
    for (_chain_id, start, end) in chain_ranges {
        let len = end - start;
        if len < 2 * MIN_REPEAT_LEN {
            continue;
        }
        let max_len = MAX_REPEAT_LEN.min(len / 2);
        for win in MIN_REPEAT_LEN..=max_len {
            let mut found = false;
            let mut i = start;
            while i + win <= end {
                let mut j = i + win;
                while j + win <= end {
                    if fragment_rmsd(protein, mask, i, j, win) < RMSD_THRESHOLD {
                        repeat_count += 1;
                        repeat_length_estimate = win;
                        found = true;
                        break;
                    }
                    j += win;
                }
                if found {
                    break;
                }
                i += win;
            }
            if found {
                break;
            }
        }

        if repeat_count == 0 {
            let half = len / 2;
            if half >= MIN_REPEAT_LEN {
                let frag_len = half.min(MAX_REPEAT_LEN).min(len - half);
                let rmsd = fragment_rmsd(protein, mask, start, start + half, frag_len);
                if rmsd < RMSD_THRESHOLD {
                    pseudo = true;
                    repeat_length_estimate = frag_len;
                }
            }
        }
    }

    let symmetry_hint = if repeat_count > 0 {
        SymmetryHint::RepeatLike
    } else if pseudo {
        SymmetryHint::PseudoSymmetric
    } else {
        SymmetryHint::None
    };
    let has_symmetry = symmetry_hint != SymmetryHint::None;

    Ok(Stage3SymmetryStats {
        repeat_count,
        repeat_length_estimate,
        has_symmetry,
        symmetry_hint,
    })
}

fn fragment_rmsd(
    protein: &crate::core::Protein,
    mask: &[u8],
    start_a: usize,
    start_b: usize,
    len: usize,
) -> f32 {
    if len == 0 {
        return f32::INFINITY;
    }
    let mut sum_a = [0.0f32; 3];
    let mut sum_b = [0.0f32; 3];
    let mut count = 0usize;
    for i in 0..len {
        let ia = start_a + i;
        let ib = start_b + i;
        if mask[ia] != 0 || mask[ib] != 0 {
            continue;
        }
        sum_a[0] += protein.ca_x[ia];
        sum_a[1] += protein.ca_y[ia];
        sum_a[2] += protein.ca_z[ia];
        sum_b[0] += protein.ca_x[ib];
        sum_b[1] += protein.ca_y[ib];
        sum_b[2] += protein.ca_z[ib];
        count += 1;
    }
    if count == 0 {
        return f32::INFINITY;
    }
    let inv = 1.0f32 / count as f32;
    let mean_a = [sum_a[0] * inv, sum_a[1] * inv, sum_a[2] * inv];
    let mean_b = [sum_b[0] * inv, sum_b[1] * inv, sum_b[2] * inv];
    let mut rms_sum = 0.0f32;
    for i in 0..len {
        let ia = start_a + i;
        let ib = start_b + i;
        if mask[ia] != 0 || mask[ib] != 0 {
            continue;
        }
        let dx = (protein.ca_x[ia] - mean_a[0]) - (protein.ca_x[ib] - mean_b[0]);
        let dy = (protein.ca_y[ia] - mean_a[1]) - (protein.ca_y[ib] - mean_b[1]);
        let dz = (protein.ca_z[ia] - mean_a[2]) - (protein.ca_z[ib] - mean_b[2]);
        rms_sum += dx * dx + dy * dy + dz * dz;
    }
    (rms_sum * inv).sqrt()
}

fn chain_ranges(protein: &crate::core::Protein) -> Vec<(u8, usize, usize)> {
    let mut ranges = Vec::new();
    let mut start = 0usize;
    while start < protein.n_res {
        let chain_id = protein.chain_id[start];
        let mut end = start + 1;
        while end < protein.n_res && protein.chain_id[end] == chain_id {
            end += 1;
        }
        ranges.push((chain_id, start, end));
        start = end;
    }
    ranges
}
