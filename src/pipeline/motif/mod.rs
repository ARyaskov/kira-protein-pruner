use anyhow::{Result, anyhow};
use rayon::prelude::*;
use serde::Serialize;
use std::path::PathBuf;

use crate::core::{Batch, RunReport, Stage};

const GLY_LOOP_MIN_LEN: usize = 10;
const GLY_FRACTION_MIN: f32 = 0.30;
const CHARGED_CLUSTER_LEN: usize = 8;
const CHARGED_CLUSTER_MIN: usize = 6;
const SIGNAL_HELIX_MIN_LEN: usize = 12;
const SIGNAL_WINDOW_LEN: usize = 25;
const TM_HELIX_MIN_LEN: usize = 18;
const HYDRO_FRACTION_MIN: f32 = 0.60;

#[derive(Debug, Serialize, Clone, Copy, PartialEq, Eq)]
pub enum MotifFlag {
    GlyRichLoop,
    ChargedCluster,
    SignalPeptideLike,
    TransmembraneLike,
}

#[derive(Debug, Serialize, Clone)]
pub struct Stage3MotifStats {
    pub motif_flags: Vec<MotifFlag>,
    pub motif_contamination_score: f32,
}

pub struct Stage3Motif {
    min_helix_len: usize,
    min_strand_len: usize,
}

impl Stage3Motif {
    pub fn new(min_helix_len: usize, min_strand_len: usize) -> Self {
        Self {
            min_helix_len,
            min_strand_len,
        }
    }
}

impl Stage for Stage3Motif {
    fn name(&self) -> &'static str {
        "stage3_3_motif"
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

        let min_helix = self.min_helix_len;
        let min_strand = self.min_strand_len;
        let labels: Vec<Vec<u8>> = (0..batch.proteins.len())
            .map(|idx| batch.ensure_secondary(idx).labels.clone())
            .collect();
        let results: Vec<Result<Stage3MotifStats>> = batch
            .proteins
            .par_iter()
            .zip(batch.bad_masks.par_iter())
            .zip(labels.par_iter())
            .map(|((protein, mask), l)| {
                compute_motif_stats(protein, mask, Some(l), min_helix, min_strand)
            })
            .collect();
        for (idx, stats) in results.into_iter().enumerate() {
            report.entries[idx].stage3_3 = Some(stats?);
        }

        Ok(())
    }
}

pub(crate) fn compute_motif_stats(
    protein: &crate::core::Protein,
    mask: &[u8],
    // Precomputed secondary-structure labels for this protein and mask.
    // `None` recomputes them; the stage passes the batch's cached
    // assignment so DSSP runs once per input rather than once per stage.
    labels: Option<&[u8]>,
    min_helix_len: usize,
    min_strand_len: usize,
) -> Result<Stage3MotifStats> {
    if mask.len() != protein.n_res {
        return Err(anyhow!("bad mask length mismatch"));
    }
    let owned;
    let labels: &[u8] = match labels {
        Some(l) if l.len() == protein.n_res => l,
        _ => {
            owned = crate::pipeline::secondary::compute_secondary_labels(protein, mask);
            &owned
        }
    };
    let effective = crate::pipeline::secondary::apply_secondary_thresholds(
        protein,
        mask,
        labels,
        min_helix_len,
        min_strand_len,
    );
    let loops = crate::pipeline::secondary::collect_loop_segments_with_thresholds(
        protein,
        mask,
        labels,
        min_helix_len,
        min_strand_len,
    );

    let mut flags = Vec::new();

    if loops
        .iter()
        .any(|seg| is_gly_rich_loop(protein, seg.start_res, seg.end_res))
    {
        flags.push(MotifFlag::GlyRichLoop);
    }
    if has_charged_cluster(protein, mask) {
        flags.push(MotifFlag::ChargedCluster);
    }
    if has_signal_peptide_like(protein, &effective) {
        flags.push(MotifFlag::SignalPeptideLike);
    }
    if has_transmembrane_like(protein, &effective) {
        flags.push(MotifFlag::TransmembraneLike);
    }

    let contamination = (flags.len() as f32 / 4.0).clamp(0.0, 1.0);
    Ok(Stage3MotifStats {
        motif_flags: flags,
        motif_contamination_score: contamination,
    })
}

fn is_gly_rich_loop(protein: &crate::core::Protein, start: usize, end: usize) -> bool {
    let len = end + 1 - start;
    if len < GLY_LOOP_MIN_LEN {
        return false;
    }
    let mut gly = 0usize;
    for i in start..=end {
        if protein.aa[i] == 5 {
            gly += 1;
        }
    }
    gly as f32 / len as f32 >= GLY_FRACTION_MIN
}

fn has_charged_cluster(protein: &crate::core::Protein, mask: &[u8]) -> bool {
    let n = protein.n_res;
    if n < CHARGED_CLUSTER_LEN {
        return false;
    }
    for i in 0..=(n - CHARGED_CLUSTER_LEN) {
        let mut charged = 0usize;
        for j in 0..CHARGED_CLUSTER_LEN {
            let idx = i + j;
            if mask[idx] != 0 {
                continue;
            }
            if is_charged(protein.aa[idx]) {
                charged += 1;
            }
        }
        if charged >= CHARGED_CLUSTER_MIN {
            return true;
        }
    }
    false
}

fn has_signal_peptide_like(protein: &crate::core::Protein, labels: &[u8]) -> bool {
    let n = protein.n_res.min(SIGNAL_WINDOW_LEN);
    let mut i = 0usize;
    while i < n {
        if labels[i] != 1 {
            i += 1;
            continue;
        }
        let mut len = 1usize;
        i += 1;
        while i < n && labels[i] == 1 {
            len += 1;
            i += 1;
        }
        if len >= SIGNAL_HELIX_MIN_LEN {
            let start = i - len;
            let mut hydro = 0usize;
            for idx in start..(start + len) {
                if is_hydrophobic(protein.aa[idx]) {
                    hydro += 1;
                }
            }
            let fraction = hydro as f32 / len as f32;
            if fraction >= HYDRO_FRACTION_MIN {
                return true;
            }
        }
    }
    false
}

fn has_transmembrane_like(protein: &crate::core::Protein, labels: &[u8]) -> bool {
    let n = protein.n_res;
    let mut i = 0usize;
    while i < n {
        if labels[i] != 1 {
            i += 1;
            continue;
        }
        let mut len = 1usize;
        i += 1;
        while i < n && labels[i] == 1 {
            len += 1;
            i += 1;
        }
        if len >= TM_HELIX_MIN_LEN {
            let start = i - len;
            let mut hydro = 0usize;
            for idx in start..(start + len) {
                if is_hydrophobic(protein.aa[idx]) {
                    hydro += 1;
                }
            }
            let fraction = hydro as f32 / len as f32;
            if fraction >= HYDRO_FRACTION_MIN {
                return true;
            }
        }
    }
    false
}

fn is_charged(aa: u8) -> bool {
    matches!(aa, 2 | 3 | 8 | 14)
}

fn is_hydrophobic(aa: u8) -> bool {
    matches!(aa, 0 | 1 | 4 | 7 | 9 | 10 | 17 | 18 | 19)
}
