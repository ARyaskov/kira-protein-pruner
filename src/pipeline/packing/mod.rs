use anyhow::{Result, anyhow};
use rayon::prelude::*;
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

        let results: Vec<Result<Stage3PackingStats>> = batch
            .proteins
            .par_iter()
            .zip(batch.bad_masks.par_iter())
            .map(|(protein, mask)| compute_packing_stats(protein, mask))
            .collect();
        for (idx, stats) in results.into_iter().enumerate() {
            report.entries[idx].stage3_1 = Some(stats?);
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
    crate::core::simd::local_contacts::count_local_contacts_same_chain(protein, mask, idx, radius)
}
