use anyhow::{Result, anyhow};
use serde::Serialize;
use std::path::PathBuf;

use crate::core::{Batch, RunReport, Stage, Stage2SecondaryStats, Stage2Stats};

const RG_MIN_MULT: f32 = 1.5;
const RG_MAX_MULT: f32 = 3.0;

#[derive(Debug, Serialize, Clone)]
pub struct Stage2StabilityStats {
    pub contact_density_score: f32,
    pub secondary_structure_balance_score: f32,
    pub compactness_score: f32,
    pub stability_score: f32,
}

pub struct Stage2Stability;

impl Stage2Stability {
    pub fn new() -> Self {
        Self
    }
}

impl Stage for Stage2Stability {
    fn name(&self) -> &'static str {
        "stage2_3_stability"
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
            let entry = &mut report.entries[idx];
            let stage2 = match entry.stage2.clone() {
                Some(stats) => stats,
                None => {
                    entry.stage2_3 = Some(Stage2StabilityStats {
                        contact_density_score: 0.0,
                        secondary_structure_balance_score: 0.0,
                        compactness_score: 0.0,
                        stability_score: 0.0,
                    });
                    continue;
                }
            };
            let stage2_5 = match entry.stage2_5.clone() {
                Some(stats) => stats,
                None => {
                    entry.stage2_3 = Some(Stage2StabilityStats {
                        contact_density_score: 0.0,
                        secondary_structure_balance_score: 0.0,
                        compactness_score: 0.0,
                        stability_score: 0.0,
                    });
                    continue;
                }
            };
            let protein = &batch.proteins[idx];
            let mask = &batch.bad_masks[idx];
            let stats = compute_stability_stats(protein, mask, &stage2, &stage2_5)?;
            entry.stage2_3 = Some(stats);
        }

        Ok(())
    }
}

pub(crate) fn compute_stability_stats(
    protein: &crate::core::Protein,
    mask: &[u8],
    stage2: &Stage2Stats,
    stage2_5: &Stage2SecondaryStats,
) -> Result<Stage2StabilityStats> {
    if mask.len() != protein.n_res {
        return Err(anyhow!("bad mask length mismatch"));
    }
    let n_valid = mask.iter().filter(|v| **v == 0).count().max(1) as f32;

    let contact_density_score = (stage2.contacts_per_residue / 6.0_f32).clamp(0.0, 1.0);

    let structured = stage2_5.helix_residues + stage2_5.strand_residues;
    let total = structured + stage2_5.loop_residues + stage2_5.short_loop_residues;
    let structured_fraction = if total > 0 {
        structured as f32 / total as f32
    } else {
        0.0
    };
    let balance = if stage2_5.helix_residues == 0 || stage2_5.strand_residues == 0 {
        0.2_f32
    } else {
        let min = stage2_5.helix_residues.min(stage2_5.strand_residues) as f32;
        let max = stage2_5.helix_residues.max(stage2_5.strand_residues) as f32;
        (min / max).clamp(0.0, 1.0)
    };
    let secondary_structure_balance_score =
        (structured_fraction * (0.5_f32 + 0.5_f32 * balance)).clamp(0.0, 1.0);

    let n_res = n_valid.max(1.0);
    let expected_min = RG_MIN_MULT * n_res.cbrt();
    let expected_max = RG_MAX_MULT * n_res.cbrt();
    let rg_mid = 0.5_f32 * (expected_min + expected_max);
    let rg_half = 0.5_f32 * (expected_max - expected_min).max(1e-6_f32);
    let rg_score =
        (1.0_f32 - ((stage2.radius_of_gyration - rg_mid).abs() / rg_half)).clamp(0.0, 1.0);
    let mut compactness_score = (0.6_f32 * rg_score
        + 0.4_f32 * stage2.largest_fragment_fraction.clamp(0.0, 1.0))
    .clamp(0.0, 1.0);
    if stage2.fragment_count > 1 {
        compactness_score *= 0.9;
    }

    // Weighted blend with penalties for high loop fraction and fragmentation.
    let mut stability_score = (0.40_f32 * contact_density_score
        + 0.35_f32 * secondary_structure_balance_score
        + 0.25_f32 * compactness_score)
        .clamp(0.0, 1.0);

    let loop_fraction =
        (stage2_5.loop_residues + stage2_5.short_loop_residues) as f32 / total.max(1) as f32;
    if loop_fraction > 0.5_f32 {
        stability_score *= 0.85_f32;
    }
    if stage2.fragment_count > 1 {
        stability_score *= 0.9_f32;
    }

    Ok(Stage2StabilityStats {
        contact_density_score,
        secondary_structure_balance_score,
        compactness_score,
        stability_score: stability_score.clamp(0.0, 1.0),
    })
}
