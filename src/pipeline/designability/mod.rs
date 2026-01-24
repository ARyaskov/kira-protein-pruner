use anyhow::{Result, anyhow};
use serde::Serialize;
use std::path::PathBuf;

use crate::core::{
    Batch, RunReport, Stage, Stage2DomainStats, Stage2SecondaryStats, Stage2StabilityStats,
};

#[derive(Debug, Serialize, Clone, Copy, PartialEq, Eq)]
pub enum DesignabilityClass {
    #[serde(rename = "A_DesignReady")]
    ADesignReady,
    #[serde(rename = "B_MinorRedesign")]
    BMinorRedesign,
    #[serde(rename = "C_MajorRedesign")]
    CMajorRedesign,
    #[serde(rename = "D_NotRecommended")]
    DNotRecommended,
}

#[derive(Debug, Serialize, Clone)]
pub struct Stage2DesignabilityStats {
    pub designability_class: DesignabilityClass,
}

pub struct Stage2Designability;

impl Stage2Designability {
    pub fn new() -> Self {
        Self
    }
}

impl Stage for Stage2Designability {
    fn name(&self) -> &'static str {
        "stage2_4_designability"
    }

    fn run(&self, _inputs: &[PathBuf], batch: &mut Batch, report: &mut RunReport) -> Result<()> {
        if report.entries.len() != batch.proteins.len() {
            return Err(anyhow!(
                "report entries ({}) do not match proteins ({})",
                report.entries.len(),
                batch.proteins.len()
            ));
        }

        for idx in 0..batch.proteins.len() {
            let entry = &mut report.entries[idx];
            let stats = match (
                entry.stage2_1.clone(),
                entry.stage2_3.clone(),
                entry.stage2_5.clone(),
            ) {
                (Some(domain), Some(stability), Some(secondary)) => {
                    compute_designability_stats(&domain, &stability, &secondary)
                }
                _ => Stage2DesignabilityStats {
                    designability_class: DesignabilityClass::DNotRecommended,
                },
            };
            entry.stage2_4 = Some(stats);
        }

        Ok(())
    }
}

pub(crate) fn compute_designability_stats(
    domain: &Stage2DomainStats,
    stability: &Stage2StabilityStats,
    secondary: &Stage2SecondaryStats,
) -> Stage2DesignabilityStats {
    let loop_fraction = secondary.loop_fraction;
    let stability_score = stability.stability_score;
    // Thresholds align with designability bands in the CLI description.
    let class = if stability_score >= 0.8
        && domain.domain_class == crate::core::DomainClass::SingleDomain
        && loop_fraction <= 0.35
    {
        DesignabilityClass::ADesignReady
    } else if stability_score >= 0.65 {
        DesignabilityClass::BMinorRedesign
    } else if stability_score >= 0.45 {
        DesignabilityClass::CMajorRedesign
    } else {
        DesignabilityClass::DNotRecommended
    };

    Stage2DesignabilityStats {
        designability_class: class,
    }
}
