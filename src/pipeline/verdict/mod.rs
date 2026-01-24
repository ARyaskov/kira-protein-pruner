use anyhow::{Result, anyhow};
use serde::Serialize;
use std::collections::BTreeMap;
use std::path::PathBuf;

use crate::core::{
    Batch, RunReport, Stage, Stage2SecondaryStats, Stage2StabilityStats, Stage3InterfaceStats,
    Stage3MotifStats, Stage3PackingStats,
};

#[derive(Debug, Serialize, Clone, Copy, PartialEq, Eq)]
pub enum ModeVerdict {
    Ready,
    Fixable,
    NotRecommended,
}

#[derive(Debug, Serialize, Clone)]
pub struct Stage4ModeVerdicts {
    pub per_mode_verdicts: BTreeMap<String, ModeVerdict>,
}

pub struct Stage4Verdict;

impl Stage4Verdict {
    pub fn new() -> Self {
        Self
    }
}

impl Stage for Stage4Verdict {
    fn name(&self) -> &'static str {
        "stage4_0_verdicts"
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
                entry.stage2_5.clone(),
                entry.stage2_3.clone(),
                entry.stage3_0.clone(),
                entry.stage3_1.clone(),
                entry.stage3_3.clone(),
            ) {
                (Some(sec), Some(stab), Some(interface), Some(packing), Some(motif)) => {
                    compute_mode_verdicts(&sec, &stab, &interface, &packing, &motif)
                }
                _ => Stage4ModeVerdicts {
                    per_mode_verdicts: default_verdicts(ModeVerdict::NotRecommended),
                },
            };
            entry.stage4_0 = Some(stats);
        }

        Ok(())
    }
}

pub(crate) fn compute_mode_verdicts(
    secondary: &Stage2SecondaryStats,
    stability: &Stage2StabilityStats,
    interface: &Stage3InterfaceStats,
    packing: &Stage3PackingStats,
    motif: &Stage3MotifStats,
) -> Stage4ModeVerdicts {
    let loop_fraction = secondary.loop_fraction;
    let stability_score = stability.stability_score;
    let packing_score = packing.core_packing_score;
    let contamination = motif.motif_contamination_score;

    // Mode thresholds favor stability and packing for scaffolds, interfaces for binders.
    let scaffold = if stability_score >= 0.7
        && packing_score >= 0.6
        && contamination <= 0.4
        && loop_fraction <= 0.4
    {
        ModeVerdict::Ready
    } else if stability_score >= 0.55 && packing_score >= 0.45 && contamination <= 0.6 {
        ModeVerdict::Fixable
    } else {
        ModeVerdict::NotRecommended
    };

    let binder =
        if interface.has_candidate_interface && stability_score >= 0.6 && packing_score >= 0.5 {
            ModeVerdict::Ready
        } else if interface.has_candidate_interface && stability_score >= 0.5 {
            ModeVerdict::Fixable
        } else {
            ModeVerdict::NotRecommended
        };

    let enzyme = if stability_score >= 0.75 && packing_score >= 0.6 && contamination <= 0.35 {
        ModeVerdict::Ready
    } else if stability_score >= 0.6 && packing_score >= 0.5 {
        ModeVerdict::Fixable
    } else {
        ModeVerdict::NotRecommended
    };

    let mut map = BTreeMap::new();
    map.insert("scaffold".to_string(), scaffold);
    map.insert("binder".to_string(), binder);
    map.insert("enzyme".to_string(), enzyme);

    Stage4ModeVerdicts {
        per_mode_verdicts: map,
    }
}

fn default_verdicts(verdict: ModeVerdict) -> BTreeMap<String, ModeVerdict> {
    let mut map = BTreeMap::new();
    map.insert("scaffold".to_string(), verdict);
    map.insert("binder".to_string(), verdict);
    map.insert("enzyme".to_string(), verdict);
    map
}
