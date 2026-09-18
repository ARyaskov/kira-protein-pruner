use anyhow::{Result, anyhow};
use serde::Serialize;
use std::path::PathBuf;

use crate::core::{Batch, RunReport, SalvageCandidate, Stage, Stage4ModeVerdicts};

#[derive(Debug, Serialize, Clone)]
pub struct RecommendedCandidate {
    pub index: usize,
    /// Internal dense chain index; not part of the report.
    #[serde(skip)]
    pub chain_id: u8,
    /// Author chain label as written in the input (`A`, `H`, `AB` …).
    pub chain: String,
    /// Author residue number of the first residue, insertion code included.
    pub auth_start: String,
    /// Author residue number of the last residue, insertion code included.
    pub auth_end: String,
    pub start_res: usize,
    pub end_res: usize,
    pub length: usize,
}

#[derive(Debug, Serialize, Clone)]
pub struct Stage4RecommendationStats {
    pub recommended_action: String,
    pub recommended_candidate: Option<RecommendedCandidate>,
}

pub struct Stage4Recommendation {
    mode: Option<String>,
}

impl Stage4Recommendation {
    pub fn new(mode: Option<String>) -> Self {
        let normalized = mode.map(|m| m.to_ascii_lowercase());
        Self { mode: normalized }
    }
}

impl Stage for Stage4Recommendation {
    fn name(&self) -> &'static str {
        "stage4_1_recommendation"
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
            let verdicts = entry.stage4_0.clone();
            let mut candidate_slice: Vec<SalvageCandidate> = Vec::new();
            if let Some(candidates) = entry.salvage_candidates.as_mut() {
                for cand in candidates.iter_mut() {
                    let cand_stats = build_candidate_recommendation(self.mode.clone(), cand);
                    cand.stage4_1 = Some(cand_stats);
                }
                candidate_slice = candidates.clone();
            }
            let stats = build_recommendation(
                self.mode.clone(),
                verdicts.as_ref(),
                candidate_slice.as_slice(),
            );
            entry.stage4_1 = Some(stats.clone());
            entry.recommended_action = Some(stats.recommended_action.clone());
            entry.recommended_candidate = stats.recommended_candidate.clone();
        }

        Ok(())
    }
}

pub(crate) fn build_recommendation(
    mode: Option<String>,
    verdicts: Option<&Stage4ModeVerdicts>,
    candidates: &[SalvageCandidate],
) -> Stage4RecommendationStats {
    let mode_name = match mode.as_deref() {
        Some("binder") => "binder",
        Some("enzyme") => "enzyme",
        _ => "scaffold",
    };
    let verdict = verdicts
        .and_then(|v| v.per_mode_verdicts.get(mode_name))
        .copied();

    let best_candidate = pick_best_candidate(candidates);
    if let Some(best) = best_candidate.as_ref() {
        let action = format!(
            "Use salvage candidate {} ({} aa) for {} design",
            best.index + 1,
            best.length,
            mode_name
        );
        return Stage4RecommendationStats {
            recommended_action: action,
            recommended_candidate: Some(best.clone()),
        };
    }

    let action = match verdict {
        Some(crate::core::ModeVerdict::Ready) => {
            format!("Proceed with {} design; structure is ready", mode_name)
        }
        Some(crate::core::ModeVerdict::Fixable) => {
            format!(
                "Structure is fixable for {}; consider targeted redesign",
                mode_name
            )
        }
        _ => format!(
            "Reject input for {}; consider redesign or new input",
            mode_name
        ),
    };

    Stage4RecommendationStats {
        recommended_action: action,
        recommended_candidate: None,
    }
}

fn pick_best_candidate(candidates: &[SalvageCandidate]) -> Option<RecommendedCandidate> {
    let mut best: Option<(usize, f32)> = None;
    for (idx, cand) in candidates.iter().enumerate() {
        let stability = cand.stage2_3.stability_score;
        let score = 0.7 * stability + 0.3 * cand.salvage_score.score;
        if let Some((_, best_score)) = best {
            if score <= best_score {
                continue;
            }
        }
        best = Some((idx, score));
    }
    best.map(|(idx, _)| {
        let cand = &candidates[idx];
        RecommendedCandidate {
            index: idx,
            chain_id: cand.chain_id,
            chain: cand.chain.clone(),
            auth_start: cand.auth_start.clone(),
            auth_end: cand.auth_end.clone(),
            start_res: cand.start_res,
            end_res: cand.end_res,
            length: cand.kept_residues,
        }
    })
}

fn build_candidate_recommendation(
    mode: Option<String>,
    cand: &SalvageCandidate,
) -> Stage4RecommendationStats {
    let mode_name = match mode.as_deref() {
        Some("binder") => "binder",
        Some("enzyme") => "enzyme",
        _ => "scaffold",
    };
    let verdict = cand
        .stage4_0
        .as_ref()
        .and_then(|v| v.per_mode_verdicts.get(mode_name))
        .copied();
    let action = match verdict {
        Some(crate::core::ModeVerdict::Ready) => {
            format!("Candidate segment ready for {}", mode_name)
        }
        Some(crate::core::ModeVerdict::Fixable) => {
            format!("Candidate segment fixable for {}", mode_name)
        }
        _ => format!("Candidate segment not recommended for {}", mode_name),
    };
    Stage4RecommendationStats {
        recommended_action: action,
        recommended_candidate: None,
    }
}
