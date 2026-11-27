use anyhow::{Context, Result, anyhow};
use serde::Serialize;
use std::fs::File;
use std::io::Read;
use std::path::{Path, PathBuf};

use crate::core::{Batch, RunReport, Stage};
use crate::pipeline::generative_output_sanity::{
    DesignConstraints, GenerativeSanityConfig, GenerativeSanityReport, run_with_secondary_labels,
};

#[derive(Debug, Serialize, Clone)]
pub struct Stage2GenerativeSanityStats {
    pub sanity: GenerativeSanityReport,
}

pub struct Stage2GenerativeSanity {
    config: GenerativeSanityConfig,
    constraints_path: Option<PathBuf>,
}

impl Stage2GenerativeSanity {
    pub fn new(config: GenerativeSanityConfig, constraints_path: Option<PathBuf>) -> Self {
        Self {
            config,
            constraints_path,
        }
    }
}

impl Stage for Stage2GenerativeSanity {
    fn name(&self) -> &'static str {
        "stage2_generative_sanity"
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

        let constraints = match &self.constraints_path {
            Some(path) => Some(
                load_constraints(path)
                    .with_context(|| format!("read design constraints {}", path.display()))?,
            ),
            None => None,
        };

        for idx in 0..batch.proteins.len() {
            if constraints.is_some() {
                batch.ensure_secondary(idx);
            }
            let labels = batch
                .secondary_assignment
                .get(idx)
                .and_then(Option::as_ref)
                .map(|assignment| assignment.labels.as_slice());
            let protein = &batch.proteins[idx];
            let mask = &batch.bad_masks[idx];
            let geom = report.entries[idx]
                .stage1_geom
                .as_ref()
                .map(|g| &g.geometry);
            let sanity = run_with_secondary_labels(
                protein,
                mask,
                constraints.as_ref(),
                geom,
                &self.config,
                labels,
            );
            let entry = &mut report.entries[idx];
            entry.stage2_generative = Some(Stage2GenerativeSanityStats {
                sanity: sanity.clone(),
            });
            if !sanity.passes_thresholds {
                entry.reject = true;
                if entry.reject_reason.is_none() && !sanity.reject_reasons.is_empty() {
                    entry.reject_reason = Some(sanity.reject_reasons[0].clone());
                }
            }
        }

        Ok(())
    }
}

fn load_constraints(path: &Path) -> Result<DesignConstraints> {
    let mut file = File::open(path)?;
    let mut buf = String::new();
    file.read_to_string(&mut buf)?;
    let constraints: DesignConstraints = serde_json::from_str(&buf)?;
    Ok(constraints)
}
