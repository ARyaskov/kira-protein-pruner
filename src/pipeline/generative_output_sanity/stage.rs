use anyhow::{Context, Result};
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
        batch.check_entries(report)?;
        batch.require_masks()?;

        let constraints = match &self.constraints_path {
            Some(path) => Some(
                load_constraints(path)
                    .with_context(|| format!("read design constraints {}", path.display()))?,
            ),
            None => None,
        };

        if constraints.is_some() {
            batch.prepare_secondary();
        }
        for (item, entry) in batch.items.iter().zip(&mut report.entries) {
            let labels = item
                .secondary()
                .map(|assignment| assignment.labels.as_slice());
            let geom = entry.stage1_geom.as_ref().map(|g| &g.geometry);
            let sanity = run_with_secondary_labels(
                item.protein(),
                item.mask(),
                constraints.as_ref(),
                geom,
                &self.config,
                labels,
            );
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
