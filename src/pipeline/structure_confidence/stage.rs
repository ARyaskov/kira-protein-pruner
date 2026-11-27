use anyhow::{Context, Result, anyhow};
use serde::Serialize;
use std::path::{Path, PathBuf};

use crate::core::{Batch, RunReport, Stage};
use crate::pipeline::structure_confidence::{
    StructureConfidenceConfig, StructureConfidenceInputs, StructureConfidenceReport,
    import::{read_pae, read_plddt},
    run_structure_confidence_stage,
};

#[derive(Debug, Serialize, Clone)]
pub struct Stage2StructureConfidenceStats {
    pub confidence: StructureConfidenceReport,
}

pub struct Stage2StructureConfidence {
    config: StructureConfidenceConfig,
    confidence_json: Option<PathBuf>,
    pae_json: Option<PathBuf>,
}

impl Stage2StructureConfidence {
    pub fn new(
        config: StructureConfidenceConfig,
        confidence_json: Option<PathBuf>,
        pae_json: Option<PathBuf>,
    ) -> Self {
        Self {
            config,
            confidence_json,
            pae_json,
        }
    }
}

impl Stage for Stage2StructureConfidence {
    fn name(&self) -> &'static str {
        "stage2_structure_confidence"
    }

    fn run(&self, _inputs: &[PathBuf], batch: &mut Batch, report: &mut RunReport) -> Result<()> {
        batch.check_entries(report)?;
        batch.require_masks()?;

        if (self.confidence_json.is_some() || self.pae_json.is_some()) && batch.len() > 1 {
            return Err(anyhow!(
                "explicit confidence files require a single input structure"
            ));
        }

        for (item, entry) in batch.items.iter_mut().zip(&mut report.entries) {
            if let Some(path) = &self.confidence_json {
                item.protein.plddt = Some(
                    read_plddt(
                        path,
                        item.protein(),
                        Path::new(&entry.input),
                        entry.parse.model.unwrap_or(1),
                    )
                    .with_context(|| format!("read pLDDT {}", path.display()))?,
                );
            }
            let geom = entry.stage1_geom.as_ref().map(|g| &g.geometry);
            let pae = match &self.pae_json {
                Some(path) => Some(
                    read_pae(path, item.protein())
                        .with_context(|| format!("read PAE {}", path.display()))?,
                ),
                None => item.pae.take(),
            };
            let inputs = StructureConfidenceInputs { plddt: None, pae };

            let confidence = run_structure_confidence_stage(
                item.protein(),
                item.mask(),
                geom,
                None,
                &inputs,
                &self.config,
            );

            entry.stage2_confidence = Some(Stage2StructureConfidenceStats {
                confidence: confidence.clone(),
            });
            if !confidence.passes_thresholds {
                entry.reject = true;
                if entry.reject_reason.is_none() && !confidence.reject_reasons.is_empty() {
                    entry.reject_reason = Some(confidence.reject_reasons[0].clone());
                }
            }
        }

        Ok(())
    }
}
