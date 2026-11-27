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

        if (self.confidence_json.is_some() || self.pae_json.is_some()) && batch.proteins.len() > 1 {
            return Err(anyhow!(
                "explicit confidence files require a single input structure"
            ));
        }

        for idx in 0..batch.proteins.len() {
            let protein = &mut batch.proteins[idx];
            if let Some(path) = &self.confidence_json {
                protein.plddt = Some(
                    read_plddt(
                        path,
                        protein,
                        Path::new(&report.entries[idx].input),
                        report.entries[idx].parse.model.unwrap_or(1),
                    )
                    .with_context(|| format!("read pLDDT {}", path.display()))?,
                );
            }
            let mask = &batch.bad_masks[idx];
            let geom = report.entries[idx]
                .stage1_geom
                .as_ref()
                .map(|g| &g.geometry);
            let pae = match &self.pae_json {
                Some(path) => Some(
                    read_pae(path, protein)
                        .with_context(|| format!("read PAE {}", path.display()))?,
                ),
                None => batch.pae.get_mut(idx).and_then(Option::take),
            };
            let inputs = StructureConfidenceInputs { plddt: None, pae };

            let confidence =
                run_structure_confidence_stage(protein, mask, geom, None, &inputs, &self.config);

            let entry = &mut report.entries[idx];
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
