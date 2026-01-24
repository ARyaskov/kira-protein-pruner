use anyhow::Result;
use std::path::PathBuf;

use crate::core::{Batch, RunEntry, RunReport, Stage, load_structure};

pub struct Stage0Parse;

impl Stage0Parse {
    pub fn new() -> Self {
        Self
    }
}

impl Stage for Stage0Parse {
    fn name(&self) -> &'static str {
        "stage0_parse"
    }

    fn run(&self, inputs: &[PathBuf], batch: &mut Batch, report: &mut RunReport) -> Result<()> {
        for path in inputs {
            let (protein, stats) = load_structure(path)?;
            batch.proteins.push(protein);
            report.entries.push(RunEntry {
                input: path.to_string_lossy().to_string(),
                parse: stats,
                stage1: None,
                bad_regions: None,
                stage2: None,
                stage2_1: None,
                stage2_5: None,
                stage2_2: None,
                stage2_3: None,
                stage2_4: None,
                stage2_confidence: None,
                stage2_generative: None,
                stage1_geom: None,
                stage2_topology_sanity: None,
                stage3_0: None,
                stage3_1: None,
                stage3_2: None,
                stage3_3: None,
                stage4_0: None,
                stage4_1: None,
                salvage_candidates: None,
                input_verdict: None,
                salvage_verdict: None,
                salvage_ready_count: None,
                salvage_best_ready: None,
                recommended_action: None,
                recommended_candidate: None,
                reject: false,
                reject_reason: None,
            });
        }
        if batch.contact_graph_chain.len() != batch.proteins.len() {
            batch.contact_graph_chain = vec![None; batch.proteins.len()];
        }
        if batch.secondary_labels.len() != batch.proteins.len() {
            batch.secondary_labels = vec![None; batch.proteins.len()];
        }
        Ok(())
    }
}
