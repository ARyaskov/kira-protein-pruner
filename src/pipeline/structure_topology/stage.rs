use anyhow::{Result, anyhow};
use serde::Serialize;
use std::path::PathBuf;

use crate::core::{Batch, RunReport, Stage};
use crate::pipeline::structure_topology::{
    StructureTopologyConfig, StructureTopologyReport, run_structure_topology_stage,
};

#[derive(Debug, Serialize, Clone)]
pub struct Stage2StructureTopologyStats {
    pub topology: StructureTopologyReport,
}

pub struct Stage2StructureTopology {
    config: StructureTopologyConfig,
}

impl Stage2StructureTopology {
    pub fn new(config: StructureTopologyConfig) -> Self {
        Self { config }
    }
}

impl Stage for Stage2StructureTopology {
    fn name(&self) -> &'static str {
        "stage2_structure_topology"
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
            let protein = &batch.proteins[idx];
            let mask = &batch.bad_masks[idx];
            let topo = run_structure_topology_stage(protein, mask, &self.config);
            let entry = &mut report.entries[idx];
            entry.stage2_topology_sanity = Some(Stage2StructureTopologyStats {
                topology: topo.clone(),
            });
            if !topo.passes_thresholds {
                entry.reject = true;
                if entry.reject_reason.is_none() && !topo.reject_reasons.is_empty() {
                    entry.reject_reason = Some(topo.reject_reasons[0].clone());
                }
            }
        }

        Ok(())
    }
}
