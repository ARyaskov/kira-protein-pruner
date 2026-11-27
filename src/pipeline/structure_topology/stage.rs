use anyhow::Result;
use rayon::prelude::*;
use serde::Serialize;
use std::path::PathBuf;

use crate::core::{Batch, RunReport, Stage};
use crate::pipeline::structure_topology::{
    StructureTopologyConfig, StructureTopologyReport, run_structure_topology_stage_with,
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
        batch.check_entries(report)?;
        batch.require_masks()?;

        let cfg = &self.config;
        batch.prepare_secondary();
        batch.prepare_contact_graphs(cfg.contact_cutoff);
        let reports: Vec<StructureTopologyReport> = batch
            .items
            .par_iter()
            .map(|item| {
                run_structure_topology_stage_with(
                    item.protein(),
                    item.mask(),
                    item.contact_graph(),
                    item.secondary(),
                    cfg,
                )
            })
            .collect();

        for (idx, topo) in reports.into_iter().enumerate() {
            let entry = &mut report.entries[idx];
            let passes = topo.passes_thresholds;
            let first_reason = topo.reject_reasons.first().cloned();
            entry.stage2_topology_sanity = Some(Stage2StructureTopologyStats { topology: topo });
            if !passes {
                entry.reject = true;
                if entry.reject_reason.is_none() {
                    if let Some(r) = first_reason {
                        entry.reject_reason = Some(r);
                    }
                }
            }
        }

        Ok(())
    }
}
