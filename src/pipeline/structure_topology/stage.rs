use anyhow::{Result, anyhow};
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

        let cutoff = self.config.contact_cutoff;
        for idx in 0..batch.proteins.len() {
            // Populate both caches up front; the parallel pass below only
            // reads.
            batch.ensure_secondary(idx);
            let protein = batch.proteins[idx].clone();
            let mask = batch.bad_masks[idx].clone();
            let _ = batch.ensure_contact_graph_chain(idx, &protein, &mask, cutoff);
        }

        let cfg = &self.config;
        let graphs: Vec<&crate::core::contact_graph::ContactGraph> = batch
            .contact_graph_chain
            .iter()
            .map(|g| g.as_ref().expect("populated above"))
            .collect();
        let assignments: Vec<&crate::pipeline::secondary::SecondaryAssignment> = batch
            .secondary_assignment
            .iter()
            .map(|a| a.as_ref().expect("populated above"))
            .collect();
        let reports: Vec<StructureTopologyReport> = batch
            .proteins
            .par_iter()
            .zip(batch.bad_masks.par_iter())
            .zip(graphs.par_iter())
            .zip(assignments.par_iter())
            .map(|(((protein, mask), graph), assignment)| {
                run_structure_topology_stage_with(
                    protein,
                    mask,
                    graph,
                    Some(assignment),
                    cfg,
                )
            })
            .collect();

        for (idx, topo) in reports.into_iter().enumerate() {
            let entry = &mut report.entries[idx];
            let passes = topo.passes_thresholds;
            let first_reason = topo.reject_reasons.first().cloned();
            entry.stage2_topology_sanity = Some(Stage2StructureTopologyStats {
                topology: topo,
            });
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
