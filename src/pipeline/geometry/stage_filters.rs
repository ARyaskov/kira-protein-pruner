use anyhow::{Result, anyhow};
use rayon::prelude::*;
use serde::Serialize;
use std::path::PathBuf;

use crate::core::{Batch, RunReport, Stage};
use crate::pipeline::geometry::{GeometryConfig, GeometryReport, run_geometry_stage_timed};

#[derive(Debug, Serialize, Clone)]
pub struct Stage1GeometryFiltersStats {
    pub geometry: GeometryReport,
}

pub struct Stage1GeometryFilters {
    config: GeometryConfig,
}

impl Stage1GeometryFilters {
    pub fn new(config: GeometryConfig) -> Self {
        Self { config }
    }
}

impl Stage for Stage1GeometryFilters {
    fn name(&self) -> &'static str {
        "stage1_geometry_filters"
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

        let cfg = &self.config;
        let reports: Vec<GeometryReport> = batch
            .proteins
            .par_iter()
            .zip(batch.bad_masks.par_iter())
            .map(|(protein, mask)| run_geometry_stage_timed(protein, mask, cfg))
            .collect();

        for (idx, geom) in reports.into_iter().enumerate() {
            let entry = &mut report.entries[idx];
            let passes = geom.passes_thresholds;
            let first_reason = if !geom.reject_reasons.is_empty() {
                Some(geom.reject_reasons[0].clone())
            } else {
                None
            };
            entry.stage1_geom = Some(Stage1GeometryFiltersStats { geometry: geom });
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
