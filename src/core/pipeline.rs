use anyhow::Result;
use serde::Serialize;
use std::path::PathBuf;
use std::time::Instant;

use crate::core::Protein;

#[derive(Debug, Default)]
pub struct Batch {
    pub proteins: Vec<Protein>,
    pub stage1_cache: Vec<crate::core::Stage1Cache>,
    pub bad_masks: Vec<Vec<u8>>,
    pub contact_graph_chain: Vec<Option<Vec<Vec<usize>>>>,
    pub secondary_labels: Vec<Option<Vec<u8>>>,
}

impl Batch {
    pub fn new() -> Self {
        Self::default()
    }
}

#[derive(Debug, Serialize, Default)]
pub struct RunReport {
    pub entries: Vec<RunEntry>,
}

#[derive(Debug, Serialize)]
pub struct RunEntry {
    pub input: String,
    pub parse: crate::core::ParseStats,
    pub stage1: Option<crate::core::Stage1Stats>,
    pub bad_regions: Option<crate::core::BadRegionStats>,
    pub stage2: Option<crate::core::Stage2Stats>,
    pub stage2_1: Option<crate::core::Stage2DomainStats>,
    pub stage2_5: Option<crate::core::Stage2SecondaryStats>,
    pub stage2_2: Option<crate::core::Stage2FlexibleStats>,
    pub stage2_3: Option<crate::core::Stage2StabilityStats>,
    pub stage2_4: Option<crate::core::Stage2DesignabilityStats>,
    pub stage2_confidence: Option<crate::core::Stage2StructureConfidenceStats>,
    pub stage2_generative: Option<crate::core::Stage2GenerativeSanityStats>,
    pub stage2_topology_sanity: Option<crate::core::Stage2StructureTopologyStats>,
    pub stage1_geom: Option<crate::core::Stage1GeometryFiltersStats>,
    pub stage3_0: Option<crate::core::Stage3InterfaceStats>,
    pub stage3_1: Option<crate::core::Stage3PackingStats>,
    pub stage3_2: Option<crate::core::Stage3SymmetryStats>,
    pub stage3_3: Option<crate::core::Stage3MotifStats>,
    pub stage4_0: Option<crate::core::Stage4ModeVerdicts>,
    pub stage4_1: Option<crate::core::Stage4RecommendationStats>,
    pub salvage_candidates: Option<Vec<crate::core::SalvageCandidate>>,
    pub input_verdict: Option<String>,
    pub salvage_verdict: Option<String>,
    pub salvage_ready_count: Option<usize>,
    pub salvage_best_ready: Option<bool>,
    pub recommended_action: Option<String>,
    pub recommended_candidate: Option<crate::core::RecommendedCandidate>,
    pub reject: bool,
    pub reject_reason: Option<String>,
}

pub trait Stage {
    fn name(&self) -> &'static str;
    fn run(&self, inputs: &[PathBuf], batch: &mut Batch, report: &mut RunReport) -> Result<()>;
}

pub struct Pipeline {
    stages: Vec<Box<dyn Stage>>,
}

impl Pipeline {
    pub fn new(stages: Vec<Box<dyn Stage>>) -> Self {
        Self { stages }
    }

    pub fn run(&self, inputs: &[PathBuf]) -> Result<(Batch, RunReport)> {
        let mut batch = Batch::new();
        let mut report = RunReport::default();
        let emit_stats = std::env::var("KIRA_PROTEIN_PRUNER_STATS").is_ok();
        for stage in &self.stages {
            if emit_stats {
                let start = Instant::now();
                stage.run(inputs, &mut batch, &mut report)?;
                let elapsed = start.elapsed();
                eprintln!("{}: {:.3} ms", stage.name(), elapsed.as_secs_f64() * 1000.0);
            } else {
                stage.run(inputs, &mut batch, &mut report)?;
            }
        }
        Ok((batch, report))
    }
}
