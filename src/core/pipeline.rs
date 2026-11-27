use anyhow::Result;
use rayon::prelude::*;
use serde::Serialize;
use std::path::PathBuf;
use std::time::Instant;

use crate::core::Protein;
use crate::pipeline::secondary::{self, SsMethod};

#[derive(Debug, Default)]
pub struct Batch {
    pub proteins: Vec<Protein>,
    pub ss_method: SsMethod,
    pub(crate) pae: Vec<Option<crate::pipeline::structure_confidence::PAE>>,
    pub stage1_cache: Vec<crate::core::Stage1Cache>,
    pub bad_masks: Vec<Vec<u8>>,
    /// Per-protein cached CA-CA contact graph (intra-chain only).
    /// Populated lazily via `Batch::ensure_contact_graph_chain`.
    /// `contact_graph_chain_cutoff[i]` stores the cutoff used to build
    /// `contact_graph_chain[i]`; if a consumer requests a different cutoff
    /// we rebuild rather than returning a stale graph.
    pub contact_graph_chain: Vec<Option<crate::core::contact_graph::ContactGraph>>,
    pub contact_graph_chain_cutoff: Vec<f32>,
    pub secondary_labels: Vec<Option<Vec<u8>>>,
    /// Per-protein cached secondary-structure assignment. Four stages need
    /// the same answer and used to each compute their own. Populated on
    /// first use via [`Batch::ensure_secondary`].
    pub secondary_assignment: Vec<Option<crate::pipeline::secondary::SecondaryAssignment>>,
}

impl Batch {
    pub fn new() -> Self {
        Self::default()
    }

    /// The secondary-structure assignment for protein `idx`, computed once
    /// and shared by every stage that needs it.
    ///
    /// The first request of a batch fills the cache for every protein in
    /// parallel, so the stages that walk the batch one protein at a time
    /// find their answers ready.
    pub fn ensure_secondary(
        &mut self,
        idx: usize,
    ) -> &crate::pipeline::secondary::SecondaryAssignment {
        let n = self.proteins.len();
        let method = self.ss_method;
        if self.secondary_assignment.len() != n {
            self.secondary_assignment.resize_with(n, || None);
        }
        if n > 1 && self.secondary_assignment.iter().all(|a| a.is_none()) {
            let proteins = &self.proteins;
            let masks = &self.bad_masks;
            let all: Vec<_> = (0..n)
                .into_par_iter()
                .map(|i| {
                    Some(secondary::assign_secondary_with(
                        &proteins[i],
                        &masks[i],
                        method,
                    ))
                })
                .collect();
            self.secondary_assignment = all;
        }
        if self.secondary_assignment[idx].is_none() {
            let assignment =
                secondary::assign_secondary_with(&self.proteins[idx], &self.bad_masks[idx], method);
            self.secondary_assignment[idx] = Some(assignment);
        }
        self.secondary_assignment[idx]
            .as_ref()
            .expect("just populated")
    }

    /// The intra-chain CA-CA contact graph for protein `idx`, built on
    /// demand and rebuilt when a caller asks for a different cutoff. As with
    /// [`Batch::ensure_secondary`], the first request of a batch builds the
    /// graphs of every protein in parallel.
    pub fn ensure_contact_graph_chain(
        &mut self,
        idx: usize,
        protein: &Protein,
        mask: &[u8],
        cutoff: f32,
    ) -> &crate::core::contact_graph::ContactGraph {
        let n = self.proteins.len();
        if self.contact_graph_chain.len() != n {
            self.contact_graph_chain = vec![None; n];
        }
        if self.contact_graph_chain_cutoff.len() != n {
            self.contact_graph_chain_cutoff = vec![0.0; n];
        }
        if n > 1
            && self.bad_masks.len() == n
            && self.contact_graph_chain.iter().all(|g| g.is_none())
        {
            let proteins = &self.proteins;
            let masks = &self.bad_masks;
            let all: Vec<_> = (0..n)
                .into_par_iter()
                .map(|i| {
                    Some(crate::core::contact_graph::build_contact_graph(
                        &proteins[i],
                        &masks[i],
                        cutoff,
                    ))
                })
                .collect();
            self.contact_graph_chain = all;
            self.contact_graph_chain_cutoff = vec![cutoff; n];
        }
        let needs_rebuild = match &self.contact_graph_chain[idx] {
            None => true,
            Some(_) => (self.contact_graph_chain_cutoff[idx] - cutoff).abs() > 1e-3,
        };
        if needs_rebuild {
            self.contact_graph_chain[idx] = Some(crate::core::contact_graph::build_contact_graph(
                protein, mask, cutoff,
            ));
            self.contact_graph_chain_cutoff[idx] = cutoff;
        }
        self.contact_graph_chain[idx]
            .as_ref()
            .expect("just populated")
    }
}

#[derive(Debug, Serialize, Default)]
pub struct RunReport {
    pub entries: Vec<RunEntry>,
    #[serde(skip)]
    pub(crate) input_order: Vec<InputOutcome>,
    /// Inputs that could not be parsed. They have no entry and do not stop
    /// the rest of the batch.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub failed: Vec<FailedInput>,
    /// Version, command line, input hashes and effective settings.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub provenance: Option<crate::core::provenance::Provenance>,
}

#[derive(Debug, Clone, Copy)]
pub(crate) enum InputOutcome {
    Entry(usize),
    Failure(usize),
}

#[derive(Debug, Serialize, Clone)]
pub struct FailedInput {
    pub input: String,
    pub error: String,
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
    ss_method: Option<SsMethod>,
}

impl Pipeline {
    pub fn new(stages: Vec<Box<dyn Stage>>) -> Self {
        Self {
            stages,
            ss_method: None,
        }
    }

    pub fn with_ss_method(mut self, method: SsMethod) -> Self {
        self.ss_method = Some(method);
        self
    }

    pub fn run(&self, inputs: &[PathBuf]) -> Result<(Batch, RunReport)> {
        let mut batch = Batch {
            ss_method: self.ss_method.unwrap_or_else(secondary::ss_method),
            ..Batch::default()
        };
        let mut report = RunReport::default();
        let emit_stats = crate::core::stats::enabled();
        for stage in &self.stages {
            if emit_stats {
                let start = Instant::now();
                stage.run(inputs, &mut batch, &mut report)?;
                let elapsed = start.elapsed();
                eprintln!("{}: {:.3} ms", stage.name(), elapsed.as_secs_f64() * 1000.0);
            } else {
                stage.run(inputs, &mut batch, &mut report)?;
            }
            if batch.proteins.is_empty() && !report.failed.is_empty() {
                break;
            }
        }
        Ok((batch, report))
    }
}
