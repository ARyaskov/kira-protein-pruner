use anyhow::Result;
use rayon::prelude::*;
use serde::Serialize;
use std::path::PathBuf;
use std::time::Instant;

use crate::core::Protein;
use crate::pipeline::secondary::{self, SsMethod};

/// Runtime state and derived data belonging to one input structure.
#[derive(Debug)]
pub struct StructureAnalysis {
    pub(crate) protein: Protein,
    pub(crate) geometry: Option<crate::core::Stage1Cache>,
    pub(crate) pae: Option<crate::pipeline::structure_confidence::PAE>,
    bad_mask: Option<Vec<u8>>,
    secondary: Option<(SsMethod, secondary::SecondaryAssignment)>,
    chain_graph: Option<(f32, crate::core::contact_graph::ContactGraph)>,
}

impl StructureAnalysis {
    pub fn new(protein: Protein) -> Self {
        Self {
            protein,
            geometry: None,
            pae: None,
            bad_mask: None,
            secondary: None,
            chain_graph: None,
        }
    }

    pub fn protein(&self) -> &Protein {
        &self.protein
    }

    pub fn bad_mask(&self) -> Option<&[u8]> {
        self.bad_mask.as_deref()
    }

    pub fn set_bad_mask(&mut self, mask: Vec<u8>) -> Result<()> {
        anyhow::ensure!(
            mask.len() == self.protein.n_res,
            "bad-region mask has {} entries for {} residues",
            mask.len(),
            self.protein.n_res
        );
        self.bad_mask = Some(mask);
        self.secondary = None;
        self.chain_graph = None;
        Ok(())
    }

    pub(crate) fn mask(&self) -> &[u8] {
        self.bad_mask().expect("stage requires a bad-region mask")
    }

    pub fn secondary(&self) -> Option<&secondary::SecondaryAssignment> {
        self.secondary.as_ref().map(|(_, assignment)| assignment)
    }

    fn prepare_secondary(&mut self, method: SsMethod) {
        if self
            .secondary
            .as_ref()
            .is_none_or(|(cached, _)| *cached != method)
        {
            let assignment = secondary::assign_secondary_with(&self.protein, self.mask(), method);
            self.secondary = Some((method, assignment));
        }
    }

    pub(crate) fn contact_graph(&self) -> &crate::core::contact_graph::ContactGraph {
        &self
            .chain_graph
            .as_ref()
            .expect("stage prepared the contact graph")
            .1
    }

    fn prepare_contact_graph(&mut self, cutoff: f32) {
        if self
            .chain_graph
            .as_ref()
            .is_none_or(|(cached, _)| cached.to_bits() != cutoff.to_bits())
        {
            let graph =
                crate::core::contact_graph::build_contact_graph(&self.protein, self.mask(), cutoff);
            self.chain_graph = Some((cutoff, graph));
        }
    }
}

#[derive(Debug, Default)]
pub struct Batch {
    pub items: Vec<StructureAnalysis>,
    pub ss_method: SsMethod,
}

impl Batch {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn push(&mut self, protein: Protein) -> &mut StructureAnalysis {
        self.items.push_mut(StructureAnalysis::new(protein))
    }

    pub fn len(&self) -> usize {
        self.items.len()
    }

    pub fn is_empty(&self) -> bool {
        self.items.is_empty()
    }

    pub(crate) fn check_entries(&self, report: &RunReport) -> Result<()> {
        anyhow::ensure!(
            report.entries.len() == self.len(),
            "report entries ({}) do not match proteins ({})",
            report.entries.len(),
            self.len()
        );
        Ok(())
    }

    pub(crate) fn require_masks(&self) -> Result<()> {
        anyhow::ensure!(
            self.items.iter().all(|item| item.bad_mask.is_some()),
            "missing bad-region masks"
        );
        Ok(())
    }

    pub(crate) fn prepare_secondary(&mut self) {
        let method = self.ss_method;
        self.items
            .par_iter_mut()
            .for_each(|item| item.prepare_secondary(method));
    }

    pub(crate) fn prepare_contact_graphs(&mut self, cutoff: f32) {
        self.items
            .par_iter_mut()
            .for_each(|item| item.prepare_contact_graph(cutoff));
    }
}

#[derive(Debug, Serialize, Default)]
pub struct RunReport {
    pub entries: Vec<RunEntry>,
    #[cfg(feature = "cli")]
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

#[cfg(feature = "cli")]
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
            if batch.is_empty() && !report.failed.is_empty() {
                break;
            }
        }
        Ok((batch, report))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn contact_graph_cache_tracks_cutoff_and_residue_mask() {
        let protein = Protein {
            n_res: 2,
            ca_x: vec![0.0, 5.0],
            ca_y: vec![0.0; 2],
            ca_z: vec![0.0; 2],
            chain_id: vec![0; 2],
            ..Default::default()
        };
        let mut item = StructureAnalysis::new(protein);
        item.set_bad_mask(vec![0; 2]).unwrap();
        item.prepare_contact_graph(5.0001);
        assert_eq!(item.contact_graph().edge_count(), 2);
        item.prepare_contact_graph(4.9999);
        assert_eq!(item.contact_graph().edge_count(), 0);
        item.prepare_contact_graph(5.0001);
        assert_eq!(item.contact_graph().edge_count(), 2);
        item.prepare_secondary(SsMethod::CaHeuristic);
        assert!(item.secondary().is_some());

        item.set_bad_mask(vec![0, 1]).unwrap();
        assert!(item.secondary().is_none());
        item.prepare_contact_graph(5.0001);
        assert_eq!(item.contact_graph().edge_count(), 0);
    }
}
