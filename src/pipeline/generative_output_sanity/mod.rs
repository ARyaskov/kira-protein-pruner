pub mod clash_count_after_generation;
pub mod motif_preservation;
pub mod secondary_structure_consistency;
pub mod stage;
pub mod surface_hydrophobicity_patches;
pub mod topology_length_constraints;

#[cfg(test)]
mod tests;

use serde::{Deserialize, Serialize};

use crate::core::Protein;
use crate::pipeline::geometry::GeometryReport;

#[derive(Debug, Clone)]
pub struct GenerativeSanityConfig {
    pub enable_stage: bool,
    pub max_clashes: usize,
    pub max_severe_clashes: usize,
    pub surface_neighbor_max: usize,
    pub max_hydrophobic_patch: usize,
    pub max_hydrophobic_fraction: f32,
    pub ss_fraction_tolerance: f32,
    pub min_len: Option<usize>,
    pub max_len: Option<usize>,
}

impl Default for GenerativeSanityConfig {
    fn default() -> Self {
        Self {
            enable_stage: false,
            max_clashes: 5,
            max_severe_clashes: 1,
            surface_neighbor_max: 8,
            max_hydrophobic_patch: 20,
            max_hydrophobic_fraction: 0.45,
            ss_fraction_tolerance: 0.15,
            min_len: None,
            max_len: None,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct DesignConstraints {
    pub expected_min_len: Option<usize>,
    pub expected_max_len: Option<usize>,
    pub expected_domain_count: Option<usize>,
    pub expected_alpha_fraction: Option<f32>,
    pub expected_beta_fraction: Option<f32>,
    pub ss_tolerance: Option<f32>,
    pub expected_pattern: Option<String>,
    pub motifs: Option<Vec<MotifConstraint>>,
    pub distance_constraints: Option<Vec<MotifDistance>>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MotifConstraint {
    pub index: usize,
    pub aa: Option<String>,
    pub chain: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MotifDistance {
    pub i: usize,
    pub j: usize,
    pub min_dist: Option<f32>,
    pub max_dist: Option<f32>,
}

#[derive(Debug, Serialize, Clone, Default)]
pub struct GenerativeSanityReport {
    pub clashes: Option<clash_count_after_generation::ClashCountReport>,
    pub hydrophobic_patches: Option<surface_hydrophobicity_patches::HydrophobicPatchReport>,
    pub secondary_structure: Option<secondary_structure_consistency::SecondaryConsistencyReport>,
    pub topology_length: Option<topology_length_constraints::TopologyLengthReport>,
    pub motif: Option<motif_preservation::MotifPreservationReport>,
    pub passes_thresholds: bool,
    pub reject_reasons: Vec<String>,
}

pub fn run_generative_output_sanity(
    protein: &Protein,
    mask: &[u8],
    constraints: Option<&DesignConstraints>,
    geometry_report: Option<&GeometryReport>,
    cfg: &GenerativeSanityConfig,
) -> GenerativeSanityReport {
    run_with_secondary_labels(protein, mask, constraints, geometry_report, cfg, None)
}

pub(crate) fn run_with_secondary_labels(
    protein: &Protein,
    mask: &[u8],
    constraints: Option<&DesignConstraints>,
    geometry_report: Option<&GeometryReport>,
    cfg: &GenerativeSanityConfig,
    secondary_labels: Option<&[u8]>,
) -> GenerativeSanityReport {
    let mut report = GenerativeSanityReport::default();
    let mut passes = true;
    let mut reject_reasons = Vec::new();

    let clashes = clash_count_after_generation::compute_clash_count_after_generation(
        protein,
        mask,
        geometry_report,
        cfg,
    );
    if let Some(reason) = &clashes.reject_code {
        passes = false;
        reject_reasons.push(reason.clone());
    }
    report.clashes = Some(clashes);

    let patches =
        surface_hydrophobicity_patches::compute_surface_hydrophobicity_patches(protein, mask, cfg);
    if let Some(reason) = &patches.reject_code {
        passes = false;
        reject_reasons.push(reason.clone());
    }
    report.hydrophobic_patches = Some(patches);

    if let Some(constraints) = constraints {
        let secondary = secondary_structure_consistency::compute_secondary_structure_consistency(
            protein,
            mask,
            secondary_labels,
            constraints,
            cfg,
        );
        if let Some(reason) = &secondary.reject_code {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.secondary_structure = Some(secondary);

        let topology = topology_length_constraints::compute_topology_length_constraints(
            protein,
            mask,
            constraints,
            cfg,
        );
        if let Some(reason) = &topology.reject_code {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.topology_length = Some(topology);

        let motif = motif_preservation::compute_motif_preservation(protein, mask, constraints);
        if let Some(reason) = &motif.reject_code {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.motif = Some(motif);
    }

    report.passes_thresholds = passes;
    report.reject_reasons = reject_reasons;
    report
}
