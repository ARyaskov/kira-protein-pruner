pub mod contact_map_sanity;
pub mod fold_integrity_graph;
pub mod radius_of_gyration;
pub mod secondary_structure_composition;
pub mod secondary_structure_continuity;
pub mod stage;

use serde::Serialize;

use crate::core::Protein;

#[derive(Debug, Clone)]
pub struct StructureTopologyConfig {
    pub enable_secondary_composition: bool,
    pub enable_secondary_continuity: bool,
    pub enable_rg: bool,
    pub enable_contact_map: bool,
    pub enable_fold_integrity: bool,
    pub alpha_min: f32,
    pub alpha_max: f32,
    pub beta_min: f32,
    pub beta_max: f32,
    pub coil_min: f32,
    pub coil_max: f32,
    pub helix_min_len: usize,
    pub sheet_min_len: usize,
    pub rg_a: f32,
    pub rg_b: f32,
    pub rg_min_ratio: f32,
    pub rg_max_ratio: f32,
    pub contact_cutoff: f32,
    pub long_range_sep: usize,
    pub min_long_range_per_residue: f32,
    pub fold_largest_component_min: f32,
    pub fold_ignore_sequential: bool,
}

impl Default for StructureTopologyConfig {
    fn default() -> Self {
        Self {
            enable_secondary_composition: true,
            enable_secondary_continuity: true,
            enable_rg: true,
            enable_contact_map: true,
            enable_fold_integrity: true,
            alpha_min: 0.15,
            alpha_max: 0.80,
            beta_min: 0.05,
            beta_max: 0.60,
            coil_min: 0.05,
            coil_max: 0.70,
            helix_min_len: 4,
            sheet_min_len: 3,
            rg_a: 2.0,
            rg_b: 0.333,
            rg_min_ratio: 0.7,
            rg_max_ratio: 1.4,
            contact_cutoff: 8.0,
            long_range_sep: 12,
            min_long_range_per_residue: 0.5,
            fold_largest_component_min: 0.9,
            fold_ignore_sequential: true,
        }
    }
}

#[derive(Debug, Serialize, Clone, Default)]
pub struct StructureTopologyReport {
    pub secondary_composition: Option<secondary_structure_composition::SecondaryCompositionReport>,
    pub secondary_continuity: Option<secondary_structure_continuity::SecondaryContinuityReport>,
    pub radius_of_gyration: Option<radius_of_gyration::RadiusOfGyrationReport>,
    pub contact_map: Option<contact_map_sanity::ContactMapReport>,
    pub fold_integrity: Option<fold_integrity_graph::FoldIntegrityReport>,
    pub passes_thresholds: bool,
    pub reject_reasons: Vec<String>,
}

/// Preferred entry point: takes a pre-built CA-CA contact graph so the
/// contact_map and fold_integrity sub-filters do not each rebuild it.
pub fn run_structure_topology_stage_with_graph(
    protein: &Protein,
    mask: &[u8],
    graph: &[Vec<usize>],
    cfg: &StructureTopologyConfig,
) -> StructureTopologyReport {
    let mut report = StructureTopologyReport::default();
    let mut passes = true;
    let mut reject_reasons = Vec::new();

    if cfg.enable_secondary_composition {
        let comp =
            secondary_structure_composition::compute_secondary_composition(protein, mask, cfg);
        if let Some(reason) = &comp.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.secondary_composition = Some(comp);
    }
    if cfg.enable_secondary_continuity {
        let cont = secondary_structure_continuity::compute_secondary_continuity(protein, mask, cfg);
        if let Some(reason) = &cont.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.secondary_continuity = Some(cont);
    }
    if cfg.enable_rg {
        let rg = radius_of_gyration::compute_radius_of_gyration(protein, mask, cfg);
        if let Some(reason) = &rg.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.radius_of_gyration = Some(rg);
    }
    if cfg.enable_contact_map {
        let cm = contact_map_sanity::compute_contact_map_sanity_with_graph(protein, mask, graph, cfg);
        if let Some(reason) = &cm.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.contact_map = Some(cm);
    }
    if cfg.enable_fold_integrity {
        let fold = fold_integrity_graph::compute_fold_integrity_with_graph(protein, mask, graph, cfg);
        if let Some(reason) = &fold.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.fold_integrity = Some(fold);
    }

    report.passes_thresholds = passes;
    report.reject_reasons = reject_reasons;
    report
}

/// Legacy entry point — builds the contact graph itself.
pub fn run_structure_topology_stage(
    protein: &Protein,
    mask: &[u8],
    cfg: &StructureTopologyConfig,
) -> StructureTopologyReport {
    let graph =
        crate::core::contact_graph::build_contact_graph(protein, mask, cfg.contact_cutoff);
    run_structure_topology_stage_with_graph(protein, mask, &graph, cfg)
}

#[cfg(test)]
mod tests;
