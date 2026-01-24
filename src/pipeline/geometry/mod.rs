pub mod approx_hbonds;
pub mod backbone_geometry;
pub mod bad_regions;
pub mod ca_geometry;
pub mod packing_density;
pub mod stage_filters;
pub mod steric_clashes;
pub mod unsatisfied_polar;

use serde::Serialize;

use crate::core::Protein;

#[derive(Debug, Clone)]
pub struct GeometryConfig {
    pub enable_steric_clashes: bool,
    pub enable_backbone_geometry: bool,
    pub enable_packing_density: bool,
    pub enable_unsatisfied_polar: bool,
    pub enable_approx_hbonds: bool,
    pub vdw_scale: f32,
    pub clash_tolerance: f32,
    pub severe_clash_tolerance: f32,
    pub max_clashes: usize,
    pub max_severe_clashes: usize,
    pub backbone_outlier_fraction_max: f32,
    pub packing_void_fraction_max: f32,
    pub unsatisfied_polar_max: usize,
    pub min_hbonds: usize,
}

impl Default for GeometryConfig {
    fn default() -> Self {
        Self {
            enable_steric_clashes: true,
            enable_backbone_geometry: true,
            enable_packing_density: true,
            enable_unsatisfied_polar: true,
            enable_approx_hbonds: true,
            vdw_scale: 1.0,
            clash_tolerance: 0.4,
            severe_clash_tolerance: 0.7,
            max_clashes: 25,
            max_severe_clashes: 5,
            backbone_outlier_fraction_max: 0.05,
            packing_void_fraction_max: 0.30,
            unsatisfied_polar_max: 30,
            min_hbonds: 5,
        }
    }
}

#[derive(Debug, Serialize, Clone, Default)]
pub struct GeometryReport {
    pub steric_clashes: Option<steric_clashes::StericClashReport>,
    pub backbone_geometry: Option<backbone_geometry::BackboneGeometryReport>,
    pub packing_density: Option<packing_density::PackingDensityReport>,
    pub unsatisfied_polar: Option<unsatisfied_polar::UnsatisfiedPolarReport>,
    pub approx_hbonds: Option<approx_hbonds::ApproxHbondReport>,
    pub passes_thresholds: bool,
    pub reject_reasons: Vec<String>,
}

pub fn run_geometry_stage(protein: &Protein, mask: &[u8], cfg: &GeometryConfig) -> GeometryReport {
    let mut report = GeometryReport::default();
    let mut passes = true;
    let mut reject_reasons = Vec::new();

    let hbonds = if cfg.enable_approx_hbonds {
        let hbond_report = approx_hbonds::compute_approx_hbonds(protein, mask, cfg);
        if let Some(reason) = &hbond_report.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.approx_hbonds = Some(hbond_report.clone());
        Some(hbond_report)
    } else {
        None
    };

    if cfg.enable_steric_clashes {
        let clashes = steric_clashes::compute_steric_clashes(protein, mask, cfg);
        if let Some(reason) = &clashes.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.steric_clashes = Some(clashes);
    }

    if cfg.enable_backbone_geometry {
        let backbone = backbone_geometry::compute_backbone_geometry(protein, mask, cfg);
        if let Some(reason) = &backbone.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.backbone_geometry = Some(backbone);
    }

    if cfg.enable_packing_density {
        let packing = packing_density::compute_packing_density(protein, mask, cfg);
        if let Some(reason) = &packing.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.packing_density = Some(packing);
    }

    if cfg.enable_unsatisfied_polar {
        let unsat =
            unsatisfied_polar::compute_unsatisfied_polar(protein, mask, cfg, hbonds.as_ref());
        if let Some(reason) = &unsat.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.unsatisfied_polar = Some(unsat);
    }

    report.passes_thresholds = passes;
    report.reject_reasons = reject_reasons;
    report
}

#[cfg(test)]
mod tests;
