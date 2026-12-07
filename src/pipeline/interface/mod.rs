pub mod buried_polar_interface;
pub mod context;
pub mod interface_area;
pub mod interface_contact_density;
pub mod interface_energy_surrogate;
pub mod shape_complementarity;
pub mod surface_analysis;

pub use context::{InterfaceContext, InterfacePair};
pub use surface_analysis::*;

#[cfg(test)]
mod tests;

use serde::Serialize;

use crate::core::Protein;

#[derive(Debug, Clone)]
pub struct InterfaceConfig {
    pub enable_interface_stage: bool,
    pub enable_area: bool,
    pub enable_contact_density: bool,
    pub enable_buried_polar: bool,
    pub enable_shape: bool,
    pub enable_energy: bool,
    pub contact_cutoff: f32,
    pub min_interface_area: f32,
    pub min_contact_density: f32,
    pub max_unsat_polar: usize,
    pub min_shape_score: f32,
    pub min_energy_score: f32,
    pub energy_w_contact: f32,
    pub energy_w_shape: f32,
    pub energy_w_clash: f32,
    pub energy_w_unsat: f32,
}

impl Default for InterfaceConfig {
    fn default() -> Self {
        Self {
            enable_interface_stage: false,
            enable_area: true,
            enable_contact_density: true,
            enable_buried_polar: true,
            enable_shape: true,
            enable_energy: true,
            contact_cutoff: 5.0,
            min_interface_area: 400.0,
            min_contact_density: 0.01,
            max_unsat_polar: 20,
            min_shape_score: 0.35,
            min_energy_score: -1.0,
            energy_w_contact: 1.0,
            energy_w_shape: 1.0,
            energy_w_clash: -0.5,
            energy_w_unsat: -0.25,
        }
    }
}

#[derive(Debug, Serialize, Clone, Default)]
pub struct InterfaceReport {
    pub area: Option<interface_area::InterfaceAreaReport>,
    pub contact_density: Option<interface_contact_density::InterfaceContactDensityReport>,
    pub buried_polar: Option<buried_polar_interface::BuriedPolarInterfaceReport>,
    pub shape: Option<shape_complementarity::ShapeComplementarityReport>,
    pub energy: Option<interface_energy_surrogate::InterfaceEnergyReport>,
    pub passes_thresholds: bool,
    pub reject_reasons: Vec<String>,
}

pub fn run_interface_stage(
    protein: &Protein,
    mask: &[u8],
    cfg: &InterfaceConfig,
) -> InterfaceReport {
    let mut report = InterfaceReport::default();
    let mut passes = true;
    let mut reject_reasons = Vec::new();

    let ctx = InterfaceContext::build(protein, mask, cfg.contact_cutoff);

    let area = if cfg.enable_area {
        let area = interface_area::compute_interface_area_from_ctx(&ctx, cfg);
        if let Some(reason) = &area.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.area = Some(area.clone());
        Some(area)
    } else {
        None
    };

    let contact_density = if cfg.enable_contact_density {
        let contact = interface_contact_density::compute_interface_contact_density_from_ctx(
            &ctx,
            cfg,
            area.as_ref(),
        );
        if let Some(reason) = &contact.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.contact_density = Some(contact.clone());
        Some(contact)
    } else {
        None
    };

    let buried = if cfg.enable_buried_polar {
        let buried = buried_polar_interface::compute_buried_polar_interface_from_ctx(
            protein, mask, cfg, &ctx,
        );
        if let Some(reason) = &buried.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.buried_polar = Some(buried.clone());
        Some(buried)
    } else {
        None
    };

    let shape = if cfg.enable_shape {
        let shape = shape_complementarity::compute_shape_complementarity_from_ctx(&ctx, cfg);
        if let Some(reason) = &shape.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.shape = Some(shape.clone());
        Some(shape)
    } else {
        None
    };

    if cfg.enable_energy {
        let energy = interface_energy_surrogate::compute_interface_energy(
            cfg,
            contact_density.as_ref(),
            shape.as_ref(),
            buried.as_ref(),
        );
        if let Some(reason) = &energy.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.energy = Some(energy);
    }

    report.passes_thresholds = passes;
    report.reject_reasons = reject_reasons;
    report
}
