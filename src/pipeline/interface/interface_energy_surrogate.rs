use serde::Serialize;

use crate::pipeline::interface::{
    InterfaceConfig, buried_polar_interface::BuriedPolarInterfaceReport,
    interface_contact_density::InterfaceContactDensityReport,
    shape_complementarity::ShapeComplementarityReport,
};

#[derive(Debug, Serialize, Clone)]
pub struct InterfaceEnergyReport {
    pub interface_energy_score: f32,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

pub fn compute_interface_energy(
    cfg: &InterfaceConfig,
    contact: Option<&InterfaceContactDensityReport>,
    shape: Option<&ShapeComplementarityReport>,
    buried: Option<&BuriedPolarInterfaceReport>,
) -> InterfaceEnergyReport {
    let contact_density = contact.map(|c| c.contact_density).unwrap_or(0.0);
    let shape_score = shape.map(|s| s.shape_score).unwrap_or(0.0);
    let overlap_norm = shape
        .map(|s| {
            if s.interface_residue_count > 0 {
                s.overlap_count as f32 / s.interface_residue_count as f32
            } else {
                0.0
            }
        })
        .unwrap_or(0.0);
    let unsat_norm = buried
        .map(|b| {
            if cfg.max_unsat_polar == 0 {
                0.0
            } else {
                (b.unsatisfied_buried_polar_count as f32 / cfg.max_unsat_polar as f32).min(1.0)
            }
        })
        .unwrap_or(0.0);

    let score = cfg.energy_w_contact * contact_density
        + cfg.energy_w_shape * shape_score
        + cfg.energy_w_clash * overlap_norm
        + cfg.energy_w_unsat * unsat_norm;

    let mut passes = true;
    let mut reject_reason = None;
    if score < cfg.min_energy_score {
        passes = false;
        reject_reason = Some("interface_energy:unfavorable".to_string());
    }

    InterfaceEnergyReport {
        interface_energy_score: score,
        passes_thresholds: passes,
        reject_reason,
    }
}
