use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::structure_topology::StructureTopologyConfig;

#[derive(Debug, Serialize, Clone)]
pub struct SecondaryCompositionReport {
    pub fraction_alpha: f32,
    pub fraction_beta: f32,
    pub fraction_coil: f32,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

pub fn compute_secondary_composition(
    protein: &Protein,
    mask: &[u8],
    cfg: &StructureTopologyConfig,
) -> SecondaryCompositionReport {
    let assignment = crate::pipeline::secondary::assign_secondary(protein, mask);
    compute_secondary_composition_with(protein, mask, &assignment, cfg)
}

/// Composition on a precomputed assignment. The protein is not needed once
/// the labels exist; the parameter stays for symmetry with the continuity
/// check and so callers can pass the same arguments to both.
pub fn compute_secondary_composition_with(
    _protein: &Protein,
    mask: &[u8],
    assignment: &crate::pipeline::secondary::SecondaryAssignment,
    cfg: &StructureTopologyConfig,
) -> SecondaryCompositionReport {
    let labels = &assignment.labels;
    let mut helix = 0usize;
    let mut beta = 0usize;
    let mut coil = 0usize;
    for (i, label) in labels.iter().enumerate() {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        match *label {
            1 => helix += 1,
            2 => beta += 1,
            _ => coil += 1,
        }
    }
    let total = (helix + beta + coil).max(1) as f32;
    let fraction_alpha = helix as f32 / total;
    let fraction_beta = beta as f32 / total;
    let fraction_coil = coil as f32 / total;
    let mut passes = true;
    let mut reject_reason = None;
    if !(cfg.alpha_min..=cfg.alpha_max).contains(&fraction_alpha)
        || !(cfg.beta_min..=cfg.beta_max).contains(&fraction_beta)
        || !(cfg.coil_min..=cfg.coil_max).contains(&fraction_coil)
    {
        passes = false;
        reject_reason = Some("secondary_structure:composition_out_of_range".to_string());
    }

    SecondaryCompositionReport {
        fraction_alpha,
        fraction_beta,
        fraction_coil,
        passes_thresholds: passes,
        reject_reason,
    }
}
