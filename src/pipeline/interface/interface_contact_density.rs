use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::interface::{InterfaceConfig, interface_area::InterfaceAreaReport};

#[derive(Debug, Serialize, Clone)]
pub struct InterfaceContactDensityReport {
    pub total_contacts: usize,
    pub contact_density: f32,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

/// Preferred entry point: uses the pre-built `InterfaceContext` so the
/// O(N) cross-chain scan happens exactly once per interface stage.
pub fn compute_interface_contact_density_from_ctx(
    ctx: &crate::pipeline::interface::InterfaceContext,
    cfg: &InterfaceConfig,
    area: Option<&InterfaceAreaReport>,
) -> InterfaceContactDensityReport {
    let contacts = ctx.n_cross_chain_pairs();
    let interface_area = area
        .map(|a| a.interface_area)
        .unwrap_or(contacts as f32 * 20.0);
    let contact_density = if interface_area > 0.0 {
        contacts as f32 / interface_area
    } else {
        0.0
    };
    let mut passes = true;
    let mut reject_reason = None;
    if contact_density < cfg.min_contact_density {
        passes = false;
        reject_reason = Some("interface_contact_density:too_low".to_string());
    }
    InterfaceContactDensityReport {
        total_contacts: contacts,
        contact_density,
        passes_thresholds: passes,
        reject_reason,
    }
}

/// Legacy entry point — builds an `InterfaceContext` internally.
pub fn compute_interface_contact_density(
    protein: &Protein,
    mask: &[u8],
    cfg: &InterfaceConfig,
    area: Option<&InterfaceAreaReport>,
) -> InterfaceContactDensityReport {
    let ctx =
        crate::pipeline::interface::InterfaceContext::build(protein, mask, cfg.contact_cutoff);
    compute_interface_contact_density_from_ctx(&ctx, cfg, area)
}
