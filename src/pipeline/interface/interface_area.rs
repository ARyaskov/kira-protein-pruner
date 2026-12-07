use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::interface::InterfaceConfig;

#[derive(Debug, Serialize, Clone)]
pub struct InterfaceAreaReport {
    pub interface_area: f32,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

/// Compute interface area from a pre-built `InterfaceContext`. This is the
/// preferred entry point: the context's pair list is reused across all four
/// interface filters, so we avoid the previous 4× redundant O(N) scan.
///
/// The 20.0 Å² factor per CA-CA contact is a rough literature-derived proxy
/// (Jones & Thornton 1996 sees ~8-12 Å² per heavy-atom contact; we apply
/// a coarser CA-level factor here). This is a known limitation of backbone-
/// only interface analysis — true Sc requires all-atom SASA.
pub fn compute_interface_area_from_ctx(
    ctx: &crate::pipeline::interface::InterfaceContext,
    cfg: &InterfaceConfig,
) -> InterfaceAreaReport {
    let contacts = ctx.n_cross_chain_pairs();
    let interface_area = contacts as f32 * 20.0;
    let mut passes = true;
    let mut reject_reason = None;
    if interface_area < cfg.min_interface_area {
        passes = false;
        reject_reason = Some("interface_area:too_small".to_string());
    }
    InterfaceAreaReport {
        interface_area,
        passes_thresholds: passes,
        reject_reason,
    }
}

/// Legacy entry point retained for callers that haven't migrated yet. It now
/// builds an `InterfaceContext` internally and delegates — no behaviour
/// change, but every call still pays the build cost once.
pub fn compute_interface_area(
    protein: &Protein,
    mask: &[u8],
    cfg: &InterfaceConfig,
) -> InterfaceAreaReport {
    let ctx =
        crate::pipeline::interface::InterfaceContext::build(protein, mask, cfg.contact_cutoff);
    compute_interface_area_from_ctx(&ctx, cfg)
}
