use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::interface::InterfaceConfig;

const GOOD_MIN_DIST: f32 = 4.0;
const GOOD_MAX_DIST: f32 = 8.0;
const OVERLAP_DIST: f32 = 3.0;
const GAP_DIST: f32 = 10.0;

#[derive(Debug, Serialize, Clone)]
pub struct ShapeComplementarityReport {
    pub shape_score: f32,
    pub interface_residue_count: usize,
    pub overlap_count: usize,
    pub gap_count: usize,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

/// Preferred entry point: shape complementarity from a pre-built
/// `InterfaceContext`. Uses the context's `min_cross_chain_dist2` directly
/// instead of redundantly re-scanning cross-chain pairs.
pub fn compute_shape_complementarity_from_ctx(
    ctx: &crate::pipeline::interface::InterfaceContext,
    cfg: &InterfaceConfig,
) -> ShapeComplementarityReport {
    let interface_residue_count = ctx.n_interface_residues();
    if interface_residue_count == 0 {
        return ShapeComplementarityReport {
            shape_score: 0.0,
            interface_residue_count: 0,
            overlap_count: 0,
            gap_count: 0,
            passes_thresholds: true,
            reject_reason: None,
        };
    }

    let mut good = 0usize;
    let mut overlap = 0usize;
    let mut gap = 0usize;
    let overlap2 = OVERLAP_DIST * OVERLAP_DIST;
    let gap2 = GAP_DIST * GAP_DIST;
    let good_min2 = GOOD_MIN_DIST * GOOD_MIN_DIST;
    let good_max2 = GOOD_MAX_DIST * GOOD_MAX_DIST;
    for (i, &is_iface) in ctx.interface_mask.iter().enumerate() {
        if !is_iface {
            continue;
        }
        let d2 = ctx.min_cross_chain_dist2[i];
        if !d2.is_finite() || d2 >= gap2 {
            gap += 1;
        } else if d2 <= overlap2 {
            overlap += 1;
        } else if d2 >= good_min2 && d2 <= good_max2 {
            good += 1;
        }
    }

    let mut score = (good as f32 - 0.5 * overlap as f32) / interface_residue_count as f32;
    if score.is_nan() {
        score = 0.0;
    }
    score = score.clamp(0.0, 1.0);

    let mut passes = true;
    let mut reject_reason = None;
    if score < cfg.min_shape_score {
        passes = false;
        reject_reason = Some("interface_shape:poor_fit".to_string());
    }

    ShapeComplementarityReport {
        shape_score: score,
        interface_residue_count,
        overlap_count: overlap,
        gap_count: gap,
        passes_thresholds: passes,
        reject_reason,
    }
}

/// Legacy entry point — builds the context itself.
pub fn compute_shape_complementarity(
    protein: &Protein,
    mask: &[u8],
    cfg: &InterfaceConfig,
) -> ShapeComplementarityReport {
    let ctx =
        crate::pipeline::interface::InterfaceContext::build(protein, mask, cfg.contact_cutoff);
    compute_shape_complementarity_from_ctx(&ctx, cfg)
}
