
use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::interface::InterfaceConfig;

const HBOND_MAX_DIST: f32 = 3.5;
const BURIED_NEIGHBOR_DIST: f32 = 8.0;
const BURIED_NEIGHBOR_MIN: usize = 10;

#[derive(Debug, Serialize, Clone)]
pub struct BuriedPolarInterfaceReport {
    pub unsatisfied_buried_polar_count: usize,
    pub interface_residue_count: usize,
    pub fraction_per_interface_residue: f32,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

/// Preferred entry point: reuse the shared `InterfaceContext` for the
/// interface mask. Buried-ness and H-bond detection still need protein
/// coordinates, so we keep `protein`/`mask` as parameters.
pub fn compute_buried_polar_interface_from_ctx(
    protein: &Protein,
    mask: &[u8],
    cfg: &InterfaceConfig,
    ctx: &crate::pipeline::interface::InterfaceContext,
) -> BuriedPolarInterfaceReport {
    let interface_residue_count = ctx.n_interface_residues();
    if interface_residue_count == 0 {
        return BuriedPolarInterfaceReport {
            unsatisfied_buried_polar_count: 0,
            interface_residue_count: 0,
            fraction_per_interface_residue: 0.0,
            passes_thresholds: true,
            reject_reason: None,
        };
    }

    // Buried means at least BURIED_NEIGHBOR_MIN same-chain CA atoms within
    // BURIED_NEIGHBOR_DIST, counted once for every residue on the cell list.
    let neighbor_counts = crate::core::neighbors::ca_neighbor_counts(
        protein,
        mask,
        BURIED_NEIGHBOR_DIST,
        true,
    );
    let mut unsatisfied = 0usize;
    for (i, &count) in neighbor_counts.iter().enumerate() {
        if !ctx.interface_mask[i] || (count as usize) < BURIED_NEIGHBOR_MIN {
            continue;
        }
        if !has_cross_chain_hbond(protein, mask, i, &ctx.interface_mask) {
            unsatisfied += 1;
        }
    }

    let fraction = unsatisfied as f32 / interface_residue_count as f32;
    let mut passes = true;
    let mut reject_reason = None;
    if unsatisfied > cfg.max_unsat_polar {
        passes = false;
        reject_reason = Some("interface_polar:unsatisfied".to_string());
    }

    BuriedPolarInterfaceReport {
        unsatisfied_buried_polar_count: unsatisfied,
        interface_residue_count,
        fraction_per_interface_residue: fraction,
        passes_thresholds: passes,
        reject_reason,
    }
}

/// Legacy entry point — builds the context itself.
pub fn compute_buried_polar_interface(
    protein: &Protein,
    mask: &[u8],
    cfg: &InterfaceConfig,
) -> BuriedPolarInterfaceReport {
    let ctx = crate::pipeline::interface::InterfaceContext::build(protein, mask, cfg.contact_cutoff);
    compute_buried_polar_interface_from_ctx(protein, mask, cfg, &ctx)
}

fn has_cross_chain_hbond(protein: &Protein, mask: &[u8], idx: usize, interface: &[bool]) -> bool {
    let cutoff2 = HBOND_MAX_DIST * HBOND_MAX_DIST;
    let chain_id = protein.chain_id[idx];
    for j in 0..protein.n_res {
        if j == idx {
            continue;
        }
        if !interface[j] {
            continue;
        }
        if mask.get(j).copied().unwrap_or(1) != 0 {
            continue;
        }
        if protein.chain_id[j] == chain_id {
            continue;
        }
        let n_o_dist2 = dist2(
            protein.n_x[idx],
            protein.n_y[idx],
            protein.n_z[idx],
            protein.o_x[j],
            protein.o_y[j],
            protein.o_z[j],
        );
        if n_o_dist2 <= cutoff2 {
            return true;
        }
        let o_n_dist2 = dist2(
            protein.o_x[idx],
            protein.o_y[idx],
            protein.o_z[idx],
            protein.n_x[j],
            protein.n_y[j],
            protein.n_z[j],
        );
        if o_n_dist2 <= cutoff2 {
            return true;
        }
    }
    false
}

#[inline]
fn dist2(x1: f32, y1: f32, z1: f32, x2: f32, y2: f32, z2: f32) -> f32 {
    let dx = x2 - x1;
    let dy = y2 - y1;
    let dz = z2 - z1;
    dx * dx + dy * dy + dz * dz
}
