//! CB–CB clash detection — a backbone-only proxy for side-chain clashes.
//!
//! Without side-chain atoms we cannot detect the typical AlphaFold/Rosetta
//! artefact of overlapping Lys/Arg/Glu side chains directly. However, the
//! position of a residue's *Cβ* atom is fully determined by N, CA, and C and
//! can be constructed analytically (Engh & Huber geometry — see
//! `Protein::populate_cb`).
//!
//! Two real residues whose CB atoms are within ~2.8 Å of one another almost
//! never occur in correctly-modelled proteins: side chains physically cannot
//! pack that tightly. So CB–CB proximity is an excellent screen for
//! "the model put two big side chains in the same space."
//!
//! Reference threshold:
//!   * CB–CB < 2.4 Å : severe clash (impossible for any non-Gly residues).
//!   * CB–CB < 2.8 Å : likely clash.
//!   * CB–CB < 3.2 Å : marginal — often tolerated by small side chains
//!                     (Ala-Gly, Ser-Ala) but worth flagging.

use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::geometry::GeometryConfig;

#[derive(Debug, Serialize, Clone, Default)]
pub struct CbClashReport {
    pub cb_clashes: usize,
    pub cb_severe_clashes: usize,
    pub cb_inter_chain_clashes: usize,
    pub worst_cb_overlap: f32,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
    /// Top-K residue pairs by CB-CB overlap (descending).
    pub worst_pairs: Vec<(usize, usize)>,
}

/// Threshold below which two CB atoms cannot coexist without side-chain clash.
const CB_CLASH_LIMIT: f32 = 2.8;
/// Severe threshold (any pair below this is a model failure).
const CB_SEVERE_LIMIT: f32 = 2.4;
/// Minimum sequence separation: 1-2 bonded neighbours are excluded for intra-chain.
const MIN_SEQ_SEPARATION: usize = 2;
/// Cell size for spatial grid; equals the look-up radius.
const CELL_SIZE: f32 = CB_CLASH_LIMIT + 0.5;

pub fn compute_cb_clashes(
    protein: &Protein,
    mask: &[u8],
    cfg: &GeometryConfig,
) -> CbClashReport {
    let n = protein.n_res;
    if n < 3 || protein.cb_x.len() != n {
        return CbClashReport::default();
    }

    let mut grid: rustc_hash::FxHashMap<(i32, i32, i32), Vec<usize>> =
        rustc_hash::FxHashMap::default();
    let mut valid: Vec<usize> = Vec::with_capacity(n);
    for i in 0..n {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        let x = protein.cb_x[i];
        if x.is_nan() {
            continue;
        }
        valid.push(i);
        let key = cell_key(x, protein.cb_y[i], protein.cb_z[i], CELL_SIZE);
        grid.entry(key).or_default().push(i);
    }

    let cb_limit2 = CB_CLASH_LIMIT * CB_CLASH_LIMIT;
    let severe2 = CB_SEVERE_LIMIT * CB_SEVERE_LIMIT;

    let mut total = 0usize;
    let mut severe = 0usize;
    let mut inter_chain = 0usize;
    let mut worst_overlap = 0.0f32;
    let mut worst_pairs: Vec<(f32, usize, usize)> = Vec::with_capacity(8);

    for &i in &valid {
        let ix = protein.cb_x[i];
        let iy = protein.cb_y[i];
        let iz = protein.cb_z[i];
        let chain_i = protein.chain_id[i];
        let base = cell_key(ix, iy, iz, CELL_SIZE);
        for (dx, dy, dz) in NEIGHBOR_CELLS {
            let key = (base.0 + dx, base.1 + dy, base.2 + dz);
            let Some(cell) = grid.get(&key) else { continue };
            for &j in cell {
                if j <= i {
                    continue;
                }
                let same_chain = chain_i == protein.chain_id[j];
                if same_chain && j - i < MIN_SEQ_SEPARATION {
                    continue;
                }
                let dx = protein.cb_x[j] - ix;
                let dy = protein.cb_y[j] - iy;
                let dz = protein.cb_z[j] - iz;
                let d2 = dx * dx + dy * dy + dz * dz;
                if d2 < cb_limit2 {
                    total += 1;
                    let dist = d2.sqrt();
                    let overlap = CB_CLASH_LIMIT - dist;
                    if d2 < severe2 {
                        severe += 1;
                    }
                    if !same_chain {
                        inter_chain += 1;
                    }
                    if overlap > worst_overlap {
                        worst_overlap = overlap;
                    }
                    push_worst(&mut worst_pairs, overlap, i, j);
                }
            }
        }
    }

    worst_pairs.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal));
    let worst_pairs_idx: Vec<(usize, usize)> =
        worst_pairs.into_iter().map(|(_, a, b)| (a, b)).collect();

    let mut passes = true;
    let mut reject_reason = None;
    if severe > cfg.max_severe_clashes {
        passes = false;
        reject_reason = Some("cb_clashes:too_many_severe".to_string());
    } else if total > cfg.max_clashes {
        passes = false;
        reject_reason = Some("cb_clashes:too_many".to_string());
    }

    CbClashReport {
        cb_clashes: total,
        cb_severe_clashes: severe,
        cb_inter_chain_clashes: inter_chain,
        worst_cb_overlap: worst_overlap,
        passes_thresholds: passes,
        reject_reason,
        worst_pairs: worst_pairs_idx,
    }
}

const WORST_K: usize = 5;

#[inline]
fn push_worst(buf: &mut Vec<(f32, usize, usize)>, overlap: f32, a: usize, b: usize) {
    if buf.len() < WORST_K {
        buf.push((overlap, a, b));
        return;
    }
    let (mut min_i, mut min_v) = (0, buf[0].0);
    for (i, p) in buf.iter().enumerate().skip(1) {
        if p.0 < min_v {
            min_i = i;
            min_v = p.0;
        }
    }
    if overlap > min_v {
        buf[min_i] = (overlap, a, b);
    }
}

#[inline]
fn cell_key(x: f32, y: f32, z: f32, cell: f32) -> (i32, i32, i32) {
    (
        (x / cell).floor() as i32,
        (y / cell).floor() as i32,
        (z / cell).floor() as i32,
    )
}

const NEIGHBOR_CELLS: [(i32, i32, i32); 27] = {
    let mut cells = [(0i32, 0i32, 0i32); 27];
    let mut idx = 0usize;
    let mut dx = -1i32;
    while dx <= 1 {
        let mut dy = -1i32;
        while dy <= 1 {
            let mut dz = -1i32;
            while dz <= 1 {
                cells[idx] = (dx, dy, dz);
                idx += 1;
                dz += 1;
            }
            dy += 1;
        }
        dx += 1;
    }
    cells
};

#[cfg(test)]
#[path = "cb_clashes_tests.rs"]
mod tests;
