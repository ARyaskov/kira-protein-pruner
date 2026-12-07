//! CB–CB clash detection — a backbone-only proxy for side-chain clashes.
//!
//! Without side-chain atoms we cannot detect the typical AlphaFold/Rosetta
//! artefact of overlapping Lys/Arg/Glu side chains directly. However, the
//! position of a residue's *Cβ* atom is fully determined by N, CA, and C and
//! can be constructed analytically (ideal tetrahedral geometry, validated at
//! 0.18 Å RMSD against deposited CB atoms — see `Protein::populate_cb`).
//! That accuracy matters here: the thresholds below are 2.4–3.2 Å, so a
//! placement error of half an ångström would be a different answer.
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
//!     (Ala-Gly, Ser-Ala) but worth flagging.

use serde::Serialize;

use crate::core::Protein;
use crate::core::cell_list::CellList;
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

pub fn compute_cb_clashes(protein: &Protein, mask: &[u8], cfg: &GeometryConfig) -> CbClashReport {
    let n = protein.n_res;
    if n < 3 || protein.cb_x.len() != n {
        return CbClashReport::default();
    }

    // Half-shell walk over the CB cell list: each candidate pair once.
    let cells = CellList::build(
        &protein.cb_x,
        &protein.cb_y,
        &protein.cb_z,
        |i| mask.get(i).copied().unwrap_or(1) == 0,
        CELL_SIZE,
    );
    let chains: Vec<u8> = cells
        .idx
        .iter()
        .map(|&j| protein.chain_id[j as usize])
        .collect();

    let cb_limit2 = CB_CLASH_LIMIT * CB_CLASH_LIMIT;
    let severe2 = CB_SEVERE_LIMIT * CB_SEVERE_LIMIT;

    let mut total = 0usize;
    let mut severe = 0usize;
    let mut inter_chain = 0usize;
    let mut worst_overlap = 0.0f32;
    let mut worst_pairs: Vec<(f32, usize, usize)> = Vec::with_capacity(8);

    cells.for_each_forward_range(|p, range| {
        let (px, py, pz) = (cells.xs[p], cells.ys[p], cells.zs[p]);
        let chain_p = chains[p];
        let ip = cells.idx[p] as usize;
        for q in range {
            let iq = cells.idx[q] as usize;
            let same_chain = chain_p == chains[q];
            if same_chain && ip.abs_diff(iq) < MIN_SEQ_SEPARATION {
                continue;
            }
            let dx = cells.xs[q] - px;
            let dy = cells.ys[q] - py;
            let dz = cells.zs[q] - pz;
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
                push_worst(&mut worst_pairs, overlap, ip.min(iq), ip.max(iq));
            }
        }
    });

    worst_pairs.sort_by(worst_first);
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

/// Larger overlap first; among equal overlaps the lower residue pair
/// first, so the list does not depend on the order pairs were met in.
fn worst_first(a: &(f32, usize, usize), b: &(f32, usize, usize)) -> std::cmp::Ordering {
    b.0.partial_cmp(&a.0)
        .unwrap_or(std::cmp::Ordering::Equal)
        .then((a.1, a.2).cmp(&(b.1, b.2)))
}

/// Keeps the `WORST_K` pairs that sort first under [`worst_first`].
#[inline]
fn push_worst(buf: &mut Vec<(f32, usize, usize)>, overlap: f32, a: usize, b: usize) {
    let candidate = (overlap, a, b);
    if buf.len() < WORST_K {
        buf.push(candidate);
        return;
    }
    let (mut last_i, mut last) = (0usize, buf[0]);
    for (i, p) in buf.iter().enumerate().skip(1) {
        if worst_first(p, &last) == std::cmp::Ordering::Greater {
            last_i = i;
            last = *p;
        }
    }
    if worst_first(&candidate, &last) == std::cmp::Ordering::Less {
        buf[last_i] = candidate;
    }
}

#[cfg(test)]
#[path = "cb_clashes_tests.rs"]
mod tests;
