//! Shared cross-chain context built once per interface stage.
//!
//! Previously each of the four interface filters (area, contact_density,
//! buried_polar, shape) performed its own O(N²) (or grid-accelerated O(N))
//! pass to enumerate cross-chain residue pairs — four redundant scans of
//! the same data. This module factors that work into a single pass.
//!
//! The context exposes:
//!   * `interface_mask`     — `Vec<bool>` of length `n_res`, true for
//!                            residues with at least one cross-chain contact.
//!   * `pairs`              — flat list of `(i, j, dist2)` cross-chain pairs
//!                            with `i < j`. Ordered by `i`.
//!   * `per_residue_contacts` — `Vec<u32>` count of cross-chain contacts
//!                              per residue.
//!   * `cross_chain_min_dist` — `Vec<f32>` per interface residue, the
//!                              squared distance to the closest cross-chain
//!                              partner (used by shape complementarity).
//!
//! Build cost: one cell list, one half-shell sweep over it.

use crate::core::Protein;
use crate::core::cell_list::CellList;

#[derive(Debug, Default, Clone)]
pub struct InterfacePair {
    pub i: usize,
    pub j: usize,
    pub dist2: f32,
}

#[derive(Debug, Default, Clone)]
pub struct InterfaceContext {
    /// `n_res`-length boolean mask: true if the residue participates in any
    /// cross-chain contact within the cutoff.
    pub interface_mask: Vec<bool>,
    /// Flat list of cross-chain pairs (i < j), sorted by `i`.
    pub pairs: Vec<InterfacePair>,
    /// Number of cross-chain contacts per residue.
    pub per_residue_contacts: Vec<u32>,
    /// For each residue, squared distance to its closest cross-chain partner.
    /// `f32::INFINITY` if the residue has no cross-chain contact.
    pub min_cross_chain_dist2: Vec<f32>,
    pub cutoff: f32,
}

impl InterfaceContext {
    pub fn empty(n_res: usize, cutoff: f32) -> Self {
        Self {
            interface_mask: vec![false; n_res],
            pairs: Vec::new(),
            per_residue_contacts: vec![0; n_res],
            min_cross_chain_dist2: vec![f32::INFINITY; n_res],
            cutoff,
        }
    }

    /// Build the context for a `Protein` filtered by `mask`. Only pairs
    /// `(i, j)` with `i < j`, different `chain_id`, neither masked, and
    /// CA-CA distance ≤ `cutoff` are kept.
    ///
    /// Every candidate pair is examined once, from the cell list's
    /// half-shell walk.
    pub fn build(protein: &Protein, mask: &[u8], cutoff: f32) -> Self {
        let n = protein.n_res;
        let mut ctx = Self::empty(n, cutoff);
        if n < 2 || mask.len() != n {
            return ctx;
        }
        let mut first_chain = None;
        let mut multi_chain = false;
        for i in 0..n {
            if mask[i] != 0 {
                continue;
            }
            match first_chain {
                None => first_chain = Some(protein.chain_id[i]),
                Some(c) if c != protein.chain_id[i] => {
                    multi_chain = true;
                    break;
                }
                _ => {}
            }
        }
        if !multi_chain {
            return ctx;
        }

        let cutoff2 = cutoff * cutoff;
        let cells = CellList::build(
            &protein.ca_x,
            &protein.ca_y,
            &protein.ca_z,
            |i| mask[i] == 0,
            cutoff.max(0.1),
        );
        let chains: Vec<u8> = cells.idx.iter().map(|&j| protein.chain_id[j as usize]).collect();
        cells.for_each_forward_range(|p, range| {
            let (ax, ay, az) = (cells.xs[p], cells.ys[p], cells.zs[p]);
            let chain_p = chains[p];
            for q in range {
                if chains[q] == chain_p {
                    continue;
                }
                let dx = cells.xs[q] - ax;
                let dy = cells.ys[q] - ay;
                let dz = cells.zs[q] - az;
                let d2 = dx * dx + dy * dy + dz * dz;
                if d2 <= cutoff2 {
                    let (i, j) = (cells.idx[p] as usize, cells.idx[q] as usize);
                    let (i, j) = if i < j { (i, j) } else { (j, i) };
                    ctx.pairs.push(InterfacePair { i, j, dist2: d2 });
                    ctx.interface_mask[i] = true;
                    ctx.interface_mask[j] = true;
                    ctx.per_residue_contacts[i] += 1;
                    ctx.per_residue_contacts[j] += 1;
                    if d2 < ctx.min_cross_chain_dist2[i] {
                        ctx.min_cross_chain_dist2[i] = d2;
                    }
                    if d2 < ctx.min_cross_chain_dist2[j] {
                        ctx.min_cross_chain_dist2[j] = d2;
                    }
                }
            }
        });
        ctx.pairs.sort_unstable_by_key(|p| (p.i, p.j));

        ctx
    }

    pub fn n_cross_chain_pairs(&self) -> usize {
        self.pairs.len()
    }

    pub fn n_interface_residues(&self) -> usize {
        self.interface_mask.iter().filter(|&&b| b).count()
    }
}

#[cfg(test)]
#[path = "context_tests.rs"]
mod tests;
