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
//! Build cost: one cell-grid (FxHashMap), one O(n + pairs) sweep.

use crate::core::Protein;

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
    /// Uses a spatial grid (`FxHashMap`) to avoid the naive O(N²) sweep.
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

        let cell_size = cutoff.max(0.1);
        let cutoff2 = cutoff * cutoff;
        let mut grid: rustc_hash::FxHashMap<(i32, i32, i32), Vec<usize>> =
            rustc_hash::FxHashMap::default();
        let mut valid = Vec::with_capacity(n);
        for i in 0..n {
            if mask[i] != 0 {
                continue;
            }
            let key = cell_key(
                protein.ca_x[i],
                protein.ca_y[i],
                protein.ca_z[i],
                cell_size,
            );
            grid.entry(key).or_default().push(i);
            valid.push(i);
        }

        for &i in &valid {
            let chain_i = protein.chain_id[i];
            let ax = protein.ca_x[i];
            let ay = protein.ca_y[i];
            let az = protein.ca_z[i];
            let base = cell_key(ax, ay, az, cell_size);
            for (dx, dy, dz) in NEIGHBOR_CELLS {
                let key = (base.0 + dx, base.1 + dy, base.2 + dz);
                let Some(cell) = grid.get(&key) else { continue };
                for &j in cell {
                    if j <= i {
                        continue;
                    }
                    if protein.chain_id[j] == chain_i {
                        continue;
                    }
                    let dx = protein.ca_x[j] - ax;
                    let dy = protein.ca_y[j] - ay;
                    let dz = protein.ca_z[j] - az;
                    let d2 = dx * dx + dy * dy + dz * dz;
                    if d2 <= cutoff2 {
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
            }
        }

        ctx
    }

    pub fn n_cross_chain_pairs(&self) -> usize {
        self.pairs.len()
    }

    pub fn n_interface_residues(&self) -> usize {
        self.interface_mask.iter().filter(|&&b| b).count()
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
#[path = "context_tests.rs"]
mod tests;
