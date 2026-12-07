//! Neighbour counts and adjacency on a cell list.
//!
//! Six stages count CA neighbours within a fixed radius, and each of them
//! did it by scanning every residue for every residue. This module bins the
//! CA atoms once into cells of the query radius ([`CellList`]) and answers
//! each residue from the 27 surrounding cells, which is linear in the
//! number of residues instead of quadratic.

use crate::core::Protein;
use crate::core::cell_list::CellList;

/// Number of unmasked CA atoms within `radius` of each residue's CA,
/// excluding the residue itself. With `same_chain` only residues of the
/// same chain are counted. Masked residues get 0 and are not counted as
/// neighbours of anyone.
pub fn ca_neighbor_counts(
    protein: &Protein,
    mask: &[u8],
    radius: f32,
    same_chain: bool,
) -> Vec<u32> {
    let n = protein.n_res;
    let mut out = vec![0u32; n];
    // `radius` must be a positive finite number; NaN is rejected explicitly.
    if n == 0 || mask.len() != n || radius.is_nan() || radius <= 0.0 {
        return out;
    }
    let r2 = radius * radius;
    let cells = CellList::build(
        &protein.ca_x,
        &protein.ca_y,
        &protein.ca_z,
        |i| mask[i] == 0,
        radius,
    );
    let chains: Vec<u8> = cells
        .idx
        .iter()
        .map(|&j| protein.chain_id[j as usize])
        .collect();

    for (i, &m) in mask.iter().enumerate().take(n) {
        if m != 0 || !protein.ca_x[i].is_finite() {
            continue;
        }
        let (ax, ay, az) = (protein.ca_x[i], protein.ca_y[i], protein.ca_z[i]);
        let chain = protein.chain_id[i];
        let mut count = 0u32;
        cells.for_each_neighbor_range(ax, ay, az, |range| {
            for p in range {
                if cells.idx[p] as usize == i || (same_chain && chains[p] != chain) {
                    continue;
                }
                let ddx = cells.xs[p] - ax;
                let ddy = cells.ys[p] - ay;
                let ddz = cells.zs[p] - az;
                if ddx * ddx + ddy * ddy + ddz * ddz <= r2 {
                    count += 1;
                }
            }
        });
        out[i] = count;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The grid answer must equal the brute-force answer on a real
    /// structure, for both chain modes.
    #[test]
    fn grid_matches_brute_force_on_lysozyme_and_spike() {
        for name in ["1AKI.pdb", "6VSB.pdb"] {
            let path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(name);
            let (protein, _) = crate::core::load_pdb(&path).expect("load");
            let mut mask = vec![0u8; protein.n_res];
            // Mask a few residues so that branch is exercised too.
            for i in (0..protein.n_res).step_by(97) {
                mask[i] = 1;
            }
            for same_chain in [true, false] {
                let grid = ca_neighbor_counts(&protein, &mask, 8.0, same_chain);
                for i in 0..protein.n_res {
                    let expected = if mask[i] != 0 {
                        0
                    } else {
                        (0..protein.n_res)
                            .filter(|&j| {
                                j != i
                                    && mask[j] == 0
                                    && (!same_chain || protein.chain_id[j] == protein.chain_id[i])
                            })
                            .filter(|&j| {
                                let dx = protein.ca_x[j] - protein.ca_x[i];
                                let dy = protein.ca_y[j] - protein.ca_y[i];
                                let dz = protein.ca_z[j] - protein.ca_z[i];
                                dx * dx + dy * dy + dz * dz <= 64.0
                            })
                            .count() as u32
                    };
                    assert_eq!(
                        grid[i], expected,
                        "{name} residue {i} same_chain={same_chain}"
                    );
                }
            }
        }
    }
}

/// CA–CA adjacency lists within `cutoff`, built on the cell list.
///
/// Edges join unmasked residues `i < j` whose CA atoms are within `cutoff`;
/// with `same_chain` only residues of one chain are joined, and pairs closer
/// than `seq_gate` in sequence *within a chain* are skipped (so `seq_gate`
/// = 2 drops the trivially bonded i, i±1, i±2 contacts). Each list is sorted
/// ascending, which keeps BFS-order-dependent consumers (cycle counting on a
/// spanning tree) bit-identical to the old double-loop builder.
pub fn ca_adjacency(
    protein: &Protein,
    mask: &[u8],
    cutoff: f32,
    seq_gate: usize,
    same_chain: bool,
) -> Vec<Vec<u32>> {
    let n = protein.n_res;
    let mut adj: Vec<Vec<u32>> = vec![Vec::new(); n];
    if n == 0 || mask.len() != n || cutoff.is_nan() || cutoff <= 0.0 {
        return adj;
    }
    let r2 = cutoff * cutoff;
    let cells = CellList::build(
        &protein.ca_x,
        &protein.ca_y,
        &protein.ca_z,
        |i| mask[i] == 0,
        cutoff,
    );
    let chains: Vec<u8> = cells
        .idx
        .iter()
        .map(|&j| protein.chain_id[j as usize])
        .collect();

    for (i, &m) in mask.iter().enumerate().take(n) {
        if m != 0 || !protein.ca_x[i].is_finite() {
            continue;
        }
        let (ax, ay, az) = (protein.ca_x[i], protein.ca_y[i], protein.ca_z[i]);
        let chain = protein.chain_id[i];
        cells.for_each_neighbor_range(ax, ay, az, |range| {
            for p in range {
                let j = cells.idx[p] as usize;
                if j <= i {
                    continue;
                }
                let same = chains[p] == chain;
                if (same_chain && !same) || (same && j - i <= seq_gate) {
                    continue;
                }
                let ddx = cells.xs[p] - ax;
                let ddy = cells.ys[p] - ay;
                let ddz = cells.zs[p] - az;
                if ddx * ddx + ddy * ddy + ddz * ddz <= r2 {
                    adj[i].push(j as u32);
                    adj[j].push(i as u32);
                }
            }
        });
    }
    for list in adj.iter_mut() {
        list.sort_unstable();
    }
    adj
}

#[cfg(test)]
mod adjacency_tests {
    use super::*;

    /// Must reproduce the double-loop builder exactly, lists included.
    #[test]
    fn grid_adjacency_matches_brute_force() {
        for name in ["1AKI.pdb", "6VSB.pdb"] {
            let path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(name);
            let (p, _) = crate::core::load_pdb(&path).expect("load");
            let mask = vec![0u8; p.n_res];
            for (same_chain, gate) in [(true, 2usize), (true, 0), (false, 2)] {
                let grid = ca_adjacency(&p, &mask, 8.0, gate, same_chain);
                let mut brute: Vec<Vec<u32>> = vec![Vec::new(); p.n_res];
                for i in 0..p.n_res {
                    for j in (i + 1)..p.n_res {
                        let same = p.chain_id[i] == p.chain_id[j];
                        if same_chain && !same {
                            continue;
                        }
                        if same && j - i <= gate {
                            continue;
                        }
                        let dx = p.ca_x[j] - p.ca_x[i];
                        let dy = p.ca_y[j] - p.ca_y[i];
                        let dz = p.ca_z[j] - p.ca_z[i];
                        if dx * dx + dy * dy + dz * dz <= 64.0 {
                            brute[i].push(j as u32);
                            brute[j].push(i as u32);
                        }
                    }
                }
                assert_eq!(grid, brute, "{name} same_chain={same_chain} gate={gate}");
            }
        }
    }
}
