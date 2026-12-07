//! CA–CA contact graph in compressed sparse row form.
//!
//! One `offsets` vector and one `flat` vector hold the whole graph: two
//! allocations instead of one `Vec` per residue. The builder walks a
//! [`CellList`] with the half-shell rule, so every candidate pair is tested
//! once, and writes the rows directly; nothing is built as `Vec<Vec<_>>`
//! and converted afterwards. Rows are sorted ascending, which makes the
//! graph a canonical function of the coordinates rather than of the order
//! in which cells happened to be visited.

use crate::core::Protein;
use crate::core::cell_list::CellList;

/// Residue contact graph, CSR layout, rows sorted ascending.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ContactGraph {
    /// `offsets[i]..offsets[i + 1]` is row `i` of `flat`; length `n_res + 1`.
    offsets: Vec<u32>,
    /// Neighbour indices, row after row.
    flat: Vec<u32>,
}

impl ContactGraph {
    /// Number of residues (rows), masked ones included as empty rows.
    pub fn n_res(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }

    /// Neighbour indices of residue `i`, ascending. Empty when `i` is out of
    /// range.
    #[inline]
    pub fn neighbors(&self, i: usize) -> impl Iterator<Item = usize> + '_ {
        self.neighbors_u32(i).iter().map(|&x| x as usize)
    }

    /// Neighbour indices of residue `i` as the stored `u32` slice.
    #[inline]
    pub fn neighbors_u32(&self, i: usize) -> &[u32] {
        if i + 1 >= self.offsets.len() {
            return &[];
        }
        &self.flat[self.offsets[i] as usize..self.offsets[i + 1] as usize]
    }

    /// Number of neighbours of residue `i`.
    #[inline]
    pub fn degree(&self, i: usize) -> usize {
        self.neighbors_u32(i).len()
    }

    /// Total number of directed neighbour entries (twice the edge count).
    pub fn edge_count(&self) -> usize {
        self.flat.len()
    }

    /// Builds the CSR layout from an adjacency list, rows taken as given.
    pub fn from_vec_vec(adj: &[Vec<usize>]) -> Self {
        let n = adj.len();
        let mut offsets = Vec::with_capacity(n + 1);
        offsets.push(0u32);
        let mut total = 0usize;
        for row in adj {
            total = total.saturating_add(row.len());
            offsets.push(total as u32);
        }
        let mut flat = Vec::with_capacity(total);
        for row in adj {
            flat.extend(row.iter().map(|&v| v as u32));
        }
        Self { offsets, flat }
    }

    /// Expands the graph into one `Vec` per residue.
    pub fn to_vec_vec(&self) -> Vec<Vec<usize>> {
        (0..self.n_res())
            .map(|i| self.neighbors(i).collect())
            .collect()
    }

    /// Builds the graph from undirected edges `(a, b)`; each edge appears in
    /// both rows and every row comes out sorted.
    pub fn from_edges(n: usize, edges: &[[u32; 2]]) -> Self {
        let mut offsets = vec![0u32; n + 1];
        for e in edges {
            offsets[e[0] as usize + 1] += 1;
            offsets[e[1] as usize + 1] += 1;
        }
        for i in 0..n {
            offsets[i + 1] += offsets[i];
        }
        let mut cursor: Vec<u32> = offsets[..n].to_vec();
        let mut flat = vec![0u32; edges.len() * 2];
        for e in edges {
            let (a, b) = (e[0] as usize, e[1] as usize);
            flat[cursor[a] as usize] = e[1];
            cursor[a] += 1;
            flat[cursor[b] as usize] = e[0];
            cursor[b] += 1;
        }
        for i in 0..n {
            flat[offsets[i] as usize..offsets[i + 1] as usize].sort_unstable();
        }
        Self { offsets, flat }
    }
}

/// Intra-chain CA–CA contacts closer than `cutoff` (strict `<`), one row
/// per residue. Masked residues get empty rows.
pub fn build_contact_graph(protein: &Protein, mask: &[u8], cutoff: f32) -> ContactGraph {
    build_contact_graph_with_chains(protein, mask, cutoff, true)
}

/// As [`build_contact_graph`]; with `same_chain` false, pairs across chains
/// are linked too.
///
/// Each unordered pair of residues that can lie within `cutoff` is examined
/// once: the cell list's half-shell walk pairs every cell with itself and
/// the 13 cells lexicographically after it. The scan is scalar on purpose;
/// see the Performance section of the README for the measurement.
pub fn build_contact_graph_with_chains(
    protein: &Protein,
    mask: &[u8],
    cutoff: f32,
    same_chain: bool,
) -> ContactGraph {
    let n = protein.n_res;
    if n == 0 || mask.len() != n || cutoff.is_nan() || cutoff <= 0.0 {
        return ContactGraph::from_edges(n, &[]);
    }
    let cutoff2 = cutoff * cutoff;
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

    // Roughly nine contacts per residue at 8 Å.
    let mut edges: Vec<[u32; 2]> = Vec::with_capacity(cells.len() * 5);
    cells.for_each_forward_range(|p, range| {
        let (ax, ay, az) = (cells.xs[p], cells.ys[p], cells.zs[p]);
        let chain = chains[p];
        for q in range {
            if same_chain && chains[q] != chain {
                continue;
            }
            let dx = cells.xs[q] - ax;
            let dy = cells.ys[q] - ay;
            let dz = cells.zs[q] - az;
            if dx * dx + dy * dy + dz * dz < cutoff2 {
                edges.push([cells.idx[p], cells.idx[q]]);
            }
        }
    });
    ContactGraph::from_edges(n, &edges)
}

#[cfg(test)]
#[path = "contact_graph_tests.rs"]
mod csr_tests;
