//! Cell-sorted point set for neighbour queries.
//!
//! Points are bucketed into cubic cells of side `cell` and stored sorted by
//! cell, so the candidates for a query are 27 contiguous ranges of the
//! `xs`/`ys`/`zs` arrays. A kernel can then load eight consecutive
//! coordinates at a time; the previous hash-grid layout handed it a list of
//! indices that had to be gathered one float at a time, which cost as much
//! as the arithmetic it fed.
//!
//! Within a cell, points keep ascending original index (the sort is a
//! stable counting sort), so a scan that walks the 27 cells in the fixed
//! [`CellList::for_each_neighbor_range`] order visits candidates in exactly
//! the order the old hash grid did. Consumers whose output depends on visit
//! order (adjacency lists, tie-breaking among worst pairs) stay bit-identical.
//!
//! The cell grid is dense over the bounding box of the kept points. Its
//! size is capped at [`MAX_CELLS`]; an input spread over a larger volume
//! gets a proportionally larger cell, which only changes how many
//! candidates a query sees, never the answer.

use std::ops::Range;

/// Upper bound on dense grid cells (64 MB of offsets).
const MAX_CELLS: usize = 1 << 24;

#[derive(Debug, Clone)]
pub struct CellList {
    cell: f32,
    origin: [i32; 3],
    dims: [usize; 3],
    /// `starts[c]..starts[c + 1]` is the sorted range of cell `c`.
    starts: Vec<u32>,
    /// Coordinates in sorted order.
    pub xs: Vec<f32>,
    pub ys: Vec<f32>,
    pub zs: Vec<f32>,
    /// Original index of each sorted point.
    pub idx: Vec<u32>,
}

impl CellList {
    /// Buckets the points `i` with `keep(i)` and finite coordinates. `cell`
    /// must be at least the largest query radius, so that every neighbour
    /// lies in the 3x3x3 block around the query point's cell.
    pub fn build(
        xs: &[f32],
        ys: &[f32],
        zs: &[f32],
        keep: impl Fn(usize) -> bool,
        cell: f32,
    ) -> Self {
        let n = xs.len().min(ys.len()).min(zs.len());
        let kept: Vec<u32> = (0..n)
            .filter(|&i| keep(i) && xs[i].is_finite() && ys[i].is_finite() && zs[i].is_finite())
            .map(|i| i as u32)
            .collect();
        let mut cell = if cell.is_finite() && cell > 0.0 {
            cell
        } else {
            1.0
        };
        if kept.is_empty() {
            return Self {
                cell,
                origin: [0; 3],
                dims: [0; 3],
                starts: vec![0],
                xs: Vec::new(),
                ys: Vec::new(),
                zs: Vec::new(),
                idx: Vec::new(),
            };
        }

        let (mut lo, mut hi) = ([f32::INFINITY; 3], [f32::NEG_INFINITY; 3]);
        for &i in &kept {
            let i = i as usize;
            for (k, v) in [xs[i], ys[i], zs[i]].into_iter().enumerate() {
                lo[k] = lo[k].min(v);
                hi[k] = hi[k].max(v);
            }
        }
        // Grow the cell until the dense grid fits the cap.
        loop {
            let dims = [0, 1, 2].map(|k| cell_dim(lo[k], hi[k], cell));
            if dims[0] * dims[1] * dims[2] <= MAX_CELLS {
                break;
            }
            cell *= 2.0;
        }
        let origin = [0, 1, 2].map(|k| cell_coord(lo[k], cell));
        let dims = [0, 1, 2].map(|k| cell_dim(lo[k], hi[k], cell));
        let n_cells = dims[0] * dims[1] * dims[2];

        let mut cell_of = Vec::with_capacity(kept.len());
        let mut counts = vec![0u32; n_cells + 1];
        for &i in &kept {
            let i = i as usize;
            let c = cell_index(&origin, &dims, cell, xs[i], ys[i], zs[i])
                .expect("kept point lies inside its own bounding box");
            cell_of.push(c as u32);
            counts[c + 1] += 1;
        }
        for c in 0..n_cells {
            counts[c + 1] += counts[c];
        }
        let starts = counts;
        let mut fill: Vec<u32> = starts[..n_cells].to_vec();

        let m = kept.len();
        let mut sx = vec![0.0f32; m];
        let mut sy = vec![0.0f32; m];
        let mut sz = vec![0.0f32; m];
        let mut sidx = vec![0u32; m];
        for (k, &i) in kept.iter().enumerate() {
            let c = cell_of[k] as usize;
            let p = fill[c] as usize;
            fill[c] += 1;
            let i_us = i as usize;
            sx[p] = xs[i_us];
            sy[p] = ys[i_us];
            sz[p] = zs[i_us];
            sidx[p] = i;
        }

        Self {
            cell,
            origin,
            dims,
            starts,
            xs: sx,
            ys: sy,
            zs: sz,
            idx: sidx,
        }
    }

    /// Number of stored points.
    pub fn len(&self) -> usize {
        self.idx.len()
    }

    pub fn is_empty(&self) -> bool {
        self.idx.is_empty()
    }

    /// Side of one cell after any enlargement.
    pub fn cell_size(&self) -> f32 {
        self.cell
    }

    /// Calls `f` with the sorted range of each of the up to nine rods of
    /// three cells (`dz` from -1 to 1) around the cell containing
    /// `(x, y, z)`, in fixed `dx` then `dy` order, each from -1 to 1. Cells
    /// consecutive in `z` are consecutive in memory, so a rod is one range,
    /// and walking the rods in this order visits the 27 cells in the same
    /// order as three nested `dx`, `dy`, `dz` loops would. Empty rods are
    /// skipped.
    #[inline]
    pub fn for_each_neighbor_range(&self, x: f32, y: f32, z: f32, mut f: impl FnMut(Range<usize>)) {
        if self.idx.is_empty() {
            return;
        }
        let cx = cell_coord(x, self.cell) - self.origin[0];
        let cy = cell_coord(y, self.cell) - self.origin[1];
        let cz = cell_coord(z, self.cell) - self.origin[2];
        let [nx, ny, nz] = [
            self.dims[0] as i32,
            self.dims[1] as i32,
            self.dims[2] as i32,
        ];
        let z_lo = (cz - 1).max(0);
        let z_hi = (cz + 1).min(nz - 1);
        if z_lo > z_hi {
            return;
        }
        for dx in -1..=1 {
            let ix = cx + dx;
            if ix < 0 || ix >= nx {
                continue;
            }
            for dy in -1..=1 {
                let iy = cy + dy;
                if iy < 0 || iy >= ny {
                    continue;
                }
                let row = ((ix as usize) * self.dims[1] + iy as usize) * self.dims[2];
                let s = self.starts[row + z_lo as usize] as usize;
                let e = self.starts[row + z_hi as usize + 1] as usize;
                if s < e {
                    f(s..e);
                }
            }
        }
    }
}

impl CellList {
    /// Calls `f(p, d2)` for every stored point in the 27 cells around
    /// `(x, y, z)`, with `d2` its squared distance to the query, in the same
    /// order as [`CellList::for_each_neighbor_range`]. Points farther than
    /// one cell side are included when they share a cell block; the caller
    /// compares `d2` against its own radius.
    #[inline]
    pub fn for_each_candidate(&self, x: f32, y: f32, z: f32, mut f: impl FnMut(usize, f32)) {
        self.for_each_neighbor_range(x, y, z, |range| {
            for p in range {
                let dx = self.xs[p] - x;
                let dy = self.ys[p] - y;
                let dz = self.zs[p] - z;
                f(p, dx * dx + dy * dy + dz * dz);
            }
        });
    }
}

impl CellList {
    /// Visits every unordered pair of stored points that can lie within one
    /// cell side of each other exactly once. For each sorted position `p`,
    /// `f(p, range)` is called with ranges of partner positions, all greater
    /// than `p`: the rest of `p`'s own cell and the next cell along `z`,
    /// then the rods of the cells lexicographically after `p`'s along `y`
    /// and `x` (the 13-cell half shell). A pair of points is a candidate in
    /// exactly one of the two points' calls.
    pub fn for_each_forward_range(&self, mut f: impl FnMut(usize, Range<usize>)) {
        let [nx, ny, nz] = self.dims;
        if self.idx.is_empty() || nz == 0 {
            return;
        }
        let row_of = |ix: usize, iy: usize| (ix * ny + iy) * nz;
        for ix in 0..nx {
            for iy in 0..ny {
                let row = row_of(ix, iy);
                // Rows lexicographically after (ix, iy) within reach.
                let mut rows = [0usize; 4];
                let mut n_rows = 0;
                if iy + 1 < ny {
                    rows[n_rows] = row_of(ix, iy + 1);
                    n_rows += 1;
                }
                if ix + 1 < nx {
                    for jy in iy.saturating_sub(1)..=(iy + 1).min(ny - 1) {
                        rows[n_rows] = row_of(ix + 1, jy);
                        n_rows += 1;
                    }
                }
                for iz in 0..nz {
                    let c = row + iz;
                    let (s, e) = (self.starts[c] as usize, self.starts[c + 1] as usize);
                    if s == e {
                        continue;
                    }
                    let z_lo = iz.saturating_sub(1);
                    let z_hi = (iz + 1).min(nz - 1);
                    // Own cell and the next one along z share one range.
                    let own_end = self.starts[row + z_hi + 1] as usize;
                    let mut rods = [(0usize, 0usize); 4];
                    for (k, &r) in rows[..n_rows].iter().enumerate() {
                        rods[k] = (
                            self.starts[r + z_lo] as usize,
                            self.starts[r + z_hi + 1] as usize,
                        );
                    }
                    for p in s..e {
                        if p + 1 < own_end {
                            f(p, p + 1..own_end);
                        }
                        for &(rs, re) in &rods[..n_rows] {
                            if rs < re {
                                f(p, rs..re);
                            }
                        }
                    }
                }
            }
        }
    }
}

#[inline]
fn cell_coord(v: f32, cell: f32) -> i32 {
    (v / cell).floor() as i32
}

#[inline]
fn cell_dim(lo: f32, hi: f32, cell: f32) -> usize {
    (cell_coord(hi, cell) - cell_coord(lo, cell)) as usize + 1
}

#[inline]
fn cell_index(
    origin: &[i32; 3],
    dims: &[usize; 3],
    cell: f32,
    x: f32,
    y: f32,
    z: f32,
) -> Option<usize> {
    let cx = cell_coord(x, cell) - origin[0];
    let cy = cell_coord(y, cell) - origin[1];
    let cz = cell_coord(z, cell) - origin[2];
    if cx < 0 || cy < 0 || cz < 0 {
        return None;
    }
    let (cx, cy, cz) = (cx as usize, cy as usize, cz as usize);
    if cx >= dims[0] || cy >= dims[1] || cz >= dims[2] {
        return None;
    }
    Some((cx * dims[1] + cy) * dims[2] + cz)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn brute_neighbors(xs: &[f32], ys: &[f32], zs: &[f32], i: usize, r: f32) -> Vec<u32> {
        let mut out = Vec::new();
        for j in 0..xs.len() {
            if j == i || !xs[j].is_finite() {
                continue;
            }
            let d2 = (xs[j] - xs[i]).powi(2) + (ys[j] - ys[i]).powi(2) + (zs[j] - zs[i]).powi(2);
            if d2 < r * r {
                out.push(j as u32);
            }
        }
        out
    }

    fn pseudo_points(n: usize, spread: f32) -> (Vec<f32>, Vec<f32>, Vec<f32>) {
        let mut state = 0x9E37_79B9_7F4A_7C15u64;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f32 / (1u64 << 53) as f32
        };
        let mut xs = Vec::with_capacity(n);
        let mut ys = Vec::with_capacity(n);
        let mut zs = Vec::with_capacity(n);
        for _ in 0..n {
            xs.push(next() * spread - spread / 2.0);
            ys.push(next() * spread - spread / 2.0);
            zs.push(next() * spread - spread / 2.0);
        }
        (xs, ys, zs)
    }

    #[test]
    fn indices_ascend_within_each_cell() {
        let (xs, ys, zs) = pseudo_points(3000, 50.0);
        let list = CellList::build(&xs, &ys, &zs, |_| true, 5.0);
        // Two consecutive sorted points share a cell iff they lie in the
        // same 5 Å cube; within a cube the original index must ascend.
        let cell_of =
            |p: usize| [list.xs[p], list.ys[p], list.zs[p]].map(|v| (v / 5.0).floor() as i32);
        for p in 1..list.len() {
            if cell_of(p) == cell_of(p - 1) {
                assert!(
                    list.idx[p - 1] < list.idx[p],
                    "cell order at sorted position {p}"
                );
            }
        }
    }

    #[test]
    fn every_neighbor_is_found_and_ranges_are_ascending() {
        let (mut xs, ys, zs) = pseudo_points(2000, 60.0);
        xs[17] = f32::NAN;
        let r = 6.0;
        let list = CellList::build(&xs, &ys, &zs, |i| i % 7 != 3, r);
        assert_eq!(
            list.len(),
            (0..2000).filter(|&i| i % 7 != 3 && i != 17).count()
        );
        for i in 0..xs.len() {
            if i % 7 == 3 || i == 17 {
                continue;
            }
            let mut found = Vec::new();
            let mut last_end = 0usize;
            list.for_each_neighbor_range(xs[i], ys[i], zs[i], |range| {
                // Rods come out in ascending memory order, so ranges are
                // disjoint and never revisited.
                assert!(range.start >= last_end, "ranges are disjoint and ascending");
                last_end = range.end;
                for p in range {
                    let j = list.idx[p] as usize;
                    if j == i {
                        continue;
                    }
                    let d2 = (list.xs[p] - xs[i]).powi(2)
                        + (list.ys[p] - ys[i]).powi(2)
                        + (list.zs[p] - zs[i]).powi(2);
                    if d2 < r * r {
                        found.push(j as u32);
                    }
                }
            });
            let mut expected: Vec<u32> = brute_neighbors(&xs, &ys, &zs, i, r)
                .into_iter()
                .filter(|&j| j % 7 != 3)
                .collect();
            expected.sort_unstable();
            found.sort_unstable();
            assert_eq!(found, expected, "point {i}");
        }
    }

    #[test]
    fn half_shell_visits_each_close_pair_exactly_once() {
        let (xs, ys, zs) = pseudo_points(1500, 45.0);
        let r = 7.0;
        let list = CellList::build(&xs, &ys, &zs, |_| true, r);
        let mut seen = std::collections::HashMap::<(u32, u32), u32>::new();
        list.for_each_forward_range(|p, range| {
            assert!(range.start > p);
            for q in range {
                let d2 = (list.xs[q] - list.xs[p]).powi(2)
                    + (list.ys[q] - list.ys[p]).powi(2)
                    + (list.zs[q] - list.zs[p]).powi(2);
                if d2 < r * r {
                    let (a, b) = (list.idx[p].min(list.idx[q]), list.idx[p].max(list.idx[q]));
                    *seen.entry((a, b)).or_insert(0) += 1;
                }
            }
        });
        let mut expected = 0usize;
        for i in 0..xs.len() {
            for j in (i + 1)..xs.len() {
                let d2 =
                    (xs[j] - xs[i]).powi(2) + (ys[j] - ys[i]).powi(2) + (zs[j] - zs[i]).powi(2);
                if d2 < r * r {
                    expected += 1;
                    assert_eq!(seen.get(&(i as u32, j as u32)), Some(&1), "pair {i} {j}");
                }
            }
        }
        assert_eq!(seen.len(), expected);
    }

    #[test]
    fn huge_extent_enlarges_the_cell_instead_of_the_grid() {
        let xs = vec![0.0, 1.0e5, 3.0];
        let ys = vec![0.0, 1.0e5, 4.0];
        let zs = vec![0.0, 1.0e5, 0.0];
        let list = CellList::build(&xs, &ys, &zs, |_| true, 1.0);
        assert!(list.cell_size() > 1.0);
        let mut seen = Vec::new();
        list.for_each_neighbor_range(0.0, 0.0, 0.0, |r| seen.extend(list.idx[r].iter().copied()));
        assert!(seen.contains(&0) && seen.contains(&2));
    }

    #[test]
    fn empty_input() {
        let list = CellList::build(&[], &[], &[], |_| true, 5.0);
        assert!(list.is_empty());
        let mut calls = 0;
        list.for_each_neighbor_range(0.0, 0.0, 0.0, |_| calls += 1);
        assert_eq!(calls, 0);
    }
}
