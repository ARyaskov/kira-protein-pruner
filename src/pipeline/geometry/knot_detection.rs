//! Knot detection in the CA-trace via the Koniaris–Muthukumar simplification.
//!
//! The KMT algorithm iteratively removes triangles `(i-1, i, i+1)` from the
//! polyline whenever the segment `(i-1, i+1)` does not intersect any other
//! segment of the chain. The chain is reduced to its topological essence:
//!   * A trivial knot reduces to a single straight segment.
//!   * A non-trivial knot retains ≥ 4 points after maximal reduction.
//!
//! Real knotted proteins exist (UCH-L1, MJ0366, ~1 % of PDB), but in the
//! context of post-AlphaFold/Rosetta filtering for *de novo* designs a
//! detected knot is almost always an artefact. We surface the result so the
//! caller can either reject or special-case known knotted targets.
//!
//! Reference: Koniaris & Muthukumar 1991, Sułkowska et al. 2012 (KnotProt).
//!
//! Complexity: each removal is O(n) (segment-segment checks). Worst case
//! O(n²); for typical proteins (N < 1000) this is < 1 ms.

use serde::Serialize;

use crate::core::Protein;

#[derive(Debug, Serialize, Clone, Default)]
pub struct KnotReport {
    /// Number of CA atoms remaining after KMT simplification (per chain).
    /// Larger means a more entangled chain. Reported per chain.
    pub residues_after_simplification: Vec<usize>,
    /// True if any chain retains > `min_knotted_residues` points after KMT.
    pub knot_detected: bool,
    /// Chain index (in chain order) with the largest post-simplification trace.
    pub worst_chain: Option<usize>,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct KnotConfig {
    pub enable: bool,
    /// Minimum residues a chain must have to attempt KMT (very short chains
    /// cannot form knots and would just waste cycles).
    pub min_chain_length: usize,
    /// After full KMT reduction, a chain is "knotted" if more than this many
    /// CA atoms remain. The trivial closed/open polygon reduces to ≤ 3.
    /// We use 4 by default to be slightly conservative against numerical
    /// near-misses.
    pub min_knotted_residues: usize,
}

impl Default for KnotConfig {
    fn default() -> Self {
        Self {
            enable: true,
            min_chain_length: 30,
            min_knotted_residues: 4,
        }
    }
}

pub fn compute_knot(protein: &Protein, mask: &[u8], cfg: &KnotConfig) -> KnotReport {
    let mut report = KnotReport::default();
    if !cfg.enable {
        report.passes_thresholds = true;
        return report;
    }
    let chains = collect_chain_ranges(protein, mask);
    let mut worst_chain: Option<usize> = None;
    let mut worst_len = 0usize;
    for (chain_idx, range) in chains.iter().enumerate() {
        if range.len() < cfg.min_chain_length {
            report.residues_after_simplification.push(range.len());
            continue;
        }
        let points: Vec<[f32; 3]> = range
            .iter()
            .map(|&i| [protein.ca_x[i], protein.ca_y[i], protein.ca_z[i]])
            .collect();
        let remaining = kmt_simplify(&points);
        report.residues_after_simplification.push(remaining);
        if remaining > worst_len {
            worst_len = remaining;
            worst_chain = Some(chain_idx);
        }
    }

    if worst_len > cfg.min_knotted_residues {
        report.knot_detected = true;
        report.worst_chain = worst_chain;
        report.passes_thresholds = false;
        report.reject_reason = Some("knot:non_trivial".to_string());
    } else {
        report.passes_thresholds = true;
    }
    report
}

fn collect_chain_ranges(protein: &Protein, mask: &[u8]) -> Vec<Vec<usize>> {
    let n = protein.n_res;
    let mut chains: Vec<Vec<usize>> = Vec::new();
    let mut current: Vec<usize> = Vec::new();
    let mut current_chain: Option<u8> = None;
    for i in 0..n {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        if protein.ca_x[i].is_nan() {
            continue;
        }
        match current_chain {
            Some(c) if c == protein.chain_id[i] => {
                current.push(i);
            }
            _ => {
                if !current.is_empty() {
                    chains.push(std::mem::take(&mut current));
                }
                current_chain = Some(protein.chain_id[i]);
                current.push(i);
            }
        }
    }
    if !current.is_empty() {
        chains.push(current);
    }
    chains
}

/// Iteratively remove triangle `(P[i-1], P[i], P[i+1])` from the polyline
/// whenever the chord `(P[i-1], P[i+1])` does not intersect any other
/// segment. Repeat until no removal happens. Returns the number of remaining
/// points.
fn kmt_simplify(points: &[[f32; 3]]) -> usize {
    if points.len() < 4 {
        return points.len();
    }
    let mut p: Vec<[f32; 3]> = points.to_vec();
    loop {
        let mut removed_any = false;
        let mut i = 1usize;
        while i + 1 < p.len() {
            if can_remove_triangle(&p, i) {
                p.remove(i);
                removed_any = true;
                if i > 1 {
                    i -= 1;
                }
            } else {
                i += 1;
            }
        }
        if !removed_any {
            break;
        }
    }
    p.len()
}

/// Check whether the triangle `(P[i-1], P[i], P[i+1])` can be replaced by the
/// chord `(P[i-1], P[i+1])` without intersecting any other segment of the
/// polyline. Uses a fast triangle-segment intersection (Möller–Trumbore).
fn can_remove_triangle(p: &[[f32; 3]], i: usize) -> bool {
    let n = p.len();
    if i == 0 || i + 1 >= n {
        return false;
    }
    let a = p[i - 1];
    let b = p[i];
    let c = p[i + 1];
    for k in 0..n - 1 {
        if k + 1 >= i - 0 && k <= i + 1 {
            if k >= i.saturating_sub(2) && k <= i + 1 {
                continue;
            }
        }
        let s0 = p[k];
        let s1 = p[k + 1];
        if segment_intersects_triangle(s0, s1, a, b, c) {
            return false;
        }
    }
    true
}

/// Möller–Trumbore segment–triangle intersection test in 3D.
fn segment_intersects_triangle(
    s0: [f32; 3],
    s1: [f32; 3],
    a: [f32; 3],
    b: [f32; 3],
    c: [f32; 3],
) -> bool {
    const EPS: f32 = 1e-6;
    let dir = sub(s1, s0);
    let e1 = sub(b, a);
    let e2 = sub(c, a);
    let h = cross(dir, e2);
    let aa = dot(e1, h);
    if aa.abs() < EPS {
        return false;
    }
    let f = 1.0 / aa;
    let s = sub(s0, a);
    let u = f * dot(s, h);
    if !(0.0..=1.0).contains(&u) {
        return false;
    }
    let q = cross(s, e1);
    let v = f * dot(dir, q);
    if v < 0.0 || u + v > 1.0 {
        return false;
    }
    let t = f * dot(e2, q);
    (EPS..=1.0 - EPS).contains(&t)
}

#[inline]
fn sub(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
fn dot(a: [f32; 3], b: [f32; 3]) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn cross(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[cfg(test)]
#[path = "knot_detection_tests.rs"]
mod tests;
