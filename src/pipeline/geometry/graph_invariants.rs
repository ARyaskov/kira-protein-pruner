//! Whole-protein graph invariants for the discovery pipeline.
//!
//! All metrics are computed on the intra-chain CA-CA 8 Å graph
//! (sequence separation > 2) for now. They are scalars per protein.
//!
//! Reported metrics:
//!   * `node_count`           — number of residues (any chain).
//!   * `edge_count`           — contact-graph edge count.
//!   * `component_count`      — number of weakly-connected components.
//!   * `cycle_rank`           — `E − V + C` (first Betti number).
//!   * `cycle_density`        — `cycle_rank / V` (cycles per residue).
//!   * `max_k_core`           — largest k for which a non-empty k-core exists.
//!   * `max_k_core_size`      — number of residues in that k-core.
//!   * `core_subgraph_density`— edges inside the core subgraph divided by
//!                               max possible `C(n_core, 2)`. 0 = empty,
//!                               1 = complete subgraph.
//!   * `algebraic_connectivity`— Fiedler value (λ₂) of the normalised
//!                               Laplacian. Higher = harder to fragment.
//!                               Estimated by power iteration with
//!                               deflation; bounded to [0, 2].
//!   * `redundancy_index`     — a single composite scalar combining
//!                               cycle density + k-core depth + algebraic
//!                               connectivity (all normalised). Higher means
//!                               more topologically redundant.
//!
//! Designed to be cheap on miniproteins (<100 aa). Algorithms are O(V+E)
//! or O(E·iter) — fine for our typical 22-edge graphs.

use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::per_residue::centrality;

#[derive(Debug, Serialize, Clone, Default)]
pub struct GraphInvariantsReport {
    pub node_count: usize,
    pub edge_count: usize,
    pub component_count: usize,
    pub cycle_rank: i64,
    pub cycle_density: f32,
    pub max_k_core: u32,
    pub max_k_core_size: usize,
    pub core_subgraph_density: f32,
    pub algebraic_connectivity: f32,
    pub redundancy_index: f32,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct GraphInvariantsConfig {
    pub enable: bool,
    /// Neighbour-count threshold used to define "core" residues for the
    /// core_subgraph_density metric.
    pub core_neighbor_threshold: usize,
    /// Iterations for the Lanczos/power-iteration estimate of λ₂.
    pub algebraic_iterations: usize,
}

impl Default for GraphInvariantsConfig {
    fn default() -> Self {
        Self {
            enable: true,
            core_neighbor_threshold: 18,
            algebraic_iterations: 50,
        }
    }
}

pub fn compute(
    protein: &Protein,
    cfg: &GraphInvariantsConfig,
) -> GraphInvariantsReport {
    let n = protein.n_res;
    if !cfg.enable || n < 3 {
        return GraphInvariantsReport::default();
    }

    let adj = build_adjacency(protein, 8.0, 2);
    let mut edges: Vec<(u32, u32)> = Vec::new();
    for (v, nbrs) in adj.iter().enumerate() {
        let vu = v as u32;
        for &w in nbrs {
            if vu < w {
                edges.push((vu, w));
            }
        }
    }
    let edge_count = edges.len();

    let component_count = count_components(&adj);
    let cycle_rank = edge_count as i64 - n as i64 + component_count as i64;
    let cycle_density = if n > 0 { cycle_rank as f32 / n as f32 } else { 0.0 };

    let kc = centrality::compute(protein).k_core;
    let max_k = kc.iter().copied().max().unwrap_or(0);
    let max_k_size = kc.iter().filter(|&&k| k == max_k).count();

    let mut is_core = vec![false; n];
    let neighbours_10 = neighbours_10a(protein);
    for i in 0..n {
        if neighbours_10[i] >= cfg.core_neighbor_threshold as u32 {
            is_core[i] = true;
        }
    }
    let n_core = is_core.iter().filter(|&&b| b).count();
    let mut core_edges = 0usize;
    for &(a, b) in &edges {
        if is_core[a as usize] && is_core[b as usize] {
            core_edges += 1;
        }
    }
    let core_density = if n_core >= 2 {
        let max_possible = (n_core * (n_core - 1) / 2) as f32;
        core_edges as f32 / max_possible
    } else {
        0.0
    };

    let lambda2 = estimate_algebraic_connectivity(&adj, cfg.algebraic_iterations);

    let r1 = (cycle_density / 5.0).clamp(0.0, 1.0);
    let r2 = (max_k as f32 / 10.0).clamp(0.0, 1.0);
    let r3 = (lambda2 / 2.0).clamp(0.0, 1.0);
    let redundancy_index = (r1 + r2 + r3) / 3.0;

    GraphInvariantsReport {
        node_count: n,
        edge_count,
        component_count,
        cycle_rank,
        cycle_density,
        max_k_core: max_k,
        max_k_core_size: max_k_size,
        core_subgraph_density: core_density,
        algebraic_connectivity: lambda2,
        redundancy_index,
    }
}


fn build_adjacency(protein: &Protein, cutoff: f32, seq_gate: usize) -> Vec<Vec<u32>> {
    let n = protein.n_res;
    let mut adj: Vec<Vec<u32>> = vec![Vec::new(); n];
    let cutoff2 = cutoff * cutoff;
    for i in 0..n {
        let ix = protein.ca_x[i];
        let iy = protein.ca_y[i];
        let iz = protein.ca_z[i];
        let chain_i = protein.chain_id[i];
        for j in (i + 1)..n {
            if protein.chain_id[j] != chain_i {
                continue;
            }
            if j - i <= seq_gate {
                continue;
            }
            let dx = protein.ca_x[j] - ix;
            let dy = protein.ca_y[j] - iy;
            let dz = protein.ca_z[j] - iz;
            if dx * dx + dy * dy + dz * dz <= cutoff2 {
                adj[i].push(j as u32);
                adj[j].push(i as u32);
            }
        }
    }
    adj
}

fn count_components(adj: &[Vec<u32>]) -> usize {
    let n = adj.len();
    let mut visited = vec![false; n];
    let mut comps = 0usize;
    for start in 0..n {
        if visited[start] {
            continue;
        }
        comps += 1;
        let mut stack = vec![start as u32];
        visited[start] = true;
        while let Some(v) = stack.pop() {
            for &w in &adj[v as usize] {
                if !visited[w as usize] {
                    visited[w as usize] = true;
                    stack.push(w);
                }
            }
        }
    }
    comps
}

fn neighbours_10a(protein: &Protein) -> Vec<u32> {
    let n = protein.n_res;
    let r2 = 10.0f32 * 10.0;
    let mut out = vec![0u32; n];
    for i in 0..n {
        let ix = protein.ca_x[i];
        let iy = protein.ca_y[i];
        let iz = protein.ca_z[i];
        let chain_i = protein.chain_id[i];
        for j in 0..n {
            if j == i || protein.chain_id[j] != chain_i {
                continue;
            }
            let dx = protein.ca_x[j] - ix;
            let dy = protein.ca_y[j] - iy;
            let dz = protein.ca_z[j] - iz;
            if dx * dx + dy * dy + dz * dz <= r2 {
                out[i] += 1;
            }
        }
    }
    out
}

/// Power iteration on the *symmetric* normalised Laplacian
///   L_sym = I − D^(−1/2) A D^(−1/2)
/// with deflation against the constant eigenvector (which has λ = 0 on the
/// normalised Laplacian for a connected component scaled by √d).
/// Returns the second smallest eigenvalue, i.e. λ₂ ≈ algebraic
/// connectivity for the normalised Laplacian (bounded in [0, 2]).
///
/// For disconnected graphs λ₂ = 0 by definition; we return 0.
fn estimate_algebraic_connectivity(adj: &[Vec<u32>], iters: usize) -> f32 {
    let n = adj.len();
    if n < 2 {
        return 0.0;
    }
    let comps = count_components(adj);
    if comps > 1 {
        return 0.0;
    }
    let mut deg = vec![0.0f64; n];
    for v in 0..n {
        deg[v] = adj[v].len() as f64;
    }
    if deg.iter().any(|&d| d == 0.0) {
        return 0.0;
    }
    let inv_sqrt_d: Vec<f64> = deg.iter().map(|d| 1.0 / d.sqrt()).collect();
    let mut u0 = vec![0.0f64; n];
    let mut s = 0.0f64;
    for v in 0..n {
        u0[v] = deg[v].sqrt();
        s += u0[v] * u0[v];
    }
    let norm = s.sqrt();
    if norm == 0.0 {
        return 0.0;
    }
    for v in &mut u0 {
        *v /= norm;
    }

    let mut x = vec![0.0f64; n];
    for v in 0..n {
        x[v] = ((v as f64 + 1.0) * 1.7).sin();
    }
    deflate(&mut x, &u0);
    let norm_x = (x.iter().map(|v| v * v).sum::<f64>()).sqrt();
    if norm_x == 0.0 {
        return 0.0;
    }
    for v in &mut x {
        *v /= norm_x;
    }
    let mut mu = 0.0f64;
    for _ in 0..iters {
        let mut y = vec![0.0f64; n];
        for v in 0..n {
            for &w in &adj[v] {
                y[v] += inv_sqrt_d[v] * inv_sqrt_d[w as usize] * x[w as usize];
            }
        }
        deflate(&mut y, &u0);
        let ny = (y.iter().map(|v| v * v).sum::<f64>()).sqrt();
        if ny == 0.0 {
            return 0.0;
        }
        for v in &mut y {
            *v /= ny;
        }
        let mut new_mu = 0.0f64;
        for v in 0..n {
            let mut z = 0.0f64;
            for &w in &adj[v] {
                z += inv_sqrt_d[v] * inv_sqrt_d[w as usize] * y[w as usize];
            }
            new_mu += y[v] * z;
        }
        mu = new_mu;
        x = y;
    }
    let lambda2 = (1.0 - mu).max(0.0) as f32;
    lambda2.min(2.0)
}

fn deflate(x: &mut [f64], u: &[f64]) {
    let dot: f64 = x.iter().zip(u.iter()).map(|(a, b)| a * b).sum();
    for (a, b) in x.iter_mut().zip(u.iter()) {
        *a -= dot * *b;
    }
}

#[cfg(test)]
#[path = "graph_invariants_tests.rs"]
mod tests;
