//! Topological fragility under Gaussian coordinate noise.
//!
//! For each protein, generate `K` perturbed copies of its CA trace by adding
//! independent Gaussian noise (σ ∈ {0.25, 0.5, 1.0} Å by default) to each
//! coordinate, then recompute:
//!   * The intra-chain CA-CA contact graph (edges within 8 Å, sequence
//!     separation > 2).
//!   * The set of "core" residues (`neighbor_count_10a ≥ 18`).
//!   * The set of hydrophobic surface residues and their largest connected
//!     component size.
//!
//! Comparing each perturbed replica against the unperturbed reference yields:
//!   * `mean_jaccard_distance` — 1 − |E ∩ E'| / |E ∪ E'| over edges.
//!   * `mean_core_set_jaccard` — same on core-residue sets.
//!   * `hydro_patch_size_drift` — mean absolute difference of largest
//!     hydrophobic surface component size.
//!
//! A *stable* native protein survives σ ≤ 0.5 Å noise with Jaccard distance
//! ≤ ~0.05 — most of its contact graph is preserved. A *fragile* design
//! (over-fitted AlphaFold output, edge-of-foldability scaffold) loses
//! contacts much faster.
//!
//! This is the cheap analogue of persistent-homology fragility analysis and
//! captures near-isometry instabilities without an external TDA library.
//!
//! The RNG is the splitmix64 → xoshiro256** chain seeded from a single
//! 64-bit `seed`. Same seed ⇒ bit-identical results.

use rayon::prelude::*;
use serde::Serialize;

use crate::core::Protein;
use crate::core::cell_list::CellList;

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct TopoFragilityConfig {
    pub enable: bool,
    /// Noise σ values (Å). Empty defaults to {0.25, 0.5, 1.0}.
    pub sigmas: Vec<f32>,
    /// Number of perturbed replicas per σ.
    pub replicas: usize,
    /// PRNG seed; deterministic results for the same seed + sigmas + replicas.
    pub seed: u64,
    /// CA-CA contact cutoff (Å).
    pub contact_cutoff: f32,
    /// Sequence-separation gate: only |i-j| > seq_gate counted as contacts.
    pub seq_gate: usize,
    /// Threshold (neighbours in 10 Å) for the "core" set.
    pub core_neighbor_threshold: usize,
    /// Reject if any σ has mean Jaccard distance above this.
    pub max_mean_jaccard: f32,
}

impl Default for TopoFragilityConfig {
    fn default() -> Self {
        Self {
            enable: false,
            sigmas: vec![0.25, 0.5, 1.0],
            replicas: 32,
            seed: 0xC0FFEE_u64,
            contact_cutoff: 8.0,
            seq_gate: 2,
            core_neighbor_threshold: 18,
            max_mean_jaccard: 0.30,
        }
    }
}

#[derive(Debug, Serialize, Clone, Default)]
pub struct FragilityPerSigma {
    pub sigma: f32,
    pub mean_jaccard_edges: f32,
    pub max_jaccard_edges: f32,
    pub mean_jaccard_core_set: f32,
    pub mean_largest_hydro_patch_drift: f32,
    pub mean_core_residue_drift: f32,
    /// Fraction of baseline edges that survive perturbation
    /// (`|E ∩ E'| / |E|`).
    pub mean_edge_preserved_fraction: f32,
    /// Fraction of baseline edges that disappear after perturbation
    /// (`|E \ E'| / |E|`).
    pub mean_edge_lost_fraction: f32,
    /// Fraction of perturbed edges that did NOT exist in the baseline
    /// (`|E' \ E| / |E'|`) — new edges spawned by the noise.
    pub mean_edge_gained_fraction: f32,
    /// Mean ratio of perturbed `algebraic_connectivity` to baseline.
    /// 1.0 = preserved; < 1.0 = degraded; > 1.0 = increased (rare).
    pub mean_alg_conn_ratio: f32,
    /// Number of replicas that survived without parse panic.
    pub replicas_ok: usize,
}

#[derive(Debug, Serialize, Clone, Default)]
pub struct TopoFragilityReport {
    pub baseline_edges: usize,
    pub baseline_core_residues: usize,
    pub baseline_largest_hydro_patch: usize,
    pub baseline_alg_connectivity: f32,
    pub per_sigma: Vec<FragilityPerSigma>,
    /// Targeted-edge-removal: connectivity drop when the top-k highest-
    /// betweenness edges are removed (no coordinate noise). k = 5 % of total
    /// edges, minimum 1.
    pub targeted_removal_alg_conn_ratio: f32,
    pub targeted_removal_largest_component_ratio: f32,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

/// Run the fragility analysis. Returns a `TopoFragilityReport`.
pub fn compute_topo_fragility(protein: &Protein, cfg: &TopoFragilityConfig) -> TopoFragilityReport {
    if !cfg.enable || protein.n_res == 0 {
        return TopoFragilityReport::default();
    }
    let sigmas: Vec<f32> = if cfg.sigmas.is_empty() {
        vec![0.25, 0.5, 1.0]
    } else {
        cfg.sigmas.clone()
    };

    let baseline_edges = contact_edges(protein, cfg.contact_cutoff, cfg.seq_gate);
    let baseline_counts = same_chain_counts_10a(protein);
    let baseline_core = core_residue_set(&baseline_counts, cfg.core_neighbor_threshold);
    let baseline_hydro =
        largest_hydrophobic_surface_patch(protein, &baseline_counts, cfg.core_neighbor_threshold);
    let baseline_alg_conn = quick_alg_connectivity(&baseline_edges, protein.n_res);

    // Seeds are drawn in the original order (sigma-major, replica-minor)
    // before anything runs in parallel, so a seed still maps to the same
    // replica and the results are bit-identical to the serial version.
    let mut rng = SplitMix64::new(cfg.seed);
    let seeds: Vec<Vec<u64>> = sigmas
        .iter()
        .map(|_| (0..cfg.replicas).map(|_| rng.next()).collect())
        .collect();

    let mut per_sigma = Vec::with_capacity(sigmas.len());
    let mut worst_mean_jaccard = 0.0f32;

    for (sigma_idx, &sigma) in sigmas.iter().enumerate() {
        // Each replica is independent; the per-replica numbers are
        // reduced afterwards in replica order, which keeps the f32 sums
        // exactly as a serial loop would produce them.
        let replicas: Vec<ReplicaOutcome> = seeds[sigma_idx]
            .par_iter()
            .map(|&seed| {
                let mut perturbed = protein.clone();
                jitter_ca(&mut perturbed, sigma, seed);
                let edges_p = contact_edges(&perturbed, cfg.contact_cutoff, cfg.seq_gate);
                let counts_p = same_chain_counts_10a(&perturbed);
                let core_p = core_residue_set(&counts_p, cfg.core_neighbor_threshold);
                let hydro_p = largest_hydrophobic_surface_patch(
                    &perturbed,
                    &counts_p,
                    cfg.core_neighbor_threshold,
                );
                let preserved = baseline_edges.intersection(&edges_p).count();
                let alg_ratio = if baseline_alg_conn > 1e-6 {
                    Some(quick_alg_connectivity(&edges_p, perturbed.n_res) / baseline_alg_conn)
                } else {
                    None
                };
                ReplicaOutcome {
                    j_edges: jaccard_distance(&baseline_edges, &edges_p),
                    j_core: jaccard_distance_uset(&baseline_core, &core_p),
                    edges_len: edges_p.len(),
                    core_len: core_p.len(),
                    hydro: hydro_p,
                    preserved,
                    alg_ratio,
                }
            })
            .collect();

        let mut sum_j_edges = 0.0f32;
        let mut max_j_edges = 0.0f32;
        let mut sum_j_core = 0.0f32;
        let mut sum_hydro_drift = 0.0f32;
        let mut sum_core_drift = 0.0f32;
        let mut sum_preserved = 0.0f32;
        let mut sum_lost = 0.0f32;
        let mut sum_gained = 0.0f32;
        let mut sum_alg_ratio = 0.0f32;
        let mut alg_count = 0usize;
        let mut ok = 0usize;
        for r in &replicas {
            let lost = baseline_edges.len() - r.preserved;
            let gained = r.edges_len - r.preserved;
            let preserved_frac = if baseline_edges.is_empty() {
                0.0
            } else {
                r.preserved as f32 / baseline_edges.len() as f32
            };
            let lost_frac = if baseline_edges.is_empty() {
                0.0
            } else {
                lost as f32 / baseline_edges.len() as f32
            };
            let gained_frac = if r.edges_len == 0 {
                0.0
            } else {
                gained as f32 / r.edges_len as f32
            };
            sum_j_edges += r.j_edges;
            if r.j_edges > max_j_edges {
                max_j_edges = r.j_edges;
            }
            sum_j_core += r.j_core;
            sum_hydro_drift += (r.hydro as f32 - baseline_hydro as f32).abs();
            sum_core_drift += (r.core_len as f32 - baseline_core.len() as f32).abs();
            sum_preserved += preserved_frac;
            sum_lost += lost_frac;
            sum_gained += gained_frac;
            if let Some(ratio) = r.alg_ratio {
                sum_alg_ratio += ratio;
                alg_count += 1;
            }
            ok += 1;
        }
        let n = ok.max(1) as f32;
        let mean_j_edges = sum_j_edges / n;
        if mean_j_edges > worst_mean_jaccard {
            worst_mean_jaccard = mean_j_edges;
        }
        let mean_alg_ratio = if alg_count > 0 {
            sum_alg_ratio / alg_count as f32
        } else {
            1.0
        };
        per_sigma.push(FragilityPerSigma {
            sigma,
            mean_jaccard_edges: mean_j_edges,
            max_jaccard_edges: max_j_edges,
            mean_jaccard_core_set: sum_j_core / n,
            mean_largest_hydro_patch_drift: sum_hydro_drift / n,
            mean_core_residue_drift: sum_core_drift / n,
            mean_edge_preserved_fraction: sum_preserved / n,
            mean_edge_lost_fraction: sum_lost / n,
            mean_edge_gained_fraction: sum_gained / n,
            mean_alg_conn_ratio: mean_alg_ratio,
            replicas_ok: ok,
        });
    }

    let (target_alg_ratio, target_lcc_ratio) =
        targeted_edge_removal(&baseline_edges, protein.n_res, baseline_alg_conn, 0.05);

    let mut passes = true;
    let mut reject_reason = None;
    if worst_mean_jaccard > cfg.max_mean_jaccard {
        passes = false;
        reject_reason = Some(format!(
            "topo_fragility:jaccard_above_{:.2}_at_some_sigma",
            cfg.max_mean_jaccard
        ));
    }

    TopoFragilityReport {
        baseline_edges: baseline_edges.len(),
        baseline_core_residues: baseline_core.len(),
        baseline_largest_hydro_patch: baseline_hydro,
        baseline_alg_connectivity: baseline_alg_conn,
        per_sigma,
        targeted_removal_alg_conn_ratio: target_alg_ratio,
        targeted_removal_largest_component_ratio: target_lcc_ratio,
        passes_thresholds: passes,
        reject_reason,
    }
}

/// Quickly estimate λ₂ from an edge set on `n` nodes.
/// Builds adjacency, runs the existing graph_invariants estimator.
fn quick_alg_connectivity(edges: &rustc_hash::FxHashSet<u64>, n: usize) -> f32 {
    if n < 2 || edges.is_empty() {
        return 0.0;
    }
    let mut adj: Vec<Vec<u32>> = vec![Vec::new(); n];
    for &k in edges {
        let hi = (k & 0xFFFF_FFFF) as u32;
        let lo = (k >> 32) as u32;
        if (hi as usize) < n && (lo as usize) < n {
            adj[lo as usize].push(hi);
            adj[hi as usize].push(lo);
        }
    }
    estimate_alg_conn_inline(&adj, 30)
}

fn estimate_alg_conn_inline(adj: &[Vec<u32>], iters: usize) -> f32 {
    let n = adj.len();
    if n < 2 {
        return 0.0;
    }
    let mut visited = vec![false; n];
    let mut comps = 0usize;
    for start in 0..n {
        if visited[start] {
            continue;
        }
        comps += 1;
        let mut stack = vec![start];
        visited[start] = true;
        while let Some(v) = stack.pop() {
            for &w in &adj[v] {
                if !visited[w as usize] {
                    visited[w as usize] = true;
                    stack.push(w as usize);
                }
            }
        }
        if comps > 1 {
            return 0.0;
        }
    }
    let mut deg = vec![0.0f64; n];
    for v in 0..n {
        deg[v] = adj[v].len() as f64;
    }
    if deg.contains(&0.0) {
        return 0.0;
    }
    let inv_sqrt_d: Vec<f64> = deg.iter().map(|d| 1.0 / d.sqrt()).collect();
    let s = deg.iter().sum::<f64>().sqrt();
    let u0: Vec<f64> = deg.iter().map(|d| d.sqrt() / s).collect();
    let mut x = vec![0.0f64; n];
    for (v, value) in x.iter_mut().enumerate() {
        *value = ((v as f64 + 1.0) * 1.7).sin();
    }
    deflate_local(&mut x, &u0);
    let nx = (x.iter().map(|v| v * v).sum::<f64>()).sqrt();
    if nx == 0.0 {
        return 0.0;
    }
    for v in &mut x {
        *v /= nx;
    }
    let mut mu = 0.0f64;
    for _ in 0..iters {
        let mut y = vec![0.0f64; n];
        for v in 0..n {
            for &w in &adj[v] {
                y[v] += inv_sqrt_d[v] * inv_sqrt_d[w as usize] * x[w as usize];
            }
        }
        deflate_local(&mut y, &u0);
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

fn deflate_local(x: &mut [f64], u: &[f64]) {
    let dot: f64 = x.iter().zip(u.iter()).map(|(a, b)| a * b).sum();
    for (a, b) in x.iter_mut().zip(u.iter()) {
        *a -= dot * *b;
    }
}

/// Targeted edge removal: rank edges by sum of endpoint degrees, remove the
/// top `frac` percent, then measure (a) λ₂ ratio, (b) largest component
/// size ratio.
fn targeted_edge_removal(
    baseline: &rustc_hash::FxHashSet<u64>,
    n_res: usize,
    baseline_alg: f32,
    frac: f32,
) -> (f32, f32) {
    if baseline.is_empty() {
        return (1.0, 1.0);
    }
    let mut adj: Vec<Vec<u32>> = vec![Vec::new(); n_res];
    let mut edge_list: Vec<u64> = baseline.iter().copied().collect();
    for &k in &edge_list {
        let hi = (k & 0xFFFF_FFFF) as u32;
        let lo = (k >> 32) as u32;
        adj[lo as usize].push(hi);
        adj[hi as usize].push(lo);
    }
    let mut scored: Vec<(u32, u64)> = edge_list
        .drain(..)
        .map(|k| {
            let hi = (k & 0xFFFF_FFFF) as usize;
            let lo = (k >> 32) as usize;
            ((adj[lo].len() + adj[hi].len()) as u32, k)
        })
        .collect();
    scored.sort_by_key(|a| std::cmp::Reverse(a.0));
    let n_remove = ((baseline.len() as f32 * frac).ceil() as usize).max(1);
    let removed: rustc_hash::FxHashSet<u64> =
        scored.iter().take(n_remove).map(|(_, k)| *k).collect();
    let mut remaining = baseline.clone();
    for k in &removed {
        remaining.remove(k);
    }
    let new_alg = quick_alg_connectivity(&remaining, n_res);
    let alg_ratio = if baseline_alg > 1e-6 {
        new_alg / baseline_alg
    } else {
        1.0
    };

    let mut adj2: Vec<Vec<u32>> = vec![Vec::new(); n_res];
    for &k in &remaining {
        let hi = (k & 0xFFFF_FFFF) as u32;
        let lo = (k >> 32) as u32;
        adj2[lo as usize].push(hi);
        adj2[hi as usize].push(lo);
    }
    let mut visited = vec![false; n_res];
    let mut largest_new = 0usize;
    for start in 0..n_res {
        if visited[start] || adj2[start].is_empty() {
            continue;
        }
        let mut stack = vec![start];
        visited[start] = true;
        let mut size = 0usize;
        while let Some(v) = stack.pop() {
            size += 1;
            for &w in &adj2[v] {
                if !visited[w as usize] {
                    visited[w as usize] = true;
                    stack.push(w as usize);
                }
            }
        }
        if size > largest_new {
            largest_new = size;
        }
    }
    let mut adj3: Vec<Vec<u32>> = vec![Vec::new(); n_res];
    for &k in baseline {
        let hi = (k & 0xFFFF_FFFF) as u32;
        let lo = (k >> 32) as u32;
        adj3[lo as usize].push(hi);
        adj3[hi as usize].push(lo);
    }
    let mut visited = vec![false; n_res];
    let mut largest_old = 0usize;
    for start in 0..n_res {
        if visited[start] || adj3[start].is_empty() {
            continue;
        }
        let mut stack = vec![start];
        visited[start] = true;
        let mut size = 0usize;
        while let Some(v) = stack.pop() {
            size += 1;
            for &w in &adj3[v] {
                if !visited[w as usize] {
                    visited[w as usize] = true;
                    stack.push(w as usize);
                }
            }
        }
        if size > largest_old {
            largest_old = size;
        }
    }
    let lcc_ratio = if largest_old > 0 {
        largest_new as f32 / largest_old as f32
    } else {
        1.0
    };
    (alg_ratio, lcc_ratio)
}

/// Encode an undirected edge (i, j) with i < j into a single u64 (assumes
/// residue index fits in 32 bits, which is always true for our domain).
#[inline]
fn edge_key(i: usize, j: usize) -> u64 {
    let (lo, hi) = if i < j { (i, j) } else { (j, i) };
    ((lo as u64) << 32) | (hi as u64 & 0xFFFF_FFFF)
}

/// What one perturbed replica contributes to the per-sigma means.
struct ReplicaOutcome {
    j_edges: f32,
    j_core: f32,
    edges_len: usize,
    core_len: usize,
    hydro: usize,
    preserved: usize,
    alg_ratio: Option<f32>,
}

/// Intra-chain CA–CA contacts within `cutoff` (inclusive) and more than
/// `seq_gate` apart in sequence, as packed `(lo, hi)` keys. Half-shell walk
/// over the cell list: each pair is tested once.
fn contact_edges(protein: &Protein, cutoff: f32, seq_gate: usize) -> rustc_hash::FxHashSet<u64> {
    let mut out: rustc_hash::FxHashSet<u64> = rustc_hash::FxHashSet::default();
    if cutoff.is_nan() || cutoff <= 0.0 {
        return out;
    }
    let r2 = cutoff * cutoff;
    let cells = CellList::build(
        &protein.ca_x,
        &protein.ca_y,
        &protein.ca_z,
        |_| true,
        cutoff,
    );
    let chains: Vec<u8> = cells
        .idx
        .iter()
        .map(|&i| protein.chain_id[i as usize])
        .collect();
    out.reserve(cells.len() * 5);
    cells.for_each_forward_range(|p, range| {
        let (ax, ay, az) = (cells.xs[p], cells.ys[p], cells.zs[p]);
        let ip = cells.idx[p] as usize;
        for q in range {
            let iq = cells.idx[q] as usize;
            if chains[q] != chains[p] || ip.abs_diff(iq) <= seq_gate {
                continue;
            }
            let dx = cells.xs[q] - ax;
            let dy = cells.ys[q] - ay;
            let dz = cells.zs[q] - az;
            if dx * dx + dy * dy + dz * dz <= r2 {
                out.insert(edge_key(ip, iq));
            }
        }
    });
    out
}

/// Same-chain CA neighbours within 10 Å of each residue, self excluded.
/// Both the core set and the surface proxy read this one count.
fn same_chain_counts_10a(protein: &Protein) -> Vec<u32> {
    let mask = vec![0u8; protein.n_res];
    crate::core::neighbors::ca_neighbor_counts(protein, &mask, 10.0, true)
}

fn core_residue_set(counts: &[u32], threshold: usize) -> rustc_hash::FxHashSet<u32> {
    counts
        .iter()
        .enumerate()
        .filter(|&(_, &c)| c as usize >= threshold)
        .map(|(i, _)| i as u32)
        .collect()
}

/// Largest connected component of hydrophobic SURFACE residues using
/// CA-CA 8 Å edges. Surface = neighbour_count_10a ≤ threshold/2 (we use
/// `threshold` here as the *upper bound* for "definitely-core"; surface is
/// half of that). For our purposes "≤ 10" is a robust surface proxy.
fn largest_hydrophobic_surface_patch(
    protein: &Protein,
    counts: &[u32],
    core_threshold: usize,
) -> usize {
    let n = protein.n_res;
    if n == 0 {
        return 0;
    }
    let surface_threshold = (core_threshold / 2).max(1);
    let is_surf_hydro: Vec<bool> = (0..n)
        .map(|i| is_hydrophobic(protein.aa[i]) && counts[i] as usize <= surface_threshold)
        .collect();
    const PATCH_CUTOFF: f32 = 8.0;
    let cutoff2 = PATCH_CUTOFF * PATCH_CUTOFF;
    let cells = CellList::build(
        &protein.ca_x,
        &protein.ca_y,
        &protein.ca_z,
        |i| is_surf_hydro[i],
        PATCH_CUTOFF,
    );
    let mut visited = vec![false; n];
    let mut largest = 0usize;
    for start in 0..n {
        if visited[start] || !is_surf_hydro[start] {
            continue;
        }
        let mut stack = vec![start];
        visited[start] = true;
        let mut size = 0usize;
        while let Some(i) = stack.pop() {
            size += 1;
            cells.for_each_candidate(
                protein.ca_x[i],
                protein.ca_y[i],
                protein.ca_z[i],
                |p, d2| {
                    let j = cells.idx[p] as usize;
                    if !visited[j] && protein.chain_id[j] == protein.chain_id[i] && d2 <= cutoff2 {
                        visited[j] = true;
                        stack.push(j);
                    }
                },
            );
        }
        if size > largest {
            largest = size;
        }
    }
    largest
}

#[inline]
fn is_hydrophobic(aa: u8) -> bool {
    matches!(aa, 0 | 4 | 7 | 9 | 10 | 17 | 18 | 19)
}

fn jaccard_distance(a: &rustc_hash::FxHashSet<u64>, b: &rustc_hash::FxHashSet<u64>) -> f32 {
    let inter = a.intersection(b).count();
    let union = a.len() + b.len() - inter;
    if union == 0 {
        return 0.0;
    }
    1.0 - inter as f32 / union as f32
}

fn jaccard_distance_uset(a: &rustc_hash::FxHashSet<u32>, b: &rustc_hash::FxHashSet<u32>) -> f32 {
    let inter = a.intersection(b).count();
    let union = a.len() + b.len() - inter;
    if union == 0 {
        return 0.0;
    }
    1.0 - inter as f32 / union as f32
}

/// In-place Gaussian jitter of CA coordinates with σ Å per axis.
/// Determined entirely by `seed`. Other backbone atoms (N, C, O) are
/// jittered with the same per-residue displacement vector so that
/// peptide bond geometry is approximately preserved (rigid-body shift of
/// the residue centre). This is intentional: we want to perturb the
/// chain in space, not break the residue's internal geometry.
fn jitter_ca(protein: &mut Protein, sigma: f32, seed: u64) {
    let mut rng = Xoshiro256StarStar::new(seed);
    let n = protein.n_res;
    for i in 0..n {
        let (gx, gy) = box_muller(&mut rng, sigma);
        let (gz, _) = box_muller(&mut rng, sigma);
        protein.ca_x[i] += gx;
        protein.ca_y[i] += gy;
        protein.ca_z[i] += gz;
        if !protein.n_x[i].is_nan() {
            protein.n_x[i] += gx;
            protein.n_y[i] += gy;
            protein.n_z[i] += gz;
        }
        if !protein.c_x[i].is_nan() {
            protein.c_x[i] += gx;
            protein.c_y[i] += gy;
            protein.c_z[i] += gz;
        }
        if !protein.o_x[i].is_nan() {
            protein.o_x[i] += gx;
            protein.o_y[i] += gy;
            protein.o_z[i] += gz;
        }
    }
}

struct SplitMix64(u64);
impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self(seed)
    }
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
}

struct Xoshiro256StarStar([u64; 4]);
impl Xoshiro256StarStar {
    fn new(seed: u64) -> Self {
        let mut sm = SplitMix64::new(seed);
        Self([sm.next(), sm.next(), sm.next(), sm.next()])
    }
    fn next(&mut self) -> u64 {
        let result = self.0[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = self.0[1] << 17;
        self.0[2] ^= self.0[0];
        self.0[3] ^= self.0[1];
        self.0[1] ^= self.0[2];
        self.0[0] ^= self.0[3];
        self.0[2] ^= t;
        self.0[3] = self.0[3].rotate_left(45);
        result
    }
    fn next_u01(&mut self) -> f32 {
        let raw = self.0[0] ^ self.next();
        ((raw >> 40) as f32) * (1.0 / (1u64 << 24) as f32)
    }
}

/// Box-Muller transform: two independent N(0, σ²) samples from two
/// uniform [0,1) samples.
fn box_muller(rng: &mut Xoshiro256StarStar, sigma: f32) -> (f32, f32) {
    let mut u1 = rng.next_u01();
    if u1 < 1e-10 {
        u1 = 1e-10;
    }
    let u2 = rng.next_u01();
    let r = (-2.0 * u1.ln()).sqrt();
    let theta = 2.0 * std::f32::consts::PI * u2;
    (sigma * r * theta.cos(), sigma * r * theta.sin())
}

#[cfg(test)]
#[path = "topo_fragility_tests.rs"]
mod tests;
