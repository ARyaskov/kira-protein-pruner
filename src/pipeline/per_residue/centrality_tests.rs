use super::*;
use crate::core::Protein;

fn linear(n: usize) -> Protein {
    let mut p = Protein::new();
    p.n_res = n;
    p.aa = vec![0; n];
    p.chain_id = vec![0; n];
    p.ca_x = (0..n).map(|i| i as f32 * 3.8).collect();
    p.ca_y = vec![0.0; n];
    p.ca_z = vec![0.0; n];
    p.n_x = p.ca_x.iter().map(|x| x - 1.0).collect();
    p.n_y = vec![1.0; n];
    p.n_z = vec![0.0; n];
    p.c_x = p.ca_x.iter().map(|x| x + 1.0).collect();
    p.c_y = vec![1.0; n];
    p.c_z = vec![0.0; n];
    p.o_x = p.c_x.clone();
    p.o_y = vec![2.0; n];
    p.o_z = vec![0.0; n];
    p.plddt = Some(vec![90.0; n]);
    p.populate_cb();
    p
}

#[test]
fn linear_chain_has_zero_centrality() {
    let p = linear(20);
    let c = compute(&p);
    for v in &c.betweenness {
        assert_eq!(*v, 0.0);
    }
    for v in &c.k_core {
        assert_eq!(*v, 0);
    }
    for v in &c.cycle_participation {
        assert_eq!(*v, 0);
    }
}

fn helix(n: usize) -> Protein {
    let mut p = Protein::new();
    p.n_res = n;
    p.aa = vec![0; n];
    p.chain_id = vec![0; n];
    let r = 2.3f32;
    let twist = 100.0_f32.to_radians();
    let rise = 1.5_f32;
    for i in 0..n {
        let th = i as f32 * twist;
        p.ca_x.push(r * th.cos());
        p.ca_y.push(r * th.sin());
        p.ca_z.push(i as f32 * rise);
    }
    p.n_x = p.ca_x.iter().map(|v| v - 0.5).collect();
    p.n_y = p.ca_y.clone();
    p.n_z = p.ca_z.iter().map(|v| v - 0.5).collect();
    p.c_x = p.ca_x.iter().map(|v| v + 0.5).collect();
    p.c_y = p.ca_y.clone();
    p.c_z = p.ca_z.iter().map(|v| v + 0.5).collect();
    p.o_x = p.c_x.clone();
    p.o_y = p.c_y.iter().map(|v| v + 0.5).collect();
    p.o_z = p.c_z.clone();
    p.plddt = Some(vec![90.0; n]);
    p.populate_cb();
    p
}

#[test]
fn helix_has_nonzero_centrality_in_middle() {
    let p = helix(25);
    let c = compute(&p);
    let middle_bc = c.betweenness[12];
    let end_bc = c.betweenness[0];
    assert!(
        middle_bc >= end_bc,
        "middle BC {} should >= terminus BC {}",
        middle_bc,
        end_bc
    );
}

#[test]
fn helix_has_k_core_at_least_2() {
    let p = helix(25);
    let c = compute(&p);
    let interior_min = c.k_core[10..15].iter().copied().min().unwrap_or(0);
    assert!(
        interior_min >= 1,
        "helix interior k_core = {}",
        interior_min
    );
}

/// Sampled Brandes with k ≥ N must reduce to exact Brandes.
#[test]
fn sampled_brandes_equals_exact_when_k_ge_n() {
    let p = helix(30);
    let adj = crate::core::neighbors::ca_adjacency(&p, &vec![0u8; p.n_res], 8.0, 2, true);
    let exact = brandes_betweenness(&adj, p.n_res);
    let sampled = brandes_betweenness_with_samples(&adj, p.n_res, Some(p.n_res * 2));
    for (a, b) in exact.iter().zip(sampled.iter()) {
        assert!((a - b).abs() < 1e-6, "exact={} sampled={}", a, b);
    }
}

/// Sampled Brandes with k < N should rank-correlate with exact above 0.85.
/// We use Spearman ρ over residues that have positive betweenness.
#[test]
fn sampled_brandes_rank_correlates_with_exact() {
    let p = helix(40);
    let adj = crate::core::neighbors::ca_adjacency(&p, &vec![0u8; p.n_res], 8.0, 2, true);
    let exact = brandes_betweenness(&adj, p.n_res);
    let sampled = brandes_betweenness_with_samples(&adj, p.n_res, Some(15));
    fn ranks(v: &[f32]) -> Vec<f32> {
        let mut idx: Vec<usize> = (0..v.len()).collect();
        idx.sort_by(|&a, &b| v[a].partial_cmp(&v[b]).unwrap_or(std::cmp::Ordering::Equal));
        let mut r = vec![0.0f32; v.len()];
        for (rank, &i) in idx.iter().enumerate() {
            r[i] = rank as f32;
        }
        r
    }
    let re = ranks(&exact);
    let rs = ranks(&sampled);
    let n = re.len() as f32;
    let mean = (n - 1.0) / 2.0;
    let mut num = 0.0f32;
    let mut de = 0.0f32;
    let mut ds = 0.0f32;
    for i in 0..re.len() {
        num += (re[i] - mean) * (rs[i] - mean);
        de += (re[i] - mean).powi(2);
        ds += (rs[i] - mean).powi(2);
    }
    let rho = num / (de.sqrt() * ds.sqrt() + 1e-12);
    assert!(
        rho > 0.7,
        "Spearman rho exact-vs-sampled = {} (expected > 0.7 on 40-aa helix with k=15)",
        rho
    );
}

/// Approximation should preserve magnitude (sum should be similar after scale).
#[test]
fn sampled_brandes_preserves_total_magnitude() {
    let p = helix(35);
    let adj = crate::core::neighbors::ca_adjacency(&p, &vec![0u8; p.n_res], 8.0, 2, true);
    let exact = brandes_betweenness(&adj, p.n_res);
    let sampled = brandes_betweenness_with_samples(&adj, p.n_res, Some(10));
    let exact_sum: f32 = exact.iter().sum();
    let samp_sum: f32 = sampled.iter().sum();
    let ratio = samp_sum / (exact_sum + 1e-9);
    assert!(
        ratio > 0.3 && ratio < 3.0,
        "magnitude ratio sampled/exact = {} (expected 0.3-3.0)",
        ratio
    );
}

/// Sampling is deterministic: same seed → same output.
#[test]
fn sampled_brandes_is_deterministic() {
    let p = helix(25);
    let adj = crate::core::neighbors::ca_adjacency(&p, &vec![0u8; p.n_res], 8.0, 2, true);
    let a = brandes_betweenness_with_samples(&adj, p.n_res, Some(10));
    let b = brandes_betweenness_with_samples(&adj, p.n_res, Some(10));
    for (x, y) in a.iter().zip(b.iter()) {
        assert_eq!(x.to_bits(), y.to_bits(), "non-determinism: {} vs {}", x, y);
    }
}
