use super::*;

fn helix(n: usize) -> Protein {
    let mut p = Protein::new();
    p.n_res = n;
    p.aa = vec![0; n];
    p.chain_id = vec![0; n];
    let radius_ca = 2.3_f32;
    let twist = 100.0_f32.to_radians();
    let rise = 1.5_f32;
    for i in 0..n {
        let theta = i as f32 * twist;
        p.ca_x.push(radius_ca * theta.cos());
        p.ca_y.push(radius_ca * theta.sin());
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
fn disabled_returns_default() {
    let p = helix(20);
    let cfg = TopoFragilityConfig::default();
    let r = compute_topo_fragility(&p, &cfg);
    assert_eq!(r.baseline_edges, 0);
    assert!(r.per_sigma.is_empty());
}

#[test]
fn small_noise_stable_helix() {
    let p = helix(30);
    let cfg = TopoFragilityConfig {
        enable: true,
        sigmas: vec![0.25],
        replicas: 16,
        ..TopoFragilityConfig::default()
    };
    let r = compute_topo_fragility(&p, &cfg);
    assert!(
        r.baseline_edges > 0,
        "helix should have contacts, got {}",
        r.baseline_edges
    );
    assert_eq!(r.per_sigma.len(), 1);
    let s = &r.per_sigma[0];
    assert!(
        s.mean_jaccard_edges < 0.5,
        "helix should be stable to 0.25 Å noise, got jaccard {}",
        s.mean_jaccard_edges
    );
}

#[test]
fn large_noise_destroys_topology() {
    let p = helix(30);
    let cfg = TopoFragilityConfig {
        enable: true,
        sigmas: vec![5.0],
        replicas: 16,
        ..TopoFragilityConfig::default()
    };
    let r = compute_topo_fragility(&p, &cfg);
    let s = &r.per_sigma[0];
    assert!(
        s.mean_jaccard_edges > 0.3,
        "5 Å noise should be highly destructive, jaccard {}",
        s.mean_jaccard_edges
    );
}

#[test]
fn reject_when_jaccard_above_threshold() {
    let p = helix(30);
    let cfg = TopoFragilityConfig {
        enable: true,
        sigmas: vec![5.0],
        replicas: 8,
        max_mean_jaccard: 0.1,
        ..TopoFragilityConfig::default()
    };
    let r = compute_topo_fragility(&p, &cfg);
    assert!(!r.passes_thresholds);
    assert!(r.reject_reason.is_some());
}

#[test]
fn deterministic_seed() {
    let p = helix(20);
    let cfg = TopoFragilityConfig {
        enable: true,
        sigmas: vec![0.5],
        replicas: 8,
        seed: 12345,
        ..TopoFragilityConfig::default()
    };
    let r1 = compute_topo_fragility(&p, &cfg);
    let r2 = compute_topo_fragility(&p, &cfg);
    assert_eq!(
        r1.per_sigma[0].mean_jaccard_edges,
        r2.per_sigma[0].mean_jaccard_edges
    );
}
