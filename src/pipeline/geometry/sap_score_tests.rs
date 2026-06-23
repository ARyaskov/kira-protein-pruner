use super::*;

fn alanine_chain(n: usize) -> Protein {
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
    p.plddt = vec![100.0; n];
    p.populate_cb();
    p
}

#[test]
fn extended_alanine_has_modest_sap() {
    let p = alanine_chain(20);
    let r = compute_sap_score(&p, &vec![0; p.n_res], &SapConfig::default());
    assert!(
        r.max_sap < 4.0,
        "expected SAP on exposed Ala chain to stay below 4, got {}",
        r.max_sap
    );
}

#[test]
fn hydrophobic_burst_rejects() {
    let mut p = alanine_chain(12);
    for k in 0..12 {
        p.aa[k] = 4;
        p.ca_x[k] = (k as f32) * 1.5;
    }
    p.populate_cb();
    let mut cfg = SapConfig::default();
    cfg.max_sap_threshold = 1.0;
    let r = compute_sap_score(&p, &vec![0; p.n_res], &cfg);
    assert!(r.max_sap > 1.0, "expected high SAP, got {}", r.max_sap);
    assert!(!r.passes_thresholds);
}

#[test]
fn arginine_chain_has_zero_sap() {
    let mut p = alanine_chain(20);
    for k in 0..20 {
        p.aa[k] = 14;
    }
    p.populate_cb();
    let r = compute_sap_score(&p, &vec![0; p.n_res], &SapConfig::default());
    assert!(r.max_sap.abs() < 1e-3, "expected ~0 SAP for Arg, got {}", r.max_sap);
}
