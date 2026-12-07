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
    p.plddt = Some(vec![100.0; n]);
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
    let cfg = SapConfig {
        max_sap_threshold: 1.0,
        ..Default::default()
    };
    let r = compute_sap_score(&p, &vec![0; p.n_res], &cfg);
    assert!(r.max_sap > 1.0, "expected high SAP, got {}", r.max_sap);
    assert!(!r.passes_thresholds);
}

#[test]
fn arginine_chain_has_zero_sap() {
    let mut p = alanine_chain(20);
    p.aa[..20].fill(14);
    p.populate_cb();
    let r = compute_sap_score(&p, &vec![0; p.n_res], &SapConfig::default());
    assert!(
        r.max_sap.abs() < 1e-3,
        "expected ~0 SAP for Arg, got {}",
        r.max_sap
    );
}

/// Calibration guard: a soluble native enzyme passes, and the same backbone
/// with every residue turned to leucine — an exposed hydrophobic surface,
/// the case SAP exists to catch — fails both gates.
#[test]
fn native_passes_and_all_leucine_surface_fails() {
    let path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("1AKI.pdb");
    let (mut protein, _) = crate::core::load_pdb(path).expect("load");
    let mask = vec![0u8; protein.n_res];
    let cfg = SapConfig::default();

    let native = compute_sap_score(&protein, &mask, &cfg);
    assert!(
        native.passes_thresholds,
        "native: {:?} max {}",
        native.reject_reason, native.max_sap
    );
    assert!(native.max_sap < cfg.max_sap_threshold);

    for aa in protein.aa.iter_mut() {
        *aa = 9; // LEU
    }
    let leu = compute_sap_score(&protein, &mask, &cfg);
    assert!(
        !leu.passes_thresholds,
        "all-Leu should fail, max {}",
        leu.max_sap
    );
    assert!(leu.max_sap > native.max_sap + 0.5);
    assert!(
        leu.sap_high_fraction > 0.3,
        "high fraction {}",
        leu.sap_high_fraction
    );
}
