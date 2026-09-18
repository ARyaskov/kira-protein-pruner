use super::*;

fn extended_chain(n: usize) -> Protein {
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
fn extended_chain_no_loose_core() {
    let p = extended_chain(40);
    let r = compute_loose_core(&p, &vec![0; p.n_res], &LooseCoreConfig::default());
    assert_eq!(r.core_residues, 0);
    assert!(r.passes_thresholds);
}

#[test]
fn local_strain_quiet_when_no_outliers() {
    let n = 30;
    let zeros = vec![false; n];
    let r = compute_local_strain(n, &zeros, &zeros, &zeros, &LocalStrainConfig::default());
    assert_eq!(r.strained_window_count, 0);
    assert!(r.passes_thresholds);
}

#[test]
fn local_strain_detects_overlapping_axes() {
    let n = 10;
    let mut rama = vec![false; n];
    let mut omega = vec![false; n];
    let ca_ca = vec![false; n];
    rama[4] = true;
    omega[5] = true;
    let r = compute_local_strain(
        n,
        &rama,
        &omega,
        &ca_ca,
        &LocalStrainConfig {
            max_flagged_windows: 1,
            ..Default::default()
        },
    );
    assert!(r.strained_window_count >= 2);
    assert!(!r.passes_thresholds);
}

#[test]
fn plddt_reu_conflict_off_by_default() {
    let p = extended_chain(20);
    let r =
        compute_plddt_reu_conflict(&p, Some(50.0), &PlddtReuConflictConfig::default());
    assert!(r.passes_thresholds);
}

#[test]
fn plddt_reu_conflict_triggers_when_enabled() {
    let p = extended_chain(20);
    let cfg = PlddtReuConflictConfig {
        enable: true,
        high_plddt: 80.0,
        max_reu_per_residue: -1.0,
    };
    let r = compute_plddt_reu_conflict(&p, Some(50.0), &cfg);
    assert!(r.conflict);
    assert!(!r.passes_thresholds);
}

#[test]
fn domain_compactness_extended_chain_rejects() {
    let p = extended_chain(100);
    let r =
        compute_domain_compactness(&p, &vec![0; p.n_res], &DomainCompactnessConfig::default());
    assert!(r.worst_domain_ratio > 1.5);
    assert!(!r.passes_thresholds);
}
