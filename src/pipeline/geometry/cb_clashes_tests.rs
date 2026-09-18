use super::*;

/// Builds a small protein with 4 residues so that we have a (0, 3) pair
/// separated by 3 residues in sequence — well past the 1-2 bonded
/// exclusion. We then artificially move residue 3's CB to be `d` Å from
/// residue 0's CB.
fn four_residue_protein(d: f32) -> Protein {
    let mut p = Protein::new();
    p.n_res = 4;
    p.aa = vec![0; 4];
    p.chain_id = vec![0; 4];
    p.ca_x = vec![0.0, 10.0, 20.0, 30.0];
    p.ca_y = vec![0.0; 4];
    p.ca_z = vec![0.0; 4];
    p.n_x = vec![-1.0, 9.0, 19.0, 29.0];
    p.n_y = vec![1.0; 4];
    p.n_z = vec![0.0; 4];
    p.c_x = vec![1.0, 11.0, 21.0, 31.0];
    p.c_y = vec![1.0; 4];
    p.c_z = vec![0.0; 4];
    p.o_x = vec![0.0, 10.0, 20.0, 30.0];
    p.o_y = vec![2.0; 4];
    p.o_z = vec![0.0; 4];
    p.plddt = Some(vec![0.0; 4]);
    p.populate_cb();
    let cb0 = [p.cb_x[0], p.cb_y[0], p.cb_z[0]];
    p.cb_x[3] = cb0[0] + d;
    p.cb_y[3] = cb0[1];
    p.cb_z[3] = cb0[2];
    p
}

#[test]
fn far_apart_no_clash() {
    let p = four_residue_protein(5.0);
    let cfg = GeometryConfig::default();
    let report = compute_cb_clashes(&p, &vec![0; p.n_res], &cfg);
    assert_eq!(report.cb_clashes, 0);
}

#[test]
fn close_pair_detected() {
    let p = four_residue_protein(2.0);
    let cfg = GeometryConfig::default();
    let report = compute_cb_clashes(&p, &vec![0; p.n_res], &cfg);
    assert!(
        report.cb_clashes >= 1,
        "expected at least one CB clash, got {}",
        report.cb_clashes
    );
    assert!(report.cb_severe_clashes >= 1);
}

#[test]
fn glycine_skipped() {
    let mut p = four_residue_protein(2.0);
    p.aa = vec![5; 4];
    p.populate_cb();
    let cfg = GeometryConfig::default();
    let report = compute_cb_clashes(&p, &vec![0; p.n_res], &cfg);
    assert_eq!(report.cb_clashes, 0);
}
