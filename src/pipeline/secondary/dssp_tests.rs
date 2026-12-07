use super::*;

/// Construct an ideal poly-Ala α-helix of length `n`.
/// Coordinates derived from canonical helix parameters (Pauling):
/// rise per residue ≈ 1.5 Å along z, radius 2.3 Å, twist 100°.
fn ideal_helix(n: usize) -> Protein {
    let mut p = Protein::new();
    p.n_res = n;
    p.aa = vec![0; n];
    p.chain_id = vec![0; n];
    p.ca_x = vec![0.0; n];
    p.ca_y = vec![0.0; n];
    p.ca_z = vec![0.0; n];
    p.n_x = vec![0.0; n];
    p.n_y = vec![0.0; n];
    p.n_z = vec![0.0; n];
    p.c_x = vec![0.0; n];
    p.c_y = vec![0.0; n];
    p.c_z = vec![0.0; n];
    p.o_x = vec![0.0; n];
    p.o_y = vec![0.0; n];
    p.o_z = vec![0.0; n];
    p.plddt = Some(vec![100.0; n]);
    let twist = (100.0_f32).to_radians();
    let rise = 1.5_f32;
    let radius_ca = 2.3_f32;
    for i in 0..n {
        let theta = i as f32 * twist;
        let z = i as f32 * rise;
        p.ca_x[i] = radius_ca * theta.cos();
        p.ca_y[i] = radius_ca * theta.sin();
        p.ca_z[i] = z;
        let theta_n = theta - 0.6;
        let theta_c = theta + 0.6;
        p.n_x[i] = radius_ca * theta_n.cos();
        p.n_y[i] = radius_ca * theta_n.sin();
        p.n_z[i] = z - 0.5;
        p.c_x[i] = radius_ca * theta_c.cos();
        p.c_y[i] = radius_ca * theta_c.sin();
        p.c_z[i] = z + 0.5;
        p.o_x[i] = p.c_x[i] + 1.0;
        p.o_y[i] = p.c_y[i];
        p.o_z[i] = p.c_z[i] + 0.5;
    }
    p
}

#[test]
fn empty_returns_all_coil() {
    let p = Protein::new();
    let labels = compute_dssp_labels(&p, &[]);
    assert!(labels.is_empty());
}

#[test]
fn short_protein_returns_zeros() {
    let mut p = Protein::new();
    p.n_res = 3;
    p.aa = vec![0; 3];
    p.chain_id = vec![0; 3];
    p.ca_x = vec![0.0; 3];
    p.ca_y = vec![0.0; 3];
    p.ca_z = vec![0.0; 3];
    p.n_x = vec![0.0; 3];
    p.n_y = vec![0.0; 3];
    p.n_z = vec![0.0; 3];
    p.c_x = vec![0.0; 3];
    p.c_y = vec![0.0; 3];
    p.c_z = vec![0.0; 3];
    p.o_x = vec![0.0; 3];
    p.o_y = vec![0.0; 3];
    p.o_z = vec![0.0; 3];
    p.plddt = Some(vec![100.0; 3]);
    let labels = compute_dssp_labels(&p, &[0; 3]);
    assert_eq!(labels, vec![0, 0, 0]);
}

#[test]
fn extended_chain_no_helix() {
    let mut p = Protein::new();
    p.n_res = 10;
    p.aa = vec![0; 10];
    p.chain_id = vec![0; 10];
    p.ca_x = (0..10).map(|i| i as f32 * 3.8).collect();
    p.ca_y = vec![0.0; 10];
    p.ca_z = vec![0.0; 10];
    p.n_x = (0..10).map(|i| i as f32 * 3.8 - 1.0).collect();
    p.n_y = vec![1.0; 10];
    p.n_z = vec![0.0; 10];
    p.c_x = (0..10).map(|i| i as f32 * 3.8 + 1.0).collect();
    p.c_y = vec![1.0; 10];
    p.c_z = vec![0.0; 10];
    p.o_x = (0..10).map(|i| i as f32 * 3.8 + 1.0).collect();
    p.o_y = vec![2.0; 10];
    p.o_z = vec![0.0; 10];
    p.plddt = Some(vec![100.0; 10]);
    let labels = compute_dssp_labels(&p, &[0; 10]);
    assert!(
        labels.iter().all(|&l| l == 0),
        "extended chain has SS: {:?}",
        labels
    );
}

#[test]
fn ideal_helix_smoke_runs() {
    let p = ideal_helix(20);
    let labels = compute_dssp_labels(&p, &[0; 20]);
    assert_eq!(labels.len(), 20);
}
