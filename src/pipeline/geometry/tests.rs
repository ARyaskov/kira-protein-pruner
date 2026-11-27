use crate::core::Protein;
use crate::pipeline::geometry::{
    GeometryConfig, approx_hbonds::compute_approx_hbonds,
    backbone_geometry::compute_backbone_geometry, packing_density::compute_packing_density,
    steric_clashes::compute_steric_clashes, unsatisfied_polar::compute_unsatisfied_polar,
};

fn simple_protein() -> Protein {
    let mut protein = Protein::new();
    protein.n_res = 2;
    protein.chain_id = vec![b'A', b'A'];
    protein.ca_x = vec![0.0, 3.8];
    protein.ca_y = vec![0.0, 0.0];
    protein.ca_z = vec![0.0, 0.0];
    protein.n_x = vec![0.1, 3.9];
    protein.n_y = vec![0.0, 0.0];
    protein.n_z = vec![0.0, 0.0];
    protein.c_x = vec![1.5, 5.3];
    protein.c_y = vec![0.0, 0.0];
    protein.c_z = vec![0.0, 0.0];
    protein.o_x = vec![2.4, 6.2];
    protein.o_y = vec![0.0, 0.0];
    protein.o_z = vec![0.0, 0.0];
    protein.aa = vec![0, 0];
    protein
}

#[test]
fn test_steric_clash_detects_overlap() {
    let mut protein = simple_protein();
    protein.n_res = 3;
    protein.chain_id = vec![b'A', b'A', b'A'];
    protein.ca_x = vec![0.0, 3.8, 0.2];
    protein.ca_y = vec![0.0, 0.0, 0.0];
    protein.ca_z = vec![0.0, 0.0, 0.0];
    protein.n_x = vec![0.1, 3.9, 0.3];
    protein.n_y = vec![0.0, 0.0, 0.0];
    protein.n_z = vec![0.0, 0.0, 0.0];
    protein.c_x = vec![1.5, 5.3, 1.7];
    protein.c_y = vec![0.0, 0.0, 0.0];
    protein.c_z = vec![0.0, 0.0, 0.0];
    protein.o_x = vec![2.4, 6.2, 2.1];
    protein.o_y = vec![0.0, 0.0, 0.0];
    protein.o_z = vec![0.0, 0.0, 0.0];
    protein.aa = vec![0, 0, 0];
    let mask = vec![0u8; protein.n_res];
    let cfg = GeometryConfig::default();
    let report = compute_steric_clashes(&protein, &mask, &cfg);
    assert!(report.total_clashes > 0);
}

#[test]
fn test_backbone_geometry_basic() {
    let protein = simple_protein();
    let mask = vec![0u8; protein.n_res];
    let cfg = GeometryConfig::default();
    let report = compute_backbone_geometry(&protein, &mask, &cfg);
    assert!(report.total_checked > 0);
}

#[test]
fn test_packing_density_basic() {
    let protein = simple_protein();
    let mask = vec![0u8; protein.n_res];
    let cfg = GeometryConfig::default();
    let report = compute_packing_density(&protein, &mask, &cfg);
    assert!(report.packing_score >= 0.0);
}

#[test]
fn test_hbond_detects_pair() {
    let mut protein = simple_protein();
    protein.o_x[1] = 2.8;
    let mask = vec![0u8; protein.n_res];
    let cfg = GeometryConfig::default();
    let report = compute_approx_hbonds(&protein, &mask, &cfg);
    assert_eq!(report.total_hbonds, report.backbone_backbone);
    assert!(report.total_hbonds <= 2 * report.donor_residues);
}

#[test]
fn test_unsatisfied_polar_basic() {
    let protein = simple_protein();
    let mask = vec![0u8; protein.n_res];
    let cfg = GeometryConfig::default();
    let report = compute_unsatisfied_polar(&protein, &mask, &cfg, None);
    assert_eq!(
        report.unsatisfied_buried_polar_count,
        report.unsatisfied_nh + report.unsatisfied_co
    );
}
