use crate::core::Protein;
use crate::pipeline::structure_topology::{
    StructureTopologyConfig, contact_map_sanity::compute_contact_map_sanity,
    fold_integrity_graph::compute_fold_integrity, radius_of_gyration::compute_radius_of_gyration,
    secondary_structure_composition::compute_secondary_composition,
    secondary_structure_continuity::compute_secondary_continuity,
};

fn simple_protein(n: usize) -> Protein {
    let mut protein = Protein::new();
    protein.n_res = n;
    protein.chain_id = vec![b'A'; n];
    protein.ca_x = (0..n).map(|i| i as f32 * 3.8).collect();
    protein.ca_y = vec![0.0; n];
    protein.ca_z = vec![0.0; n];
    protein.n_x = protein.ca_x.iter().map(|x| x - 1.3).collect();
    protein.n_y = vec![0.0; n];
    protein.n_z = vec![0.0; n];
    protein.c_x = protein.ca_x.iter().map(|x| x + 1.5).collect();
    protein.c_y = vec![0.0; n];
    protein.c_z = vec![0.0; n];
    protein.o_x = protein.c_x.iter().map(|x| x + 1.0).collect();
    protein.o_y = vec![0.0; n];
    protein.o_z = vec![0.0; n];
    protein.aa = vec![0; n];
    protein
}

#[test]
fn test_secondary_composition_runs() {
    let protein = simple_protein(10);
    let mask = vec![0u8; protein.n_res];
    let cfg = StructureTopologyConfig::default();
    let report = compute_secondary_composition(&protein, &mask, &cfg);
    assert!((report.fraction_alpha + report.fraction_beta + report.fraction_coil) > 0.9);
}

#[test]
fn test_secondary_continuity_runs() {
    let protein = simple_protein(10);
    let mask = vec![0u8; protein.n_res];
    let cfg = StructureTopologyConfig::default();
    let report = compute_secondary_continuity(&protein, &mask, &cfg);
    assert!(report.short_helix_segments <= protein.n_res);
}

#[test]
fn test_rg_runs() {
    let protein = simple_protein(20);
    let mask = vec![0u8; protein.n_res];
    let cfg = StructureTopologyConfig::default();
    let report = compute_radius_of_gyration(&protein, &mask, &cfg);
    assert!(report.rg >= 0.0);
}

#[test]
fn test_contact_map_runs() {
    let protein = simple_protein(20);
    let mask = vec![0u8; protein.n_res];
    let cfg = StructureTopologyConfig::default();
    let report = compute_contact_map_sanity(&protein, &mask, &cfg);
    assert_eq!(report.total_contacts, 37);
}

#[test]
fn test_fold_integrity_runs() {
    let protein = simple_protein(20);
    let mask = vec![0u8; protein.n_res];
    let cfg = StructureTopologyConfig::default();
    let report = compute_fold_integrity(&protein, &mask, &cfg);
    // Sequential edges are excluded, so odd and even indices form separate components.
    assert_eq!(report.component_count, 2);
    assert_eq!(report.largest_component_fraction, 0.5);
}
