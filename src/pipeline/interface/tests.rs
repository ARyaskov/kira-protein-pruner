use crate::core::Protein;
use crate::pipeline::interface::{
    InterfaceConfig, buried_polar_interface::compute_buried_polar_interface,
    interface_area::compute_interface_area,
    interface_contact_density::compute_interface_contact_density,
    interface_energy_surrogate::compute_interface_energy,
    shape_complementarity::compute_shape_complementarity,
};

fn simple_two_chain_protein(dist: f32) -> Protein {
    let mut protein = Protein::new();
    protein.n_res = 2;
    protein.ca_x = vec![0.0, dist];
    protein.ca_y = vec![0.0, 0.0];
    protein.ca_z = vec![0.0, 0.0];
    protein.n_x = vec![0.0, dist];
    protein.n_y = vec![0.0, 0.0];
    protein.n_z = vec![0.0, 0.0];
    protein.c_x = vec![0.0, dist];
    protein.c_y = vec![0.0, 0.0];
    protein.c_z = vec![0.0, 0.0];
    protein.o_x = vec![0.0, dist];
    protein.o_y = vec![0.0, 0.0];
    protein.o_z = vec![0.0, 0.0];
    protein.aa = vec![0, 0];
    protein.chain_id = vec![b'A', b'B'];
    protein
}

#[test]
fn interface_filters_basic() {
    let protein = simple_two_chain_protein(4.0);
    let mask = vec![0u8, 0u8];
    let cfg = InterfaceConfig {
        enable_interface_stage: true,
        min_interface_area: 0.0,
        min_contact_density: 0.0,
        min_shape_score: 0.0,
        min_energy_score: -999.0,
        ..Default::default()
    };

    let area = compute_interface_area(&protein, &mask, &cfg);
    assert!(area.interface_area > 0.0);

    let contact = compute_interface_contact_density(&protein, &mask, &cfg, Some(&area));
    assert!(contact.contact_density > 0.0);

    let buried = compute_buried_polar_interface(&protein, &mask, &cfg);
    assert_eq!(buried.unsatisfied_buried_polar_count, 0);

    let shape = compute_shape_complementarity(&protein, &mask, &cfg);
    assert!(shape.shape_score >= 0.0);

    let energy = compute_interface_energy(&cfg, Some(&contact), Some(&shape), Some(&buried));
    assert!(energy.interface_energy_score.is_finite());
}
