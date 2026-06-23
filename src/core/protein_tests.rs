use super::*;

#[test]
fn chain_label_bijective() {
    assert_eq!(Protein::chain_label(0), "A");
    assert_eq!(Protein::chain_label(25), "Z");
    assert_eq!(Protein::chain_label(26), "AA");
    assert_eq!(Protein::chain_label(27), "AB");
    assert_eq!(Protein::chain_label(51), "AZ");
    assert_eq!(Protein::chain_label(52), "BA");
    assert_eq!(Protein::chain_label(255), "IV");
}

#[test]
fn populate_cb_alanine_geometry() {
    let mut p = Protein::new();
    p.n_res = 1;
    p.aa = vec![0];
    p.chain_id = vec![0];
    p.n_x = vec![-1.458];
    p.n_y = vec![0.0];
    p.n_z = vec![0.0];
    p.ca_x = vec![0.0];
    p.ca_y = vec![0.0];
    p.ca_z = vec![0.0];
    p.c_x = vec![0.529];
    p.c_y = vec![1.443];
    p.c_z = vec![0.0];
    p.o_x = vec![0.0];
    p.o_y = vec![0.0];
    p.o_z = vec![0.0];
    p.plddt = vec![0.0];

    p.populate_cb();

    let cbx = p.cb_x[0];
    let cby = p.cb_y[0];
    let cbz = p.cb_z[0];
    let d_ca = (cbx * cbx + cby * cby + cbz * cbz).sqrt();
    assert!(
        (d_ca - 1.521).abs() < 0.02,
        "CB-CA distance was {d_ca}, expected ~1.521 Å"
    );
    assert!(cbz.abs() > 0.5, "CB z={cbz} but should be out of plane");
}

#[test]
fn populate_cb_glycine_is_nan() {
    let mut p = Protein::new();
    p.n_res = 1;
    p.aa = vec![5];
    p.chain_id = vec![0];
    p.n_x = vec![-1.458];
    p.n_y = vec![0.0];
    p.n_z = vec![0.0];
    p.ca_x = vec![0.0];
    p.ca_y = vec![0.0];
    p.ca_z = vec![0.0];
    p.c_x = vec![0.529];
    p.c_y = vec![1.443];
    p.c_z = vec![0.0];
    p.o_x = vec![0.0];
    p.o_y = vec![0.0];
    p.o_z = vec![0.0];
    p.plddt = vec![0.0];
    p.populate_cb();
    assert!(p.cb_x[0].is_nan());
}
