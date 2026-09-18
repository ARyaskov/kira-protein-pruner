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
    p.plddt = Some(vec![0.0]);

    p.populate_cb();

    let cbx = p.cb_x[0];
    let cby = p.cb_y[0];
    let cbz = p.cb_z[0];
    let d_ca = (cbx * cbx + cby * cby + cbz * cbz).sqrt();
    // The construction is a linear combination of the bond vectors, so the
    // CA–CB length tracks the input N–CA and C–CA lengths; on this fixture
    // (C–CA = 1.537 Å) it comes out at 1.55 Å. Real structures are checked
    // separately at 0.18 Å RMSD against deposited CB atoms.
    assert!(
        (1.50..1.58).contains(&d_ca),
        "CB-CA distance was {d_ca}, expected ≈ 1.53 Å"
    );
    assert!(cbz.abs() > 0.5, "CB z={cbz} but should be out of plane");

    // The angle is what the old constants got wrong (100° instead of 110°),
    // so it is asserted explicitly here as well.
    let n = [-1.458f32, 0.0, 0.0];
    let cos = (n[0] * cbx + n[1] * cby + n[2] * cbz) / (1.458 * d_ca);
    let angle = cos.clamp(-1.0, 1.0).acos().to_degrees();
    assert!(
        (108.0..113.0).contains(&angle),
        "N–CA–CB was {angle:.1}°, expected ≈ 110.5°"
    );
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
    p.plddt = Some(vec![0.0]);
    p.populate_cb();
    assert!(p.cb_x[0].is_nan());
}
