use super::*;

/// The embedded blob has the exact size the layout promises.
#[test]
fn packed_table_has_six_dense_grids() {
    assert_eq!(PACKED.len(), 6 * BINS * BINS * 2);
    // The peak of every grid decodes to 1.0 and something in each grid is
    // populated.
    for class in [
        RamaClass::General,
        RamaClass::Gly,
        RamaClass::CisPro,
        RamaClass::TransPro,
        RamaClass::PrePro,
        RamaClass::IleVal,
    ] {
        let mut max = 0.0f32;
        for i in 0..BINS {
            for j in 0..BINS {
                max = max.max(cell(class, i, j));
            }
        }
        assert!((max - 1.0).abs() < 1e-3, "{:?} peak {max}", class);
    }
}

#[test]
fn canonical_conformations_are_favored() {
    // Right-handed α-helix, β-sheet, polyproline II.
    assert_eq!(classify(-63.0, -43.0, RamaClass::General), Zone::Favored);
    assert_eq!(classify(-120.0, 130.0, RamaClass::General), Zone::Favored);
    assert_eq!(classify(-75.0, 145.0, RamaClass::General), Zone::Favored);
    // Left-handed α is favored for glycine and only allowed-ish for others.
    assert_eq!(classify(60.0, 45.0, RamaClass::Gly), Zone::Favored);
    assert_ne!(classify(60.0, 45.0, RamaClass::IleVal), Zone::Favored);
    // Proline φ is pinned near −65 by the ring.
    assert_eq!(classify(-65.0, -30.0, RamaClass::TransPro), Zone::Favored);
    assert_eq!(classify(-65.0, 145.0, RamaClass::TransPro), Zone::Favored);
    assert_eq!(classify(-180.0, 0.0, RamaClass::TransPro), Zone::Outlier);
}

#[test]
fn the_middle_of_the_plot_is_forbidden_for_everything_but_glycine() {
    // φ = 0 is sterically impossible for any residue with a Cβ.
    for class in [
        RamaClass::General,
        RamaClass::TransPro,
        RamaClass::PrePro,
        RamaClass::IleVal,
    ] {
        assert_eq!(classify(0.0, 0.0, class), Zone::Outlier, "{:?}", class);
    }
}

/// Contour values are percentiles: for the general class about 16 % of the
/// plane is favored and about 30 % is allowed-or-better. These figures are
/// the well-known areas of the MolProbity general-case plot.
#[test]
fn general_plot_areas_match_molprobity() {
    let mut favored = 0usize;
    let mut allowed = 0usize;
    for i in 0..BINS {
        for j in 0..BINS {
            match zone_for_value(cell(RamaClass::General, i, j), RamaClass::General) {
                Zone::Favored => favored += 1,
                Zone::Allowed => allowed += 1,
                Zone::Outlier => {}
            }
        }
    }
    let total = (BINS * BINS) as f32;
    let f = favored as f32 / total;
    let a = (favored + allowed) as f32 / total;
    assert!((0.13..0.20).contains(&f), "favored area {f:.3}");
    assert!((0.30..0.45).contains(&a), "allowed-or-better area {a:.3}");
}

/// Interpolation must be continuous across the wrap at ±180° and must hit
/// the bin centre exactly.
#[test]
fn interpolation_wraps_and_is_exact_at_centres() {
    let at = |phi: f32, psi: f32| contour_value(phi, psi, RamaClass::General);
    // Bin centre: interpolation weights are 0, so the value is the cell.
    assert!((at(-63.0, -43.0) - cell(RamaClass::General, 58, 68)).abs() < 1e-6);
    // Wrap: 179.999 and -179.999 are the same point.
    assert!((at(179.999, 100.0) - at(-179.999, 100.0)).abs() < 1e-3);
    assert!((at(-100.0, 179.999) - at(-100.0, -179.999)).abs() < 1e-3);
    // Between two centres the value lies between the two cells.
    let lo = cell(RamaClass::General, 58, 68);
    let hi = cell(RamaClass::General, 59, 68);
    let mid = at(-62.0, -43.0);
    assert!(mid >= lo.min(hi) - 1e-6 && mid <= lo.max(hi) + 1e-6);
}

#[test]
fn residue_class_follows_ramalyze_precedence() {
    const GLY: u8 = 5;
    const PRO: u8 = 12;
    const ILE: u8 = 7;
    const VAL: u8 = 17;
    const ALA: u8 = 0;
    assert_eq!(class_for(GLY, Some(PRO), None), RamaClass::Gly);
    assert_eq!(class_for(PRO, Some(PRO), Some(178.0)), RamaClass::TransPro);
    assert_eq!(class_for(PRO, Some(PRO), Some(5.0)), RamaClass::CisPro);
    assert_eq!(class_for(PRO, Some(ALA), None), RamaClass::TransPro);
    assert_eq!(class_for(ALA, Some(PRO), None), RamaClass::PrePro);
    assert_eq!(class_for(ILE, Some(ALA), None), RamaClass::IleVal);
    assert_eq!(class_for(VAL, Some(ALA), None), RamaClass::IleVal);
    assert_eq!(class_for(ALA, Some(ALA), None), RamaClass::General);
    // pre-proline wins over Ile/Val, as in ramalyze.
    assert_eq!(class_for(ILE, Some(PRO), None), RamaClass::PrePro);
}
