use super::*;

#[test]
fn ideal_alpha_helix_is_favored() {
    assert_eq!(classify(-60.0, -45.0, RamaClass::General), Zone::Favored);
}

#[test]
fn ideal_beta_sheet_is_favored() {
    assert_eq!(classify(-135.0, 135.0, RamaClass::General), Zone::Favored);
}

#[test]
fn far_from_everything_is_outlier() {
    assert_eq!(classify(0.0, 0.0, RamaClass::General), Zone::Outlier);
}

#[test]
fn gly_left_handed_alpha_is_favored() {
    assert_eq!(classify(60.0, 45.0, RamaClass::Gly), Zone::Favored);
}

#[test]
fn pro_alpha_is_favored() {
    assert_eq!(classify(-65.0, -30.0, RamaClass::Pro), Zone::Favored);
}

#[test]
fn pro_outside_constrained_phi_is_outlier() {
    assert_eq!(classify(-180.0, 0.0, RamaClass::Pro), Zone::Outlier);
}
