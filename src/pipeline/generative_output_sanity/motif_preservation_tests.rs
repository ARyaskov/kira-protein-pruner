use super::*;

#[test]
fn one_letter_codes() {
    assert_eq!(aa_one_letter("A"), Some(0));
    assert_eq!(aa_one_letter("E"), Some(3));
    assert_eq!(aa_one_letter("G"), Some(5));
    assert_eq!(aa_one_letter("Y"), Some(19));
    assert_eq!(aa_one_letter("a"), Some(0));
    assert_eq!(aa_one_letter("Z"), None);
}

#[test]
fn three_letter_codes() {
    assert_eq!(aa_one_letter("ALA"), Some(0));
    assert_eq!(aa_one_letter("GLU"), Some(3));
    assert_eq!(aa_one_letter("GLY"), Some(5));
    assert_eq!(aa_one_letter("LYS"), Some(8));
    assert_eq!(aa_one_letter("TRP"), Some(18));
    assert_eq!(aa_one_letter("gln"), Some(13));
    assert_eq!(aa_one_letter(" GLU "), Some(3));
    assert_eq!(aa_one_letter("XYZ"), None);
}
