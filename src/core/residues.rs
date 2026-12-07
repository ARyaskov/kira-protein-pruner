//! One residue-name table for every reader.
//!
//! A component id from a PDB `resName` column or an mmCIF `label_comp_id`
//! resolves to an index in the pipeline's 20-letter tables, or to `UNK`
//! (20) when it is a polymer residue the tables cannot describe, or to
//! `None` when it is not an amino acid at all (water, ions, ligands,
//! nucleotides). Modified residues follow the chemical component
//! dictionary's parent relation through `kira_mmcif::residues`, so `MSE`
//! is methionine and `SEP` is serine; the force-field spellings of
//! protonation states (`HIE`, `CYX`, `ASH`, ...) are folded in here.

use kira_mmcif::ResidueName;

/// Index of `comp_id` in the 20-letter tables (`0` = ALA ... `19` = TYR in
/// the pipeline's order), `Some(20)` for a polymer residue outside them
/// (`UNK`, `SEC`, `PYL`, ...), `None` for a non-amino-acid component.
/// Case-insensitive; surrounding whitespace is ignored.
pub fn aa_index(comp_id: &str) -> Option<u8> {
    let mut buf = [0u8; 8];
    let trimmed = comp_id.trim();
    if trimmed.is_empty() || trimmed.len() > buf.len() {
        return None;
    }
    for (dst, src) in buf.iter_mut().zip(trimmed.bytes()) {
        *dst = src.to_ascii_uppercase();
    }
    let name = &buf[..trimmed.len()];

    // Force-field names for protonation and disulfide states. These never
    // appear in the component dictionary; the Amber and CHARMM residue
    // libraries write them into PDB files that go through MD.
    let parent = match name {
        b"HIE" | b"HID" | b"HIP" | b"HSD" | b"HSE" | b"HSP" => Some(ResidueName::HIS),
        b"CYX" | b"CYM" => Some(ResidueName::CYS),
        b"ASH" => Some(ResidueName::ASP),
        b"GLH" => Some(ResidueName::GLU),
        b"LYN" => Some(ResidueName::LYS),
        b"ARN" => Some(ResidueName::ARG),
        _ => kira_mmcif::residues::standard_parent_bytes(name),
    }?;
    Some(index_of(parent))
}

/// Whether `comp_id` names an amino-acid component, standard or modified.
pub fn is_amino_acid(comp_id: &str) -> bool {
    aa_index(comp_id).is_some()
}

/// The pipeline's residue order, which predates the crate and is the
/// index into every per-residue property table.
fn index_of(name: ResidueName) -> u8 {
    match name {
        ResidueName::ALA => 0,
        ResidueName::CYS => 1,
        ResidueName::ASP => 2,
        ResidueName::GLU => 3,
        ResidueName::PHE => 4,
        ResidueName::GLY => 5,
        ResidueName::HIS => 6,
        ResidueName::ILE => 7,
        ResidueName::LYS => 8,
        ResidueName::LEU => 9,
        ResidueName::MET => 10,
        ResidueName::ASN => 11,
        ResidueName::PRO => 12,
        ResidueName::GLN => 13,
        ResidueName::ARG => 14,
        ResidueName::SER => 15,
        ResidueName::THR => 16,
        ResidueName::VAL => 17,
        ResidueName::TRP => 18,
        ResidueName::TYR => 19,
        // SEC and PYL have no slot in the 20-letter tables; mapping them to
        // a neighbour would be a silent lie, so they stay UNK.
        ResidueName::SEC | ResidueName::PYL | ResidueName::UNK => 20,
    }
}

/// Three-letter name for an index, `UNK` for 20 and above.
pub fn three_letter(index: u8) -> &'static str {
    const NAMES: [&str; 20] = [
        "ALA", "CYS", "ASP", "GLU", "PHE", "GLY", "HIS", "ILE", "LYS", "LEU", "MET", "ASN", "PRO",
        "GLN", "ARG", "SER", "THR", "VAL", "TRP", "TYR",
    ];
    NAMES.get(index as usize).copied().unwrap_or("UNK")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn standard_names_keep_the_pipeline_order() {
        for (i, name) in [
            "ALA", "CYS", "ASP", "GLU", "PHE", "GLY", "HIS", "ILE", "LYS", "LEU", "MET", "ASN",
            "PRO", "GLN", "ARG", "SER", "THR", "VAL", "TRP", "TYR",
        ]
        .iter()
        .enumerate()
        {
            assert_eq!(aa_index(name), Some(i as u8), "{name}");
            assert_eq!(three_letter(i as u8), *name);
            assert_eq!(
                aa_index(&name.to_lowercase()),
                Some(i as u8),
                "{name} lower case"
            );
        }
    }

    #[test]
    fn modified_and_force_field_names_resolve_to_their_parent() {
        assert_eq!(aa_index("MSE"), Some(10));
        assert_eq!(aa_index("SEP"), Some(15));
        assert_eq!(aa_index("TPO"), Some(16));
        assert_eq!(aa_index("PTR"), Some(19));
        assert_eq!(aa_index("HYP"), Some(12));
        assert_eq!(aa_index("MLY"), Some(8));
        assert_eq!(aa_index("CSO"), Some(1));
        for his in ["HIE", "HID", "HIP", "HSD", "HSE", "HSP"] {
            assert_eq!(aa_index(his), Some(6), "{his}");
        }
        assert_eq!(aa_index("CYX"), Some(1));
        assert_eq!(aa_index("ASH"), Some(2));
        assert_eq!(aa_index("GLH"), Some(3));
        assert_eq!(aa_index(" cyx "), Some(1));
    }

    #[test]
    fn polymer_residues_without_a_slot_are_unk_but_still_amino_acids() {
        assert_eq!(aa_index("SEC"), Some(20));
        assert_eq!(aa_index("PYL"), Some(20));
        assert_eq!(aa_index("UNK"), Some(20));
        assert!(is_amino_acid("SEC"));
    }

    #[test]
    fn water_ions_ligands_and_nucleotides_are_not_amino_acids() {
        for name in [
            "HOH", "NAG", "SO4", "ZN", "HEM", "ATP", "DA", "DG", "A", "G", "", "X",
        ] {
            assert_eq!(aa_index(name), None, "{name}");
        }
    }
}
