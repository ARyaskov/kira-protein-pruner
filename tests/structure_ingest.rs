use kira_protein_pruner::core::ConfidenceSource;
use kira_protein_pruner::core::input::{StructureReader, load_structure_with_parser};
use kira_protein_pruner::core::mmcif::MmcifParser;

#[test]
fn selects_first_model_and_preserves_a_single_conformer() {
    let files = tempfile::tempdir().unwrap();
    let pdb = files.path().join("ensemble.pdb");
    let cif = files.path().join("ensemble.cif");
    std::fs::write(
        &pdb,
        concat!(
            "MODEL        7\n",
            "ATOM      1  CA AALA A   1       1.000   0.000   0.000  0.20  0.00           C\n",
            "ATOM      2  N  AALA A   1       0.000   0.000   0.000  0.20  0.00           N\n",
            "ATOM      3  CA BALA A   1       6.000   0.000   0.000  0.80  0.00           C\n",
            "ATOM      4  C  BALA A   1       7.000   0.000   0.000  0.80  0.00           C\n",
            "ATOM      5  O   ALA A   1       8.000   0.000   0.000  1.00  0.00           O\n",
            "ENDMDL\n",
            "MODEL        1\n",
            "ATOM      6  CA  GLY A   2     100.000   0.000   0.000  1.00  0.00           C\n",
            "ENDMDL\n",
        ),
    )
    .unwrap();
    std::fs::write(
        &cif,
        concat!(
            "data_ensemble\nloop_\n",
            "_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n",
            "_atom_site.label_atom_id\n_atom_site.label_alt_id\n_atom_site.label_comp_id\n",
            "_atom_site.label_asym_id\n_atom_site.label_entity_id\n_atom_site.label_seq_id\n",
            "_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n",
            "_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.pdbx_PDB_model_num\n",
            "ATOM 1 C CA A ALA A 1 1 1 0 0 0.20 0 7\n",
            "ATOM 2 N N A ALA A 1 1 0 0 0 0.20 0 7\n",
            "ATOM 3 C CA B ALA A 1 1 6 0 0 0.80 0 7\n",
            "ATOM 4 C C B ALA A 1 1 7 0 0 0.80 0 7\n",
            "ATOM 5 O O . ALA A 1 1 8 0 0 1.00 0 7\n",
            "ATOM 6 C CA . GLY A 1 2 100 0 0 1.00 0 1\n",
            "#\n",
        ),
    )
    .unwrap();
    for (path, parser, reader) in [
        (&pdb, MmcifParser::Auto, StructureReader::Pdb),
        (&cif, MmcifParser::Full, StructureReader::MmcifAtomSite),
        (&cif, MmcifParser::AtomSite, StructureReader::MmcifAtomSite),
    ] {
        let (protein, stats) =
            load_structure_with_parser(path, ConfidenceSource::BFactor, parser).unwrap();
        assert_eq!(stats.model, Some(7));
        assert_eq!(stats.reader, Some(reader));
        assert_eq!(protein.n_res, 1);
        assert!(protein.n_x[0].is_nan());
        assert_eq!(protein.ca_x[0], 0.0);
        assert_eq!(protein.c_x[0], 1.0);
        assert_eq!(protein.o_x[0], 2.0);
    }
}

#[test]
fn mmcif_fragment_round_trips_both_residue_identifiers_and_absolute_positions() {
    use kira_protein_pruner::core::structure_output::write_mmcif_fragment;

    let files = tempfile::tempdir().unwrap();
    let input = files.path().join("source.cif");
    let output = files.path().join("fragment.cif");
    std::fs::write(
        &input,
        concat!(
            "data_source\nloop_\n",
            "_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n",
            "_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n",
            "_atom_site.label_entity_id\n_atom_site.label_seq_id\n_atom_site.auth_asym_id\n",
            "_atom_site.auth_seq_id\n_atom_site.pdbx_PDB_ins_code\n",
            "_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n",
            "ATOM 1 C CA ALA SUB 1 8 AA 52 A 24.125 -9.125 81.250\n",
            "ATOM 2 C CA GLY SUB 1 9 AA 70 ? 28.000 -9.125 81.250\n",
            "#\n",
        ),
    )
    .unwrap();
    let (source, _) =
        load_structure_with_parser(&input, ConfidenceSource::BFactor, MmcifParser::Full).unwrap();
    assert!(source.is_sequential(0), "polymer positions 8 and 9");
    let mut file = std::fs::File::create(&output).unwrap();
    write_mmcif_fragment(&mut file, &source, 0..1).unwrap();
    let (fragment, _) =
        load_structure_with_parser(&output, ConfidenceSource::BFactor, MmcifParser::Full).unwrap();
    assert_eq!(fragment.auth_chain(0), "AA");
    assert_eq!(fragment.auth_residue(0), "52A");
    assert_eq!(fragment.label_chain(0), Some("SUB"));
    assert_eq!(fragment.label_seq(0), Some(8));
    assert_eq!(fragment.center_offset, [24.125, -9.125, 81.25]);
}

#[test]
fn pdb_reader_accepts_hybrid36_and_honors_ter() {
    let files = tempfile::tempdir().unwrap();
    let input = files.path().join("hybrid.pdb");
    std::fs::write(
        &input,
        concat!(
            "ATOM      1  CA  ALA AA000      24.125   0.000   0.000  1.00  0.00           C\n",
            "TER\n",
            "ATOM      2  CA  GLY AA001      28.000   0.000   0.000  1.00  0.00           C\n",
        ),
    )
    .unwrap();
    let (protein, _) =
        load_structure_with_parser(&input, ConfidenceSource::BFactor, MmcifParser::Auto).unwrap();
    assert_eq!(protein.res_seq, [10000, 10001]);
    assert_ne!(protein.chain_id[0], protein.chain_id[1]);
    assert!(!protein.is_sequential(0));
}

#[test]
fn nonfinite_atom_coordinates_fail_with_identity_in_all_readers() {
    let tmp = tempfile::tempdir().unwrap();
    let pdb = tmp.path().join("bad.pdb");
    let cif = tmp.path().join("bad.cif");
    std::fs::write(
        &pdb,
        "ATOM      1  CA  ALA A  52         NaN   0.000   0.000  1.00  0.00           C\n",
    )
    .unwrap();
    let source = include_str!("data/interoperability/polymer.cif").replace("24.125", "NaN");
    std::fs::write(&cif, source).unwrap();
    for (path, parser) in [
        (&pdb, MmcifParser::Auto),
        (&cif, MmcifParser::Full),
        (&cif, MmcifParser::AtomSite),
    ] {
        let error = load_structure_with_parser(path, ConfidenceSource::BFactor, parser)
            .unwrap_err()
            .to_string();
        for expected in [
            "non-finite coordinates",
            "model",
            "chain",
            "residue 52",
            "atom CA",
        ] {
            assert!(error.contains(expected), "{parser}: {error}");
        }
    }
}

#[test]
fn readers_ignore_cif_tag_and_loop_keyword_case() {
    let tmp = tempfile::tempdir().unwrap();
    let path = tmp.path().join("mixed.cif");
    let source = include_str!("data/interoperability/polymer.cif");
    let changed = source
        .lines()
        .map(|line| {
            if line.starts_with('_') || line == "loop_" || line.starts_with("data_") {
                line.to_ascii_uppercase()
            } else {
                line.to_owned()
            }
        })
        .collect::<Vec<_>>()
        .join("\n");
    for parser in [MmcifParser::Full, MmcifParser::AtomSite] {
        std::fs::write(&path, source).unwrap();
        let (expected, metadata) =
            load_structure_with_parser(&path, ConfidenceSource::BFactor, parser).unwrap();
        std::fs::write(&path, &changed).unwrap();
        let (actual, parsed) =
            load_structure_with_parser(&path, ConfidenceSource::BFactor, parser).unwrap();
        assert_eq!(actual.ca_x, expected.ca_x);
        assert_eq!(actual.res_seq, expected.res_seq);
        assert_eq!(actual.label_seq, expected.label_seq);
        assert_eq!(actual.chain_labels, expected.chain_labels);
        assert_eq!(parsed.model, metadata.model);
    }
}
