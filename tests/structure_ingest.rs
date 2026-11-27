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
