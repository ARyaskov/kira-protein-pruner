use super::*;

fn probe_from(rows: &[[f32; 4]], metadata: bool) -> BColumnProbe {
    let mut probe = BColumnProbe {
        predictor_metadata: metadata,
        ..Default::default()
    };
    let mut acc = ProbeAccumulator::new();
    for row in rows {
        probe.record_residue(row, &mut acc, row[1]);
    }
    probe.finish(&acc);
    probe
}

/// Refined crystal structure: every atom carries its own B, values 10–40 Å².
fn crystal_rows(n: usize) -> Vec<[f32; 4]> {
    (0..n)
        .map(|i| {
            let base = 12.0 + (i % 17) as f32 * 1.7;
            [base + 0.31, base, base + 0.58, base + 1.24]
        })
        .collect()
}

/// AlphaFold-style: one pLDDT per residue, copied onto every atom.
fn plddt_rows(n: usize) -> Vec<[f32; 4]> {
    (0..n)
        .map(|i| {
            let v = 55.0 + (i % 40) as f32;
            [v, v, v, v]
        })
        .collect()
}

#[test]
fn crystal_b_factors_are_not_plddt() {
    let probe = probe_from(&crystal_rows(120), false);
    let v = probe.classify(ConfidenceSource::Auto);
    assert_eq!(v.kind, BColumnKind::BFactor);
    assert_eq!(v.reason, "per_atom_variation");
    assert!(probe.uniform_fraction() < 0.05);
}

#[test]
fn per_residue_uniform_column_is_plddt() {
    let probe = probe_from(&plddt_rows(120), false);
    let v = probe.classify(ConfidenceSource::Auto);
    assert_eq!(v.kind, BColumnKind::Plddt);
    assert_eq!(v.reason, "per_residue_uniform");
    assert_eq!(v.scale, 1.0);
}

#[test]
fn predictor_metadata_wins_even_with_per_atom_noise() {
    // A relaxed AlphaFold model whose B column was re-written per atom by a
    // downstream tool still names the predictor in its header.
    let probe = probe_from(&crystal_rows(60), true);
    let v = probe.classify(ConfidenceSource::Auto);
    assert_eq!(v.kind, BColumnKind::Plddt);
    assert_eq!(v.reason, "predictor_metadata");
}

#[test]
fn zero_to_one_scale_is_rescaled() {
    let rows: Vec<[f32; 4]> = (0..50)
        .map(|i| {
            let v = 0.40 + (i % 50) as f32 * 0.01;
            [v, v, v, v]
        })
        .collect();
    let probe = probe_from(&rows, false);
    let v = probe.classify(ConfidenceSource::Auto);
    assert_eq!(v.kind, BColumnKind::Plddt);
    assert_eq!(v.scale, 100.0);
}

#[test]
fn constant_column_is_a_placeholder() {
    let rows = vec![[20.0f32; 4]; 80];
    let probe = probe_from(&rows, false);
    let v = probe.classify(ConfidenceSource::Auto);
    assert_eq!(v.kind, BColumnKind::BFactor);
    assert_eq!(v.reason, "constant_column");
}

#[test]
fn values_above_100_are_b_factors() {
    let rows: Vec<[f32; 4]> = (0..80)
        .map(|i| {
            let v = 90.0 + (i % 30) as f32;
            [v, v, v, v]
        })
        .collect();
    let probe = probe_from(&rows, false);
    let v = probe.classify(ConfidenceSource::Auto);
    assert_eq!(v.kind, BColumnKind::BFactor);
    assert_eq!(v.reason, "outside_plddt_range");
}

#[test]
fn absent_column_is_absent_whatever_the_flag() {
    let rows = vec![[f32::NAN; 4]; 30];
    let probe = probe_from(&rows, false);
    for src in [
        ConfidenceSource::Auto,
        ConfidenceSource::Plddt,
        ConfidenceSource::BFactor,
    ] {
        assert_eq!(probe.classify(src).kind, BColumnKind::Absent);
    }
}

#[test]
fn ca_only_trace_cannot_be_probed_without_metadata() {
    let rows: Vec<[f32; 4]> = (0..40)
        .map(|i| [f32::NAN, 60.0 + (i % 20) as f32, f32::NAN, f32::NAN])
        .collect();
    let probe = probe_from(&rows, false);
    let v = probe.classify(ConfidenceSource::Auto);
    assert_eq!(v.kind, BColumnKind::BFactor);
    assert_eq!(v.reason, "cannot_probe_per_residue");
    // …but the flag can still force it.
    assert_eq!(
        probe.classify(ConfidenceSource::Plddt).kind,
        BColumnKind::Plddt
    );
}

#[test]
fn flags_override_auto() {
    let crystal = probe_from(&crystal_rows(100), false);
    assert_eq!(
        crystal.classify(ConfidenceSource::Plddt).kind,
        BColumnKind::Plddt
    );
    let model = probe_from(&plddt_rows(100), true);
    assert_eq!(
        model.classify(ConfidenceSource::BFactor).kind,
        BColumnKind::BFactor
    );
}

#[test]
fn header_markers_only_match_header_records() {
    assert!(line_names_predictor(
        "TITLE     ALPHAFOLD MONOMER V2.0 PREDICTION FOR LYSOZYME C (P00698)"
    ));
    assert!(line_names_predictor("_ma_qa_metric.name pLDDT"));
    assert!(line_names_predictor("REMARK   1 ESMFOLD V1 MODEL"));
    assert!(!line_names_predictor(
        "TITLE     LYSOZYME AT 1.5 ANGSTROM RESOLUTION"
    ));
    assert!(is_pdb_header_record("TITLE     X"));
    assert!(is_pdb_header_record("REMARK   3 X"));
    assert!(!is_pdb_header_record("ATOM      1  N   LYS A   1"));
    assert!(!is_pdb_header_record("HETATM 1001  O   HOH A 130"));
}

#[test]
fn confidence_source_parses_all_spellings() {
    assert_eq!(
        "auto".parse::<ConfidenceSource>().unwrap(),
        ConfidenceSource::Auto
    );
    assert_eq!(
        "plddt".parse::<ConfidenceSource>().unwrap(),
        ConfidenceSource::Plddt
    );
    for s in ["b-factor", "bfactor", "b_factor", "B-Factor"] {
        assert_eq!(
            s.parse::<ConfidenceSource>().unwrap(),
            ConfidenceSource::BFactor
        );
    }
    assert!("occupancy".parse::<ConfidenceSource>().is_err());
}

#[test]
fn experimental_metadata_vetoes_everything_else() {
    // A deposited cryo-EM structure with grouped B (one value per residue)
    // whose title mentions AlphaFold-assisted model building. Both weaker
    // signals say "pLDDT"; the experiment record must win.
    let mut probe = probe_from(&plddt_rows(200), true);
    probe.experimental_metadata = true;
    let v = probe.classify(ConfidenceSource::Auto);
    assert_eq!(v.kind, BColumnKind::BFactor);
    assert_eq!(v.reason, "experimental_metadata");
    // The flag still overrides the veto for people who know better.
    assert_eq!(
        probe.classify(ConfidenceSource::Plddt).kind,
        BColumnKind::Plddt
    );
}

#[test]
fn grouped_b_with_few_distinct_values_is_binned() {
    // 4V6X-style: per-residue uniform, in range, but only three levels.
    let rows: Vec<[f32; 4]> = (0..300)
        .map(|i| {
            let v = [10.0f32, 30.0, 70.0][i % 3];
            [v, v, v, v]
        })
        .collect();
    let probe = probe_from(&rows, false);
    assert_eq!(probe.distinct_values, 3);
    let v = probe.classify(ConfidenceSource::Auto);
    assert_eq!(v.kind, BColumnKind::BFactor);
    assert_eq!(v.reason, "binned_column");
}

#[test]
fn short_peptides_are_not_judged_on_cardinality() {
    // Eight residues can legitimately carry eight or fewer pLDDT levels.
    let rows: Vec<[f32; 4]> = (0..8)
        .map(|i| {
            let v = 60.0 + i as f32 * 3.0;
            [v, v, v, v]
        })
        .collect();
    let probe = probe_from(&rows, false);
    assert_eq!(
        probe.classify(ConfidenceSource::Auto).kind,
        BColumnKind::Plddt
    );
}

#[test]
fn experiment_markers_match_records_not_free_text() {
    assert!(line_names_experiment("EXPDTA    X-RAY DIFFRACTION"));
    assert!(line_names_experiment("EXPDTA    ELECTRON MICROSCOPY"));
    assert!(line_names_experiment(
        "_exptl.method            'ELECTRON MICROSCOPY'"
    ));
    assert!(line_names_experiment("_refine.ls_d_res_high 1.50"));
    assert!(line_names_experiment(
        "_em_3d_reconstruction.resolution 3.46"
    ));
    assert!(!line_names_experiment("EXPDTA    THEORETICAL MODEL"));
    assert!(!line_names_experiment(
        "TITLE     REFINED AGAINST X-RAY DATA"
    )); // free text
    assert!(!line_names_experiment("_struct.title 'refined structure'"));
}
