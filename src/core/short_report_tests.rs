use super::*;
use crate::core::{Batch, ParseStats, Protein, RunEntry, RunReport};
use crate::pipeline::geometry::GeometryReport;

#[test]
fn short_report_basic_fields() {
    let mut report = RunReport::default();
    report.entries.push(RunEntry {
        input: "test.pdb".to_string(),
        parse: ParseStats::default(),
        stage1: None,
        bad_regions: None,
        stage2: None,
        stage2_1: None,
        stage2_5: None,
        stage2_2: None,
        stage2_3: None,
        stage2_4: None,
        stage2_confidence: None,
        stage2_generative: None,
        stage2_topology_sanity: None,
        stage1_geom: None,
        stage3_0: None,
        stage3_1: None,
        stage3_2: None,
        stage3_3: None,
        stage4_0: None,
        stage4_1: None,
        salvage_candidates: None,
        input_verdict: None,
        salvage_verdict: None,
        salvage_ready_count: None,
        salvage_best_ready: None,
        recommended_action: None,
        recommended_candidate: None,
        reject: false,
        reject_reason: None,
    });
    let mut batch = Batch::new();
    let mut protein = Protein::new();
    protein.n_res = 10;
    protein.chain_id = vec![b'A'; 10];
    batch.push(protein);
    let short = build_short_report(&report, &batch, false);
    let json = serde_json::to_string(&short).unwrap();
    assert!(json.contains("\"schema_version\":1"));
    assert!(json.contains("\"verdict\":\"PASS\""));
    assert!(!json.contains("stage1"));
    assert!(!json.contains("\"interface\""));
}

#[test]
fn short_report_reject_reason_root_cause() {
    let mut report = RunReport::default();
    let geom = GeometryReport {
        reject_reasons: vec![
            "steric_clashes:too_many".to_string(),
            "steric_clashes:too_many_severe".to_string(),
            "gen_sanity:too_many_clashes".to_string(),
        ],
        ..Default::default()
    };
    report.entries.push(RunEntry {
        input: "test.pdb".to_string(),
        parse: ParseStats::default(),
        stage1: None,
        bad_regions: None,
        stage2: None,
        stage2_1: None,
        stage2_5: None,
        stage2_2: None,
        stage2_3: None,
        stage2_4: None,
        stage2_confidence: None,
        stage2_generative: None,
        stage2_topology_sanity: None,
        stage1_geom: Some(crate::core::Stage1GeometryFiltersStats { geometry: geom }),
        stage3_0: None,
        stage3_1: None,
        stage3_2: None,
        stage3_3: None,
        stage4_0: None,
        stage4_1: None,
        salvage_candidates: None,
        input_verdict: None,
        salvage_verdict: None,
        salvage_ready_count: None,
        salvage_best_ready: None,
        recommended_action: None,
        recommended_candidate: None,
        reject: true,
        reject_reason: None,
    });
    let mut batch = Batch::new();
    let mut protein = Protein::new();
    protein.n_res = 5;
    protein.chain_id = vec![b'A'; 5];
    batch.push(protein);
    let short = build_short_report(&report, &batch, false);
    assert!(
        short
            .reject_reasons
            .contains(&"geometry:severe_clashes".to_string())
    );
    assert!(
        !short
            .reject_reasons
            .iter()
            .any(|r| r.contains("gen_sanity"))
    );
}

#[test]
fn short_report_recommended_action_machine_code() {
    let mut report = RunReport::default();
    report.entries.push(RunEntry {
        input: "test.pdb".to_string(),
        parse: ParseStats::default(),
        stage1: None,
        bad_regions: None,
        stage2: None,
        stage2_1: None,
        stage2_5: None,
        stage2_2: None,
        stage2_3: None,
        stage2_4: None,
        stage2_confidence: None,
        stage2_generative: None,
        stage2_topology_sanity: None,
        stage1_geom: None,
        stage3_0: None,
        stage3_1: None,
        stage3_2: None,
        stage3_3: None,
        stage4_0: None,
        stage4_1: None,
        salvage_candidates: None,
        input_verdict: None,
        salvage_verdict: None,
        salvage_ready_count: None,
        salvage_best_ready: None,
        recommended_action: Some("loop_redesign".to_string()),
        recommended_candidate: None,
        reject: true,
        reject_reason: None,
    });
    let mut batch = Batch::new();
    let mut protein = Protein::new();
    protein.n_res = 5;
    protein.chain_id = vec![b'A'; 5];
    batch.push(protein);
    let short = build_short_report(&report, &batch, false);
    assert_eq!(short.recommended_action, "stabilize");
}

#[test]
fn short_report_recommended_action_no_free_text() {
    let mut report = RunReport::default();
    report.entries.push(RunEntry {
        input: "test.pdb".to_string(),
        parse: ParseStats::default(),
        stage1: None,
        bad_regions: None,
        stage2: None,
        stage2_1: None,
        stage2_5: None,
        stage2_2: None,
        stage2_3: None,
        stage2_4: None,
        stage2_confidence: None,
        stage2_generative: None,
        stage2_topology_sanity: None,
        stage1_geom: None,
        stage3_0: None,
        stage3_1: None,
        stage3_2: None,
        stage3_3: None,
        stage4_0: None,
        stage4_1: None,
        salvage_candidates: None,
        input_verdict: None,
        salvage_verdict: None,
        salvage_ready_count: None,
        salvage_best_ready: None,
        recommended_action: Some("Use salvage candidate 2 (203 aa)".to_string()),
        recommended_candidate: None,
        reject: true,
        reject_reason: None,
    });
    let mut batch = Batch::new();
    let mut protein = Protein::new();
    protein.n_res = 5;
    protein.chain_id = vec![b'A'; 5];
    batch.push(protein);
    let short = build_short_report(&report, &batch, false);
    assert_eq!(short.recommended_action, "discard");
}

#[test]
fn short_report_removes_secondary_when_topology_present() {
    let mut report = RunReport::default();
    report.entries.push(RunEntry {
        input: "test.pdb".to_string(),
        parse: ParseStats::default(),
        stage1: None,
        bad_regions: None,
        stage2: None,
        stage2_1: None,
        stage2_5: None,
        stage2_2: None,
        stage2_3: None,
        stage2_4: None,
        stage2_confidence: None,
        stage2_generative: None,
        stage2_topology_sanity: Some(crate::core::Stage2StructureTopologyStats {
            topology: crate::pipeline::structure_topology::StructureTopologyReport {
                secondary_composition: None,
                secondary_continuity: None,
                radius_of_gyration: None,
                contact_map: None,
                fold_integrity: None,
                passes_thresholds: false,
                reject_reasons: vec!["fold_integrity:disconnected".to_string()],
            },
        }),
        stage1_geom: None,
        stage3_0: None,
        stage3_1: None,
        stage3_2: None,
        stage3_3: None,
        stage4_0: None,
        stage4_1: None,
        salvage_candidates: None,
        input_verdict: None,
        salvage_verdict: None,
        salvage_ready_count: None,
        salvage_best_ready: None,
        recommended_action: None,
        recommended_candidate: None,
        reject: true,
        reject_reason: Some("secondary:fragmented".to_string()),
    });
    let mut batch = Batch::new();
    let mut protein = Protein::new();
    protein.n_res = 5;
    protein.chain_id = vec![b'A'; 5];
    batch.push(protein);
    let short = build_short_report(&report, &batch, false);
    assert!(
        short
            .reject_reasons
            .iter()
            .any(|r| r.starts_with("topology:"))
    );
    assert!(
        !short
            .reject_reasons
            .iter()
            .any(|r| r.starts_with("secondary:"))
    );
}

/// Every reject code the pipeline can emit must reach the short report
/// under a real category. 22 of the 55 codes used to fall through
/// `map_reason` and vanish, so a `--short` consumer saw `REJECT` with an
/// empty reason list; knots, CB clashes and every Ramachandran failure were
/// among them. The list below is the set of codes found in `src/pipeline`
/// at the time of writing. A new code that lands in the `other:` fallback
/// still surfaces, but this test asks for it to be given a home.
#[test]
fn every_emitted_reject_code_is_mapped() {
    const EMITTED: &[&str] = &[
        "aggregation:hydrophobic_stretches",
        "aggregation:low_complexity",
        "approx_hbonds:too_few",
        "backbone_geometry:no_complete_residues",
        "backbone_geometry:outliers",
        "buried_charges:unpaired",
        "cb_clashes:too_many",
        "cb_clashes:too_many_severe",
        "confidence:core_low",
        "confidence:mean_low",
        "confidence:too_many_low_regions",
        "confidence_geometry:overconfident_in_anomalies",
        "contact_map:insufficient_long_range",
        "cysteine:free_unpaired",
        "cysteine:odd_count",
        "domain_compactness:expanded",
        "fold_integrity:disconnected",
        "gen_sanity:hydrophobic_patch",
        "gen_sanity:length_mismatch",
        "gen_sanity:motif_broken",
        "gen_sanity:ss_mismatch",
        "gen_sanity:too_many_clashes",
        "gen_sanity:topology_mismatch",
        "interface_area:too_small",
        "interface_contact_density:too_low",
        "interface_energy:unfavorable",
        "interface_polar:unsatisfied",
        "interface_shape:poor_fit",
        "knot:non_trivial",
        "local_strain:multiple_axes",
        "loose_core:loose_packing",
        "net_charge:absolute_too_high",
        "net_charge:density_too_high",
        "packing_density:too_loose",
        "pae:global_uncertain",
        "pae:interface_uncertain",
        "plddt_reu:overconfident_bad_energy",
        "ramachandran:cis_non_pro",
        "ramachandran:favored_too_low",
        "ramachandran:omega_non_planar",
        "ramachandran:too_many_outliers",
        "rg:too_large",
        "rg:too_small",
        "sap_score:max_too_high",
        "sap_score:too_many_high",
        "secondary_structure:composition_out_of_range",
        "secondary_structure:fragmented",
        "steric_clashes:collapsed_region",
        "steric_clashes:inter_chain",
        "steric_clashes:too_many",
        "steric_clashes:too_many_severe",
        "terminal_ss:unstable_terminal_segment",
        "terminal_tail:low_plddt_run",
        "terminal_tail:too_long",
        "unsatisfied_polar:too_many",
    ];
    // Deliberately dropped: a duplicate of a mapped geometry code.
    const SUPPRESSED: &[&str] = &[
        "gen_sanity:too_many_clashes",
        // restatements of mapped confidence codes
        "reject:global_low_confidence",
        "reject:unstable_core",
        "reject:flexible_tail",
        "reject:uncertain_interface",
        "reject:aligned_failures",
    ];

    for code in EMITTED {
        if SUPPRESSED.contains(code) {
            assert!(
                map_reason(code, true).is_none(),
                "{code} should stay suppressed"
            );
            continue;
        }
        // Interface codes are only meaningful in interface mode.
        let mapped = map_reason(code, true).unwrap_or_else(|| panic!("{code} is unmapped"));
        assert_ne!(
            mapped.0, "other",
            "{code} only reaches the report via the fallback"
        );
    }
}

/// The fallback keeps an unknown code visible instead of dropping it.
#[test]
fn unknown_reject_code_still_surfaces() {
    let (category, _, code) = map_reason("future_filter:something_new", false).expect("fallback");
    assert_eq!(category, "other");
    assert_eq!(code, "other:future_filter:something_new");
}
