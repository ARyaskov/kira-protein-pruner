use super::*;
use crate::core::{Batch, ParseStats, Protein, RunEntry, RunReport};
use crate::pipeline::geometry::GeometryReport;

#[test]
fn short_report_basic_fields() {
    let mut report = RunReport {
        entries: Vec::new(),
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
    batch.proteins.push(protein);
    let short = build_short_report(&report, &batch, false);
    let json = serde_json::to_string(&short).unwrap();
    assert!(json.contains("\"schema_version\":1"));
    assert!(json.contains("\"verdict\":\"PASS\""));
    assert!(!json.contains("stage1"));
    assert!(!json.contains("\"interface\""));
}

#[test]
fn short_report_reject_reason_root_cause() {
    let mut report = RunReport {
        entries: Vec::new(),
    };
    let mut geom = GeometryReport::default();
    geom.reject_reasons = vec![
        "steric_clashes:too_many".to_string(),
        "steric_clashes:too_many_severe".to_string(),
        "gen_sanity:too_many_clashes".to_string(),
    ];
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
    batch.proteins.push(protein);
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
    let mut report = RunReport {
        entries: Vec::new(),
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
    batch.proteins.push(protein);
    let short = build_short_report(&report, &batch, false);
    assert_eq!(short.recommended_action, "stabilize");
}

#[test]
fn short_report_recommended_action_no_free_text() {
    let mut report = RunReport {
        entries: Vec::new(),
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
    batch.proteins.push(protein);
    let short = build_short_report(&report, &batch, false);
    assert_eq!(short.recommended_action, "discard");
}

#[test]
fn short_report_removes_secondary_when_topology_present() {
    let mut report = RunReport {
        entries: Vec::new(),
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
    batch.proteins.push(protein);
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
