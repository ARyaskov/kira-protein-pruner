use serde::Serialize;
use std::collections::{HashMap, HashSet};

use crate::core::{Batch, RunReport};
use crate::pipeline::structure_topology::StructureTopologyConfig;

#[derive(Debug, Serialize)]
pub struct ShortReport {
    pub schema_version: u32,
    pub verdict: String,
    pub reject_reasons: Vec<String>,
    pub recommended_action: String,
    pub length: usize,
    pub chains: usize,
    pub rg_ratio: f32,
    pub largest_component_fraction: f32,
    pub fragment_count: usize,
    pub severe_clashes: usize,
    pub unsatisfied_polar: usize,
    pub ss: SecondaryStructureSummary,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub confidence: Option<ConfidenceSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub salvage: Option<SalvageSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub interface: Option<InterfaceSummary>,
}

#[derive(Debug, Serialize)]
pub struct SecondaryStructureSummary {
    pub alpha: f32,
    pub beta: f32,
    pub coil: f32,
}

#[derive(Debug, Serialize)]
pub struct ConfidenceSummary {
    pub mean_plddt: f32,
    pub core_plddt: f32,
}

#[derive(Debug, Serialize)]
pub struct SalvageSummary {
    pub count: usize,
    pub best: SalvageBestSummary,
}

#[derive(Debug, Serialize)]
pub struct SalvageBestSummary {
    pub length: usize,
    pub rg_ratio: f32,
    pub fragment_count: usize,
    pub designable: bool,
}

#[derive(Debug, Serialize)]
pub struct InterfaceSummary {
    pub area: f32,
    pub contact_density: f32,
}

pub fn build_short_report(full: &RunReport, batch: &Batch, interface_mode: bool) -> ShortReport {
    let entry = full
        .entries
        .first()
        .expect("short report requires one entry");
    let protein = batch.proteins.first();
    let length = protein.map(|p| p.n_res).unwrap_or(0);
    let chains = protein
        .map(|p| p.chain_id.iter().copied().collect::<HashSet<u8>>().len())
        .unwrap_or(0);

    let rg_ratio = entry
        .stage2_topology_sanity
        .as_ref()
        .and_then(|t| t.topology.radius_of_gyration.as_ref())
        .map(|rg| rg.ratio)
        .unwrap_or(0.0);

    let largest_component_fraction = entry
        .stage2
        .as_ref()
        .map(|s| s.largest_fragment_fraction)
        .unwrap_or(0.0);

    let fragment_count = entry.stage2.as_ref().map(|s| s.fragment_count).unwrap_or(0);

    let severe_clashes = entry
        .stage1_geom
        .as_ref()
        .and_then(|g| g.geometry.steric_clashes.as_ref())
        .map(|c| c.severe_clashes)
        .unwrap_or(0);

    let unsatisfied_polar = entry
        .stage1_geom
        .as_ref()
        .and_then(|g| g.geometry.unsatisfied_polar.as_ref())
        .map(|u| u.unsatisfied_buried_polar_count)
        .unwrap_or(0);

    let ss = if let Some(comp) = entry
        .stage2_topology_sanity
        .as_ref()
        .and_then(|t| t.topology.secondary_composition.as_ref())
    {
        SecondaryStructureSummary {
            alpha: comp.fraction_alpha,
            beta: comp.fraction_beta,
            coil: comp.fraction_coil,
        }
    } else {
        SecondaryStructureSummary {
            alpha: 0.0,
            beta: 0.0,
            coil: 0.0,
        }
    };

    let confidence = entry.stage2_confidence.as_ref().and_then(|c| {
        c.confidence.plddt.as_ref().map(|p| ConfidenceSummary {
            mean_plddt: p.mean_plddt,
            core_plddt: p.core_mean_plddt,
        })
    });

    let salvage = entry.salvage_candidates.as_ref().and_then(|cands| {
        if cands.is_empty() {
            return None;
        }
        let best = &cands[0];
        let rg_ratio = estimate_rg_ratio(best.kept_residues, best.stage2.radius_of_gyration);
        let designable = matches!(
            best.stage2_4.designability_class,
            crate::core::DesignabilityClass::ADesignReady
        );
        Some(SalvageSummary {
            count: cands.len(),
            best: SalvageBestSummary {
                length: best.kept_residues,
                rg_ratio,
                fragment_count: best.stage2.fragment_count,
                designable,
            },
        })
    });

    let interface = if interface_mode {
        entry.stage3_0.as_ref().and_then(|s| {
            s.interface_filters.as_ref().and_then(|f| {
                let area = f.area.as_ref().map(|a| a.interface_area)?;
                let density = f.contact_density.as_ref().map(|c| c.contact_density)?;
                Some(InterfaceSummary {
                    area,
                    contact_density: density,
                })
            })
        })
    } else {
        None
    };

    let mut reject_reasons = collect_root_reject_reasons(entry, interface_mode);
    if reject_reasons.iter().any(|r| r.starts_with("topology:")) {
        reject_reasons.retain(|r| !r.starts_with("secondary:"));
    }
    if reject_reasons.len() > 35 {
        reject_reasons.truncate(35);
    }

    let verdict = if entry.reject {
        if entry.salvage_ready_count.unwrap_or(0) > 0 {
            "STABILIZABLE"
        } else {
            "REJECT"
        }
    } else {
        "PASS"
    }
    .to_string();

    let recommended_action = derive_recommended_action(entry);

    ShortReport {
        schema_version: 1,
        verdict,
        reject_reasons,
        recommended_action,
        length,
        chains,
        rg_ratio,
        largest_component_fraction,
        fragment_count,
        severe_clashes,
        unsatisfied_polar,
        ss,
        confidence,
        salvage,
        interface,
    }
}

#[cfg(test)]
mod tests {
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
}

fn collect_root_reject_reasons(entry: &crate::core::RunEntry, interface_mode: bool) -> Vec<String> {
    let mut raw = Vec::new();
    if let Some(reason) = entry.reject_reason.as_ref() {
        raw.push(reason.clone());
    }
    if let Some(geom) = entry.stage1_geom.as_ref() {
        raw.extend(geom.geometry.reject_reasons.iter().cloned());
    }
    if let Some(topo) = entry.stage2_topology_sanity.as_ref() {
        raw.extend(topo.topology.reject_reasons.iter().cloned());
    }
    if let Some(conf) = entry.stage2_confidence.as_ref() {
        raw.extend(conf.confidence.reject_reasons.iter().cloned());
    }
    if let Some(gen_stage) = entry.stage2_generative.as_ref() {
        raw.extend(gen_stage.sanity.reject_reasons.iter().cloned());
    }
    if interface_mode {
        if let Some(interface) = entry.stage3_0.as_ref() {
            if let Some(filters) = interface.interface_filters.as_ref() {
                raw.extend(filters.reject_reasons.iter().cloned());
            }
        }
    }

    let mut best: HashMap<&'static str, (u8, String)> = HashMap::new();
    for reason in raw {
        if let Some((category, rank, code)) = map_reason(&reason, interface_mode) {
            let entry = best.entry(category).or_insert((rank, code.clone()));
            if rank < entry.0 {
                *entry = (rank, code);
            }
        }
    }

    let mut sorted: Vec<(u8, String)> = best.values().cloned().collect();
    sorted.sort_by_key(|(rank, _)| *rank);
    let mut out = Vec::new();
    let mut seen = HashSet::new();
    for (_, code) in sorted {
        if seen.insert(code.clone()) {
            out.push(code);
        }
    }
    out
}

fn derive_recommended_action(entry: &crate::core::RunEntry) -> String {
    if entry
        .salvage_candidates
        .as_ref()
        .map(|c| !c.is_empty())
        .unwrap_or(false)
    {
        return "salvage".to_string();
    }
    if let Some(action) = entry.recommended_action.as_deref() {
        return match action {
            "loop_redesign" => "stabilize".to_string(),
            "redesign_interface" => "redesign_interface".to_string(),
            "salvage" => "salvage".to_string(),
            "discard" => "discard".to_string(),
            _ => "discard".to_string(),
        };
    }

    if entry.reject {
        return "discard".to_string();
    }

    "discard".to_string()
}

fn estimate_rg_ratio(length: usize, rg: f32) -> f32 {
    if length == 0 {
        return 0.0;
    }
    let cfg = StructureTopologyConfig::default();
    let expected = cfg.rg_a * (length as f32).powf(cfg.rg_b);
    if expected > 0.0 { rg / expected } else { 0.0 }
}

fn map_reason(reason: &str, interface_mode: bool) -> Option<(&'static str, u8, String)> {
    let (category, rank, code) = match reason {
        "too_many_broken_bonds" => ("geometry", 0, "geometry:broken_bonds"),
        "steric_clashes:too_many_severe" => ("geometry", 1, "geometry:severe_clashes"),
        "steric_clashes:too_many" => ("geometry", 2, "geometry:clashes"),
        "backbone_geometry:outliers" => ("geometry", 3, "geometry:backbone_outliers"),
        "unsatisfied_polar:too_many" => ("geometry", 4, "geometry:unsatisfied_polar"),
        "packing_density:too_loose" => ("packing", 5, "packing:too_loose"),
        "approx_hbonds:too_few" => ("geometry", 6, "geometry:too_few_hbonds"),
        "rg:too_large" => ("rg", 7, "rg:too_large"),
        "rg:too_small" => ("rg", 7, "rg:too_small"),
        "rg_out_of_range" => ("rg", 7, "rg:out_of_range"),
        "low_contact_density" => ("topology", 8, "topology:low_contacts"),
        "too_many_fragments" | "fragment_too_small" => ("topology", 9, "topology:fragmented"),
        "volume_too_large" => ("topology", 10, "topology:expanded"),
        "contact_map:insufficient_long_range" => {
            ("topology", 11, "topology:insufficient_long_range")
        }
        "fold_integrity:disconnected" => ("topology", 9, "topology:fragmented"),
        "loop_fraction_high" => ("secondary", 12, "secondary:loop_fraction_high"),
        "no_secondary_structure" => ("secondary", 12, "secondary:missing"),
        "no_helix_loop_helix" => ("secondary", 13, "secondary:hlh_missing"),
        "secondary_structure:composition_out_of_range" => {
            ("secondary", 12, "secondary:composition")
        }
        "secondary_structure:fragmented" => ("secondary", 13, "secondary:fragmented"),
        "confidence:core_low" => ("confidence", 2, "confidence:core_low"),
        "confidence:mean_low" | "confidence:too_many_low_regions" => {
            ("confidence", 4, "confidence:low")
        }
        "pae:global_uncertain" => ("confidence", 5, "confidence:low"),
        "pae:interface_uncertain" => {
            if interface_mode {
                ("confidence", 5, "confidence:interface_uncertain")
            } else {
                return None;
            }
        }
        "gen_sanity:hydrophobic_patch" => ("surface", 6, "surface:hydrophobic_patch"),
        "gen_sanity:ss_mismatch" => ("secondary", 12, "secondary:ss_mismatch"),
        "gen_sanity:length_mismatch" => ("topology", 9, "topology:length_mismatch"),
        "gen_sanity:topology_mismatch" => ("topology", 9, "topology:topology_mismatch"),
        "gen_sanity:motif_broken" => ("motif", 6, "motif:broken"),
        "gen_sanity:too_many_clashes" => return None,
        "interface_area:too_small" => {
            if interface_mode {
                ("interface", 6, "interface:area_too_small")
            } else {
                return None;
            }
        }
        "interface_contact_density:too_low" => {
            if interface_mode {
                ("interface", 6, "interface:contact_density_low")
            } else {
                return None;
            }
        }
        "interface_polar:unsatisfied" => {
            if interface_mode {
                ("interface", 6, "interface:unsatisfied_polar")
            } else {
                return None;
            }
        }
        "interface_shape:poor_fit" => {
            if interface_mode {
                ("interface", 6, "interface:poor_fit")
            } else {
                return None;
            }
        }
        "interface_energy:unfavorable" => {
            if interface_mode {
                ("interface", 6, "interface:unfavorable")
            } else {
                return None;
            }
        }
        "bad_region_too_long" => ("geometry", 5, "geometry:bad_region"),
        _ => return None,
    };
    Some((category, rank, code.to_string()))
}
