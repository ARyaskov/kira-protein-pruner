use serde::Serialize;
use std::collections::{HashMap, HashSet};

use crate::core::{Batch, RunReport};

#[derive(Debug, Serialize)]
pub struct ShortReport {
    pub schema_version: u32,
    /// Input path as given on the command line.
    pub input: String,
    pub crate_version: &'static str,
    /// SHA-256 of the input file, when it could be read back for hashing.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub input_sha256: Option<String>,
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

/// Short report for the first entry of the run.
pub fn build_short_report(full: &RunReport, batch: &Batch, interface_mode: bool) -> ShortReport {
    build_short_report_for(full, batch, 0, interface_mode)
}

/// Short report for entry `idx` of a batch run.
pub fn build_short_report_for(
    full: &RunReport,
    batch: &Batch,
    idx: usize,
    interface_mode: bool,
) -> ShortReport {
    let entry = full
        .entries
        .get(idx)
        .expect("short report requires an entry");
    let protein = batch.items.get(idx).map(|item| item.protein());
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

    // Per-chain value: 1.0 means no chain is broken. The assembly-wide
    // fraction is capped at 1/n_chains and would mislead for a multimer.
    let largest_component_fraction = entry
        .stage2
        .as_ref()
        .map(|s| s.min_chain_intact_fraction)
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
        input: entry.input.clone(),
        crate_version: env!("CARGO_PKG_VERSION"),
        input_sha256: full
            .provenance
            .as_ref()
            .and_then(|p| p.inputs.get(idx))
            .and_then(|i| i.sha256.clone()),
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
#[path = "short_report_tests.rs"]
mod tests;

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
    // A salvage candidate is one contiguous segment of one chain, so the
    // single-chain law applies directly. Same law as every other stage.
    let expected = crate::core::expected_rg(length);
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

        // Geometry defects that used to vanish from the short report.
        "cb_clashes:too_many_severe" => ("geometry", 1, "geometry:severe_clashes"),
        "cb_clashes:too_many" => ("geometry", 2, "geometry:clashes"),
        "steric_clashes:inter_chain" => ("geometry", 1, "geometry:inter_chain_clashes"),
        "steric_clashes:collapsed_region" => ("geometry", 1, "geometry:collapsed_region"),
        "backbone_geometry:no_complete_residues" => {
            ("geometry", 0, "geometry:no_complete_residues")
        }
        "ramachandran:too_many_outliers" => ("geometry", 3, "geometry:rama_outliers"),
        "ramachandran:favored_too_low" => ("geometry", 3, "geometry:rama_favored_low"),
        "ramachandran:cis_non_pro" => ("geometry", 3, "geometry:cis_non_pro"),
        "ramachandran:omega_non_planar" => ("geometry", 3, "geometry:omega_non_planar"),
        "knot:non_trivial" => ("topology", 8, "topology:knot"),

        // Developability and sequence-level liabilities.
        "sap_score:max_too_high" | "sap_score:too_many_high" => {
            ("surface", 6, "surface:aggregation_prone")
        }
        "net_charge:absolute_too_high" | "net_charge:density_too_high" => {
            ("charge", 6, "charge:imbalanced")
        }

        // Design-liability filters; only reachable with --design-mode.
        "cysteine:free_unpaired" | "cysteine:odd_count" => ("design", 14, "design:cysteine"),
        "terminal_tail:too_long" | "terminal_tail:low_plddt_run" => {
            ("design", 14, "design:terminal_tail")
        }
        "terminal_ss:unstable_terminal_segment" => ("design", 14, "design:terminal_unstable"),
        "buried_charges:unpaired" => ("design", 14, "design:buried_charge"),
        "aggregation:hydrophobic_stretches" | "aggregation:low_complexity" => {
            ("design", 14, "design:aggregation_stretch")
        }
        "loose_core:loose_packing" => ("packing", 5, "packing:loose_core"),
        "domain_compactness:expanded" => ("rg", 7, "rg:domain_expanded"),
        "local_strain:multiple_axes" => ("geometry", 3, "geometry:local_strain"),
        "plddt_reu:overconfident_bad_energy" => ("confidence", 5, "confidence:energy_conflict"),
        "confidence_geometry:overconfident_in_anomalies" => {
            ("confidence", 5, "confidence:geometry_conflict")
        }

        // Derived summaries from `structure_confidence::reject_reasons`;
        // each restates a primary confidence code that is already mapped
        // above, so they are dropped rather than shown twice.
        "reject:global_low_confidence"
        | "reject:unstable_core"
        | "reject:flexible_tail"
        | "reject:uncertain_interface"
        | "reject:aligned_failures" => return None,

        // Anything still unmapped surfaces under its own prefix rather than
        // disappearing. A short report that says REJECT with no reason is
        // worse than an unfamiliar code.
        other => return Some(fallback_reason(other)),
    };
    Some((category, rank, code.to_string()))
}

/// Category and code for a reject reason with no explicit mapping: the part
/// before the colon becomes the category, the whole string the code, and the
/// rank sits below every known reason so a mapped one always wins its
/// category.
fn fallback_reason(reason: &str) -> (&'static str, u8, String) {
    ("other", 30, format!("other:{reason}"))
}
