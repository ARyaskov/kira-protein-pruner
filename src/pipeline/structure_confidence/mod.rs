pub mod confidence_geometry_correlation;
pub mod pae_consistency;
pub mod pae_domains;
pub mod plddt_thresholding;
pub mod reject_reasons;
pub mod stage;

#[cfg(test)]
mod tests;

use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::geometry::GeometryReport;
use crate::pipeline::interface::InterfaceReport;

#[derive(Debug, Clone)]
pub struct StructureConfidenceConfig {
    pub enable_stage: bool,
    pub mean_min: f32,
    pub core_mean_min: f32,
    pub low_threshold: f32,
    pub core_low_fraction_max: f32,
    pub pae_total_max: f32,
    pub pae_interface_max: f32,
    pub pae_high_threshold: f32,
    pub pae_high_fraction_max: f32,
    pub enable_correlation_gate: bool,
    pub corr_min: f32,
    /// AlphaFold3-style PAE-based domain decomposition. Opt-in: requires a
    /// PAE sidecar. See `pae_domains` module.
    pub pae_domains: pae_domains::PaeDomainConfig,
}

impl Default for StructureConfidenceConfig {
    fn default() -> Self {
        Self {
            enable_stage: false,
            mean_min: 70.0,
            core_mean_min: 80.0,
            low_threshold: 50.0,
            core_low_fraction_max: 0.20,
            pae_total_max: 12.0,
            pae_interface_max: 8.0,
            pae_high_threshold: 15.0,
            pae_high_fraction_max: 0.30,
            enable_correlation_gate: false,
            corr_min: 0.5,
            pae_domains: pae_domains::PaeDomainConfig::default(),
        }
    }
}

#[derive(Debug, Clone)]
pub struct PAE {
    pub n: usize,
    pub values: Vec<f32>,
}

#[derive(Debug, Clone, Default)]
pub struct StructureConfidenceInputs {
    pub plddt: Option<Vec<f32>>,
    pub pae: Option<PAE>,
}

#[derive(Debug, Serialize, Clone, Default)]
pub struct StructureConfidenceReport {
    pub plddt: Option<plddt_thresholding::PlddtReport>,
    pub pae: Option<pae_consistency::PaeReport>,
    pub correlation: Option<confidence_geometry_correlation::CorrelationReport>,
    /// AF3-style PAE-based domain decomposition. Present only when a PAE
    /// sidecar was supplied and `pae_domains.enable` was set.
    pub pae_domains: Option<pae_domains::PaeDomainReport>,
    pub reject_reasons: Vec<String>,
    pub reject_summary: Option<String>,
    pub passes_thresholds: bool,
}

pub fn run_structure_confidence_stage(
    protein: &Protein,
    mask: &[u8],
    geometry_report: Option<&GeometryReport>,
    interface_report: Option<&InterfaceReport>,
    inputs: &StructureConfidenceInputs,
    cfg: &StructureConfidenceConfig,
) -> StructureConfidenceReport {
    let mut report = StructureConfidenceReport::default();
    let mut reject_reasons = Vec::new();
    let mut passes = true;

    let plddt = inputs
        .plddt
        .as_ref()
        .and_then(|vals| {
            if vals.len() >= protein.n_res {
                Some(vals[..protein.n_res].to_vec())
            } else if vals.len() == protein.n_res {
                Some(vals.clone())
            } else {
                None
            }
        })
        .or_else(|| protein.plddt_slice().map(|p| p.to_vec()))
        // A vector with no finite value carries no information: treat it as
        // absent rather than as "mean 0.0", which would reject the structure
        // for having no confidence data at all.
        .filter(|vals| vals.iter().any(|v| v.is_finite()));

    if let Some(plddt_vals) = plddt.as_ref() {
        let plddt_report =
            plddt_thresholding::compute_plddt_thresholding(protein, mask, plddt_vals, cfg);
        if let Some(code) = plddt_report.reject_code.clone() {
            passes = false;
            reject_reasons.push(code);
        }
        report.plddt = Some(plddt_report);
    }

    if let Some(pae) = inputs.pae.as_ref() {
        let pae_report =
            pae_consistency::compute_pae_consistency(protein, mask, pae, interface_report, cfg);
        if let Some(code) = pae_report.reject_code.clone() {
            passes = false;
            reject_reasons.push(code);
        }
        report.pae = Some(pae_report);

        if cfg.pae_domains.enable {
            let dom_report = pae_domains::compute_pae_domains(pae, &cfg.pae_domains);
            if let Some(code) = dom_report.reject_reason.clone() {
                passes = false;
                reject_reasons.push(code);
            }
            report.pae_domains = Some(dom_report);
        }
    }

    if let (Some(plddt_vals), Some(geom)) = (plddt.as_ref(), geometry_report) {
        let corr_report = confidence_geometry_correlation::compute_confidence_geometry_correlation(
            protein, mask, plddt_vals, geom, cfg,
        );
        if let Some(code) = corr_report.reject_code.clone() {
            passes = false;
            reject_reasons.push(code);
        }
        report.correlation = Some(corr_report);
    }

    let derived = reject_reasons::derive_reject_reasons(
        protein,
        mask,
        plddt.as_ref().map(|v| v.as_slice()),
        &report,
    );
    if let Some(summary) = derived.summary {
        report.reject_summary = Some(summary);
    }
    if !derived.codes.is_empty() {
        reject_reasons.extend(derived.codes);
    }

    report.reject_reasons = reject_reasons;
    report.passes_thresholds = passes;
    report
}
