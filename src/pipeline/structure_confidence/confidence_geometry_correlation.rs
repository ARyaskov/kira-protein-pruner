use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::geometry::GeometryReport;
use crate::pipeline::structure_confidence::StructureConfidenceConfig;

const ANOMALY_NEIGHBOR_DIST: f32 = 10.0;
const ANOMALY_NEIGHBOR_MIN: usize = 6;

#[derive(Debug, Serialize, Clone)]
pub struct CorrelationReport {
    /// Number of residues flagged by the geometry stage as "anomalous"
    /// (here proxied by under-packed neighbourhood: < 6 neighbours within 10 Å).
    pub anomalies_total: usize,
    /// Subset of anomalies where the predictor honestly reports low pLDDT.
    /// These are **expected** disagreements between geometry and confidence:
    /// the model knows it's unsure, and the geometry is messy.
    pub anomalies_in_low_conf: usize,
    /// Subset of anomalies where the predictor reports HIGH pLDDT despite
    /// bad geometry — these are silent failure modes (model is over-confident
    /// in a wrong answer) and the most informative signal for rejecting AF/Rosetta
    /// outputs.
    pub anomalies_in_high_conf: usize,
    /// Fraction of anomalies that the predictor correctly flagged with low pLDDT
    /// (geometry / confidence agreement). High values (→1.0) are GOOD: the model
    /// self-diagnoses correctly. Low values (→0.0) are BAD: confidence and
    /// geometry disagree, the model is over-confident in broken regions.
    pub agreement_fraction: f32,
    /// Fraction of anomalies hiding inside high-confidence regions. High values
    /// (→1.0) are BAD: silent over-confidence. This is what the gate triggers on.
    pub overconfidence_fraction: f32,
    /// Backward-compat alias of `agreement_fraction`. Deprecated — use the
    /// explicit names above.
    pub corr_score: f32,
    pub passes_thresholds: bool,
    pub reject_code: Option<String>,
}

pub fn compute_confidence_geometry_correlation(
    protein: &Protein,
    mask: &[u8],
    plddt: &[f32],
    _geometry: &GeometryReport,
    cfg: &StructureConfidenceConfig,
) -> CorrelationReport {
    let mut anomalies_total = 0usize;
    let mut anomalies_in_low = 0usize;
    let mut anomalies_in_high = 0usize;

    let high_confidence_threshold = cfg.low_threshold.max(70.0);

    for i in 0..protein.n_res {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        let neighbors = local_contacts(protein, mask, i, ANOMALY_NEIGHBOR_DIST);
        if neighbors < ANOMALY_NEIGHBOR_MIN {
            anomalies_total += 1;
            let v = plddt.get(i).copied().unwrap_or(f32::NAN);
            if v.is_finite() {
                if v < cfg.low_threshold {
                    anomalies_in_low += 1;
                } else if v >= high_confidence_threshold {
                    anomalies_in_high += 1;
                }
            }
        }
    }

    let (agreement, overconfidence) = if anomalies_total == 0 {
        (1.0, 0.0)
    } else {
        (
            anomalies_in_low as f32 / anomalies_total as f32,
            anomalies_in_high as f32 / anomalies_total as f32,
        )
    };


    let mut passes = true;
    let mut reject_code = None;
    if cfg.enable_correlation_gate
        && anomalies_total > 0
        && agreement < cfg.corr_min
    {
        passes = false;
        reject_code = Some("confidence_geometry:overconfident_in_anomalies".to_string());
    }

    CorrelationReport {
        anomalies_total,
        anomalies_in_low_conf: anomalies_in_low,
        anomalies_in_high_conf: anomalies_in_high,
        agreement_fraction: agreement,
        overconfidence_fraction: overconfidence,
        corr_score: agreement,
        passes_thresholds: passes,
        reject_code,
    }
}

fn local_contacts(protein: &Protein, mask: &[u8], idx: usize, radius: f32) -> usize {
    crate::core::simd::local_contacts::count_local_contacts_same_chain(protein, mask, idx, radius)
}
