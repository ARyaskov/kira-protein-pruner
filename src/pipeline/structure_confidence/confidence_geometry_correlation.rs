use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::geometry::GeometryReport;
use crate::pipeline::structure_confidence::StructureConfidenceConfig;

const ANOMALY_NEIGHBOR_DIST: f32 = 10.0;
const ANOMALY_NEIGHBOR_MIN: usize = 6;

#[derive(Debug, Serialize, Clone)]
pub struct CorrelationReport {
    pub anomalies_total: usize,
    pub anomalies_in_low_conf: usize,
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

    for i in 0..protein.n_res {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        let neighbors = local_contacts(protein, mask, i, ANOMALY_NEIGHBOR_DIST);
        if neighbors < ANOMALY_NEIGHBOR_MIN {
            anomalies_total += 1;
            let v = plddt.get(i).copied().unwrap_or(f32::NAN);
            if v.is_finite() && v < cfg.low_threshold {
                anomalies_in_low += 1;
            }
        }
    }

    let corr = if anomalies_total == 0 {
        1.0
    } else {
        anomalies_in_low as f32 / anomalies_total as f32
    };

    let mut passes = true;
    let mut reject_code = None;
    if cfg.enable_correlation_gate && corr >= cfg.corr_min {
        passes = false;
        reject_code = Some("confidence_geometry:aligned_failures".to_string());
    }

    CorrelationReport {
        anomalies_total,
        anomalies_in_low_conf: anomalies_in_low,
        corr_score: corr,
        passes_thresholds: passes,
        reject_code,
    }
}

fn local_contacts(protein: &Protein, mask: &[u8], idx: usize, radius: f32) -> usize {
    crate::core::simd::local_contacts::count_local_contacts_same_chain(protein, mask, idx, radius)
}
