use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::interface::InterfaceReport;
use crate::pipeline::structure_confidence::{PAE, StructureConfidenceConfig};

#[derive(Debug, Serialize, Clone)]
pub struct PaeReport {
    pub mean_pae_total: f32,
    pub mean_pae_interface: f32,
    pub high_pae_fraction: f32,
    pub passes_thresholds: bool,
    pub reject_code: Option<String>,
}

pub fn compute_pae_consistency(
    protein: &Protein,
    mask: &[u8],
    pae: &PAE,
    _interface_report: Option<&InterfaceReport>,
    cfg: &StructureConfidenceConfig,
) -> PaeReport {
    if pae.n == 0 || pae.values.len() < pae.n * pae.n {
        return PaeReport {
            mean_pae_total: 0.0,
            mean_pae_interface: 0.0,
            high_pae_fraction: 0.0,
            passes_thresholds: true,
            reject_code: None,
        };
    }

    let n = pae.n.min(protein.n_res);
    let mut total_sum = 0.0f32;
    let mut total_count = 0usize;
    let mut high_count = 0usize;
    let mut interface_sum = 0.0f32;
    let mut interface_count = 0usize;

    for i in 0..n {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        let chain_i = protein.chain_id[i];
        for j in 0..n {
            if i == j {
                continue;
            }
            if mask.get(j).copied().unwrap_or(1) != 0 {
                continue;
            }
            let value = pae.values[i * pae.n + j];
            total_sum += value;
            total_count += 1;
            if value > cfg.pae_high_threshold {
                high_count += 1;
            }
            if protein.chain_id[j] != chain_i {
                interface_sum += value;
                interface_count += 1;
            }
        }
    }

    let total_count_f = total_count.max(1) as f32;
    let mean_pae_total = total_sum / total_count_f;
    let high_fraction = high_count as f32 / total_count_f;
    let mean_pae_interface = if interface_count > 0 {
        interface_sum / interface_count as f32
    } else {
        0.0
    };

    let mut passes = true;
    let mut reject_code = None;
    if interface_count > 0 && mean_pae_interface > cfg.pae_interface_max {
        passes = false;
        reject_code = Some("pae:interface_uncertain".to_string());
    } else if mean_pae_total > cfg.pae_total_max || high_fraction > cfg.pae_high_fraction_max {
        passes = false;
        reject_code = Some("pae:global_uncertain".to_string());
    }

    PaeReport {
        mean_pae_total,
        mean_pae_interface,
        high_pae_fraction: high_fraction,
        passes_thresholds: passes,
        reject_code,
    }
}
