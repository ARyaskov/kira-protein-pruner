//! Sequence-based net-charge and isoelectric-point proxy.
//!
//! Sums basic vs acidic residues at neutral pH to estimate net charge and
//! its density. Very imbalanced charge (|net| > 10 % of length, or absolute
//! |net| > 30 for sub-300-residue designs) correlates with low solubility
//! and aggregation in therapeutic / scaffold contexts.
//!
//! Counts:
//!   * R, K           — +1 each (Arg, Lys)
//!   * H              — +0.1 (half-protonated at pH 7.4; rounded to 0 by default)
//!   * D, E           — −1 each (Asp, Glu)
//!
//! This is a sequence-level filter; no coordinates required.

use serde::Serialize;

use crate::core::Protein;

#[derive(Debug, Serialize, Clone, Default)]
pub struct NetChargeReport {
    pub positive_count: usize,
    pub negative_count: usize,
    /// Net charge at neutral pH, ignoring H (rounded).
    pub net_charge: i32,
    /// |net_charge| / length — proxy for charge density.
    pub charge_density: f32,
    /// True if the design fails the configured charge-density gate.
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct NetChargeConfig {
    pub enable: bool,
    /// Reject if `|net_charge| / length > max_charge_density_fraction`.
    /// Default 0.10 — derived residues at pH 7.4 rarely exceed 10 % in
    /// well-behaved soluble proteins (Schwartz, Ting & King 2001).
    pub max_charge_density_fraction: f32,
    /// Absolute cap regardless of length — for short peptides, density alone
    /// is too noisy. Reject if `|net_charge| > max_absolute`.
    pub max_absolute: i32,
}

impl Default for NetChargeConfig {
    fn default() -> Self {
        Self {
            enable: true,
            max_charge_density_fraction: 0.10,
            max_absolute: 30,
        }
    }
}

pub fn compute_net_charge(
    protein: &Protein,
    mask: &[u8],
    cfg: &NetChargeConfig,
) -> NetChargeReport {
    let n = protein.n_res;
    if n == 0 {
        return NetChargeReport::default();
    }
    let mut pos = 0usize;
    let mut neg = 0usize;
    let mut counted = 0usize;
    for i in 0..n {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        counted += 1;
        match protein.aa[i] {
            8 | 14 => pos += 1,
            2 | 3 => neg += 1,
            _ => {}
        }
    }
    let net = pos as i32 - neg as i32;
    let density = if counted > 0 {
        net.unsigned_abs() as f32 / counted as f32
    } else {
        0.0
    };

    let mut passes = true;
    let mut reject_reason = None;
    if cfg.enable && counted > 0 {
        if net.abs() > cfg.max_absolute {
            passes = false;
            reject_reason = Some("net_charge:absolute_too_high".to_string());
        } else if density > cfg.max_charge_density_fraction {
            passes = false;
            reject_reason = Some("net_charge:density_too_high".to_string());
        }
    }

    NetChargeReport {
        positive_count: pos,
        negative_count: neg,
        net_charge: net,
        charge_density: density,
        passes_thresholds: passes,
        reject_reason,
    }
}

#[cfg(test)]
#[path = "net_charge_tests.rs"]
mod tests;
