//! Sequence-based net-charge and isoelectric-point proxy.
//!
//! Sums basic vs acidic residues at neutral pH to estimate net charge and
//! its density. Very imbalanced charge (|net| > 10 % of length, or absolute
//! |net| > 30 for sub-300-residue designs) correlates with low solubility
//! and aggregation in therapeutic / scaffold contexts.
//!
//! Counts:
//!   * R, K           — +1 each (Arg, Lys)
//!   * H              — +`HIS_CHARGE` each (Henderson–Hasselbalch with
//!                      pKa 6.0 at pH 7 gives 0.09; 0.1 is used)
//!   * D, E           — −1 each (Asp, Glu)
//!
//! `net_charge` is the sum rounded to the nearest integer; `net_charge_ph7`
//! keeps the fraction, and the gates use it, so a His-tag or a His-rich
//! design counts the way the table above says it does.
//!
//! This is a sequence-level filter; no coordinates required.

use serde::Serialize;

use crate::core::Protein;

#[derive(Debug, Serialize, Clone, Default)]
pub struct NetChargeReport {
    pub positive_count: usize,
    pub negative_count: usize,
    pub histidine_count: usize,
    /// Net charge at pH 7 with histidine at `HIS_CHARGE`, rounded to the
    /// nearest integer.
    pub net_charge: i32,
    /// The same sum before rounding.
    pub net_charge_ph7: f32,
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

/// Fractional charge of one histidine at pH 7.
pub const HIS_CHARGE: f32 = 0.1;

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
    let mut his = 0usize;
    let mut counted = 0usize;
    for i in 0..n {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        counted += 1;
        match protein.aa[i] {
            8 | 14 => pos += 1,
            2 | 3 => neg += 1,
            6 => his += 1,
            _ => {}
        }
    }
    let net_ph7 = pos as f32 - neg as f32 + HIS_CHARGE * his as f32;
    let net = net_ph7.round() as i32;
    let density = if counted > 0 {
        net_ph7.abs() / counted as f32
    } else {
        0.0
    };

    let mut passes = true;
    let mut reject_reason = None;
    if cfg.enable && counted > 0 {
        if net_ph7.abs() > cfg.max_absolute as f32 {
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
        histidine_count: his,
        net_charge: net,
        net_charge_ph7: net_ph7,
        charge_density: density,
        passes_thresholds: passes,
        reject_reason,
    }
}

#[cfg(test)]
#[path = "net_charge_tests.rs"]
mod tests;
