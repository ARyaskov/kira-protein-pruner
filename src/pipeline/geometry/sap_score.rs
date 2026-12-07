//! Spatial Aggregation Propensity (SAP).
//!
//! Chennamsetty et al. 2009 (PNAS 106:11937) and Lauer et al. 2012
//! (J. Pharm. Sci. 101:102) define SAP at a point as the exposure-weighted
//! hydrophobicity of everything within a radius:
//!
//! ```text
//! SAP(i) = Σ_{j : |x_j − x_i| ≤ R}  ( SAA_j / SAA_j,fully exposed ) · H(aa_j)
//! ```
//!
//! The ratio is the *relative* solvent-accessible area, and it is what makes
//! SAP a surface property: a hydrophobic residue buried in the core
//! contributes nothing. This module computes that ratio with the
//! Shrake–Rupley code in `core::sasa` on backbone + virtual CB. The earlier
//! version stood in a neighbour count for the area — `1 − n/16` with an
//! uncalibrated saturation constant — and existed in two copies.
//!
//! Scope: the original sums over side-chain atoms; with no side chains
//! parsed, this is one term per residue centred on CB, so the absolute scale
//! differs from the published one and the thresholds are calibrated on
//! measured structures rather than copied from the paper.
//!
//! Hydrophobicity scale: Black & Mould 1991, normalised to Phe = 1, Arg = 0,
//! as in the original work.

use serde::Serialize;

use crate::core::Protein;
use crate::core::cell_list::CellList;

/// Black & Mould 1991 normalised hydrophobicity, indexed by `Protein::aa`
/// (0..=19 in the pipeline's convention, 20 = unknown).
const HYDROPHOBICITY_BLACK_MOULD: [f32; 21] = [
    0.616, // A
    0.680, // C
    0.028, // D
    0.043, // E
    1.000, // F
    0.501, // G
    0.165, // H
    0.943, // I
    0.283, // K
    0.943, // L
    0.738, // M
    0.236, // N
    0.711, // P
    0.251, // Q
    0.000, // R
    0.359, // S
    0.450, // T
    0.825, // V
    0.878, // W
    0.880, // Y
    0.500, // unknown
];

#[derive(Debug, Serialize, Clone, Default)]
pub struct SapScoreReport {
    pub max_sap: f32,
    /// Mean over the worst 10 % of residues: a patch measure.
    pub mean_sap_top10: f32,
    /// Residues with SAP above `high_threshold`.
    pub sap_high_count: usize,
    /// `sap_high_count / residues evaluated`; the length-independent form.
    pub sap_high_fraction: f32,
    /// Up to five residues with the highest SAP, internal indices.
    pub worst_residues: Vec<usize>,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct SapConfig {
    pub enable: bool,
    /// Radius of the sum, Å, measured between CB atoms (CA for glycine).
    pub radius: f32,
    /// Reject if `max_sap` exceeds this.
    pub max_sap_threshold: f32,
    /// Per-residue value above which a residue counts as high-SAP.
    pub high_threshold: f32,
    /// Reject if the fraction of high-SAP residues exceeds this. A fraction,
    /// not a count: a count would reject every large structure.
    pub max_high_fraction: f32,
}

impl Default for SapConfig {
    fn default() -> Self {
        Self {
            enable: true,
            radius: 10.0,
            // Calibration, backbone + CB, relative SASA, R = 10 Å:
            //                                  max    frac > 1.5
            //   1AKI lysozyme, X-ray 1.5 Å     1.48   0.000
            //   6VSB spike trimer, cryo-EM     1.76   0.015
            //   1AKI with every residue → Leu  2.34   0.457   (control)
            // The all-leucine surface is the failure mode SAP exists to
            // catch; the natives sit clear of both gates with margin.
            max_sap_threshold: 2.0,
            high_threshold: 1.5,
            max_high_fraction: 0.10,
        }
    }
}

/// Per-residue SAP for every unmasked residue (0 for masked or CB-less).
pub fn sap_per_residue(protein: &Protein, mask: &[u8], radius: f32) -> Vec<f32> {
    let n = protein.n_res;
    let mut sap = vec![0.0f32; n];
    if n == 0 || mask.len() != n {
        return sap;
    }
    let sasa = crate::core::sasa::compute(protein, mask);

    // Anchor: CB, or CA for glycine / missing CB.
    let mut ax = vec![f32::NAN; n];
    let mut ay = vec![f32::NAN; n];
    let mut az = vec![f32::NAN; n];
    for i in 0..n {
        if mask[i] != 0 {
            continue;
        }
        let (x, y, z) = if protein.cb_x.len() == n && !protein.cb_x[i].is_nan() {
            (protein.cb_x[i], protein.cb_y[i], protein.cb_z[i])
        } else {
            (protein.ca_x[i], protein.ca_y[i], protein.ca_z[i])
        };
        if x.is_nan() {
            continue;
        }
        ax[i] = x;
        ay[i] = y;
        az[i] = z;
    }
    let cells = CellList::build(&ax, &ay, &az, |_| true, radius);

    // The sum runs over the cell list in its fixed neighbour order, so the
    // f32 accumulation is the same for the same input.
    let r2 = radius * radius;
    for i in 0..n {
        if ax[i].is_nan() {
            continue;
        }
        let mut sum = 0.0f32;
        cells.for_each_candidate(ax[i], ay[i], az[i], |p, d2| {
            if d2 > r2 {
                return;
            }
            let j = cells.idx[p] as usize;
            let rsa = sasa.relative_sasa[j];
            if !rsa.is_finite() {
                return;
            }
            let aa = protein.aa.get(j).copied().unwrap_or(20) as usize;
            sum += rsa * HYDROPHOBICITY_BLACK_MOULD[aa.min(20)];
        });
        sap[i] = sum;
    }
    sap
}

/// Per-residue SAP with the default radius and no mask, for the
/// per-residue feature table.
pub fn compute_per_residue_sap(protein: &Protein) -> Vec<f32> {
    let mask = vec![0u8; protein.n_res];
    sap_per_residue(protein, &mask, SapConfig::default().radius)
}

pub fn compute_sap_score(protein: &Protein, mask: &[u8], cfg: &SapConfig) -> SapScoreReport {
    let n = protein.n_res;
    if n < 3 || mask.len() != n {
        return SapScoreReport::default();
    }
    let sap = sap_per_residue(protein, mask, cfg.radius);

    let mut scored: Vec<(f32, usize)> = (0..n)
        .filter(|&i| mask[i] == 0)
        .map(|i| (sap[i], i))
        .collect();
    if scored.is_empty() {
        return SapScoreReport::default();
    }
    scored.sort_by(|a, b| b.0.total_cmp(&a.0));

    let max_sap = scored[0].0;
    let sap_high_count = scored
        .iter()
        .filter(|(v, _)| *v > cfg.high_threshold)
        .count();
    let sap_high_fraction = sap_high_count as f32 / scored.len() as f32;
    let top10 = (scored.len() / 10).max(1);
    let mean_sap_top10 = scored.iter().take(top10).map(|(v, _)| *v).sum::<f32>() / top10 as f32;
    let worst_residues: Vec<usize> = scored.iter().take(5).map(|(_, i)| *i).collect();

    let mut passes = true;
    let mut reject_reason = None;
    if cfg.enable {
        if max_sap > cfg.max_sap_threshold {
            passes = false;
            reject_reason = Some("sap_score:max_too_high".to_string());
        } else if sap_high_fraction > cfg.max_high_fraction {
            passes = false;
            reject_reason = Some("sap_score:too_many_high".to_string());
        }
    }

    SapScoreReport {
        max_sap,
        mean_sap_top10,
        sap_high_count,
        sap_high_fraction,
        worst_residues,
        passes_thresholds: passes,
        reject_reason,
    }
}

#[cfg(test)]
#[path = "sap_score_tests.rs"]
mod tests;
