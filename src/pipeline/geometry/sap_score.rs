//! Spatial Aggregation Propensity (SAP) score — Lauer et al. 2012.
//!
//! SAP per residue:
//!     SAP(i) = Σ over j within R Å of CB(i) of:
//!              SASA_proxy(j) * Hydrophobicity(aa[j])
//!
//! We use a backbone-only proxy:
//!   * `CB` is the virtual Cβ computed by `Protein::populate_cb`.
//!   * `SASA_proxy(j)` is `max(0, 1 - neighbor_count(j) / SATURATION)` —
//!      i.e. solvent exposure inverse-correlates with neighbour count in 10 Å.
//!   * Hydrophobicity scale: normalised Black & Mould 1991.
//!
//! Reported metrics:
//!   * `max_sap`        — highest per-residue SAP value (single hot residue).
//!   * `mean_sap_top10` — mean of the worst 10 % residues (cluster proxy).
//!   * `sap_high_count` — number of residues with SAP > `high_threshold`.
//!
//! Production threshold from Lauer 2012 (therapeutic mAbs): max SAP > 1.0
//! correlates with aggregation; we expose it as `cfg.max_sap_threshold`.
//!
//! Reference: Lauer T. M. et al. *Developability index: a rapid in silico
//! tool for the screening of antibody aggregation propensity*, J. Pharm. Sci.,
//! 2012, 101:102-115.

use serde::Serialize;

use crate::core::Protein;

/// Black & Mould 1991 normalised hydrophobicity scale, indexed by `Protein::aa`
/// codes (0..=19 in our convention: see `core::pdb::map_residue`).
/// Source: Black S. D., Mould D. R., *Anal. Biochem.* 1991, 193:72-82.
/// Values are normalised so Phe = 1.000, Arg = 0.000.
const HYDROPHOBICITY_BLACK_MOULD: [f32; 21] = [
    0.616,
    0.680,
    0.028,
    0.043,
    1.000,
    0.501,
    0.165,
    0.943,
    0.283,
    0.943,
    0.738,
    0.236,
    0.711,
    0.251,
    0.000,
    0.359,
    0.450,
    0.825,
    0.878,
    0.880,
    0.500,
];

/// Look-up radius for the SAP neighbour sum (Å).
const SAP_RADIUS: f32 = 10.0;
/// Cell size for grid-based neighbour lookup (Å); ≥ SAP_RADIUS so a single
/// 3×3×3 super-cell scan catches all neighbours.
const SAP_CELL: f32 = SAP_RADIUS;
/// Neighbour-count saturation: at or above this the residue is treated as
/// fully buried (SASA_proxy = 0).
const NEIGHBOR_SATURATION: f32 = 16.0;

#[derive(Debug, Serialize, Clone, Default)]
pub struct SapScoreReport {
    pub max_sap: f32,
    pub mean_sap_top10: f32,
    /// Number of residues with SAP > `high_threshold`.
    pub sap_high_count: usize,
    /// Top-K worst-SAP residue indices.
    pub worst_residues: Vec<usize>,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct SapConfig {
    pub enable: bool,
    /// Reject if `max_sap > max_sap_threshold`. Default 1.0 from Lauer 2012.
    pub max_sap_threshold: f32,
    /// Per-residue threshold to count as "high SAP".
    pub high_threshold: f32,
    /// Reject if `sap_high_count > max_high_residues`.
    pub max_high_residues: usize,
}

impl Default for SapConfig {
    fn default() -> Self {
        Self {
            enable: true,
            max_sap_threshold: 1.0,
            high_threshold: 0.5,
            max_high_residues: 20,
        }
    }
}

/// Compute the raw per-residue SAP vector without applying any reject gate.
/// Used by the per-residue feature extractor.
pub fn compute_per_residue_sap(protein: &Protein) -> Vec<f32> {
    let n = protein.n_res;
    let mut out = vec![0.0f32; n];
    if n < 3 || protein.cb_x.len() != n {
        return out;
    }
    let mask = vec![0u8; n];
    let sap = sap_per_residue_impl(protein, &mask);
    out.copy_from_slice(&sap);
    out
}

fn sap_per_residue_impl(protein: &Protein, mask: &[u8]) -> Vec<f32> {
    let n = protein.n_res;
    let mut grid: rustc_hash::FxHashMap<(i32, i32, i32), Vec<usize>> =
        rustc_hash::FxHashMap::default();
    let mut anchor_x = vec![f32::NAN; n];
    let mut anchor_y = vec![f32::NAN; n];
    let mut anchor_z = vec![f32::NAN; n];
    for i in 0..n {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        let (ax, ay, az) = if protein.cb_x[i].is_nan() {
            (protein.ca_x[i], protein.ca_y[i], protein.ca_z[i])
        } else {
            (protein.cb_x[i], protein.cb_y[i], protein.cb_z[i])
        };
        if ax.is_nan() {
            continue;
        }
        anchor_x[i] = ax;
        anchor_y[i] = ay;
        anchor_z[i] = az;
        let key = cell_key(ax, ay, az, SAP_CELL);
        grid.entry(key).or_default().push(i);
    }
    let mut neighbor_count = vec![0u32; n];
    for i in 0..n {
        if anchor_x[i].is_nan() {
            continue;
        }
        let base = cell_key(anchor_x[i], anchor_y[i], anchor_z[i], SAP_CELL);
        for (dx, dy, dz) in NEIGHBOR_CELLS {
            let key = (base.0 + dx, base.1 + dy, base.2 + dz);
            let Some(cell) = grid.get(&key) else { continue };
            for &j in cell {
                if j == i {
                    continue;
                }
                let dx = anchor_x[j] - anchor_x[i];
                let dy = anchor_y[j] - anchor_y[i];
                let dz = anchor_z[j] - anchor_z[i];
                if dx * dx + dy * dy + dz * dz <= SAP_RADIUS * SAP_RADIUS {
                    neighbor_count[i] += 1;
                }
            }
        }
    }
    let mut sap = vec![0.0f32; n];
    for i in 0..n {
        if anchor_x[i].is_nan() {
            continue;
        }
        let base = cell_key(anchor_x[i], anchor_y[i], anchor_z[i], SAP_CELL);
        let mut sum = 0.0f32;
        for (dx, dy, dz) in NEIGHBOR_CELLS {
            let key = (base.0 + dx, base.1 + dy, base.2 + dz);
            let Some(cell) = grid.get(&key) else { continue };
            for &j in cell {
                let dx = anchor_x[j] - anchor_x[i];
                let dy = anchor_y[j] - anchor_y[i];
                let dz = anchor_z[j] - anchor_z[i];
                if dx * dx + dy * dy + dz * dz <= SAP_RADIUS * SAP_RADIUS {
                    let aa_j = protein.aa.get(j).copied().unwrap_or(20) as usize;
                    let h = HYDROPHOBICITY_BLACK_MOULD[aa_j.min(20)];
                    let s = (1.0 - neighbor_count[j] as f32 / NEIGHBOR_SATURATION).max(0.0);
                    sum += h * s;
                }
            }
        }
        sap[i] = sum;
    }
    sap
}

pub fn compute_sap_score(protein: &Protein, mask: &[u8], cfg: &SapConfig) -> SapScoreReport {
    let n = protein.n_res;
    if n < 3 || protein.cb_x.len() != n {
        return SapScoreReport::default();
    }

    let mut grid: rustc_hash::FxHashMap<(i32, i32, i32), Vec<usize>> =
        rustc_hash::FxHashMap::default();
    let mut anchor_x = vec![f32::NAN; n];
    let mut anchor_y = vec![f32::NAN; n];
    let mut anchor_z = vec![f32::NAN; n];
    for i in 0..n {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        let (ax, ay, az) = if protein.cb_x[i].is_nan() {
            (protein.ca_x[i], protein.ca_y[i], protein.ca_z[i])
        } else {
            (protein.cb_x[i], protein.cb_y[i], protein.cb_z[i])
        };
        if ax.is_nan() {
            continue;
        }
        anchor_x[i] = ax;
        anchor_y[i] = ay;
        anchor_z[i] = az;
        let key = cell_key(ax, ay, az, SAP_CELL);
        grid.entry(key).or_default().push(i);
    }

    let mut neighbor_count = vec![0u32; n];
    for i in 0..n {
        if anchor_x[i].is_nan() {
            continue;
        }
        let base = cell_key(anchor_x[i], anchor_y[i], anchor_z[i], SAP_CELL);
        for (dx, dy, dz) in NEIGHBOR_CELLS {
            let key = (base.0 + dx, base.1 + dy, base.2 + dz);
            let Some(cell) = grid.get(&key) else { continue };
            for &j in cell {
                if j == i {
                    continue;
                }
                let dx = anchor_x[j] - anchor_x[i];
                let dy = anchor_y[j] - anchor_y[i];
                let dz = anchor_z[j] - anchor_z[i];
                if dx * dx + dy * dy + dz * dz <= SAP_RADIUS * SAP_RADIUS {
                    neighbor_count[i] += 1;
                }
            }
        }
    }

    let mut sap = vec![0.0f32; n];
    for i in 0..n {
        if anchor_x[i].is_nan() {
            continue;
        }
        let base = cell_key(anchor_x[i], anchor_y[i], anchor_z[i], SAP_CELL);
        let mut sum = 0.0f32;
        for (dx, dy, dz) in NEIGHBOR_CELLS {
            let key = (base.0 + dx, base.1 + dy, base.2 + dz);
            let Some(cell) = grid.get(&key) else { continue };
            for &j in cell {
                let dx = anchor_x[j] - anchor_x[i];
                let dy = anchor_y[j] - anchor_y[i];
                let dz = anchor_z[j] - anchor_z[i];
                if dx * dx + dy * dy + dz * dz <= SAP_RADIUS * SAP_RADIUS {
                    let aa_j = protein.aa.get(j).copied().unwrap_or(20) as usize;
                    let h = HYDROPHOBICITY_BLACK_MOULD[aa_j.min(20)];
                    let s = (1.0 - neighbor_count[j] as f32 / NEIGHBOR_SATURATION).max(0.0);
                    sum += h * s;
                }
            }
        }
        sap[i] = sum;
    }

    let mut max_sap = 0.0f32;
    let mut sap_high_count = 0usize;
    let mut idxs: Vec<(f32, usize)> = Vec::with_capacity(n);
    for (i, &v) in sap.iter().enumerate() {
        if v > max_sap {
            max_sap = v;
        }
        if v > cfg.high_threshold {
            sap_high_count += 1;
        }
        idxs.push((v, i));
    }
    idxs.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal));
    let top10 = idxs.len() / 10;
    let mean_sap_top10 = if top10 > 0 {
        idxs.iter().take(top10).map(|(v, _)| *v).sum::<f32>() / top10 as f32
    } else if !idxs.is_empty() {
        idxs[0].0
    } else {
        0.0
    };
    let worst_residues: Vec<usize> = idxs.iter().take(5).map(|(_, i)| *i).collect();

    let mut passes = true;
    let mut reject_reason = None;
    if cfg.enable {
        if max_sap > cfg.max_sap_threshold {
            passes = false;
            reject_reason = Some("sap_score:max_too_high".to_string());
        } else if sap_high_count > cfg.max_high_residues {
            passes = false;
            reject_reason = Some("sap_score:too_many_high".to_string());
        }
    }

    SapScoreReport {
        max_sap,
        mean_sap_top10,
        sap_high_count,
        worst_residues,
        passes_thresholds: passes,
        reject_reason,
    }
}

#[inline]
fn cell_key(x: f32, y: f32, z: f32, cell: f32) -> (i32, i32, i32) {
    (
        (x / cell).floor() as i32,
        (y / cell).floor() as i32,
        (z / cell).floor() as i32,
    )
}

const NEIGHBOR_CELLS: [(i32, i32, i32); 27] = {
    let mut cells = [(0i32, 0i32, 0i32); 27];
    let mut idx = 0usize;
    let mut dx = -1i32;
    while dx <= 1 {
        let mut dy = -1i32;
        while dy <= 1 {
            let mut dz = -1i32;
            while dz <= 1 {
                cells[idx] = (dx, dy, dz);
                idx += 1;
                dz += 1;
            }
            dy += 1;
        }
        dx += 1;
    }
    cells
};

#[cfg(test)]
#[path = "sap_score_tests.rs"]
mod tests;
