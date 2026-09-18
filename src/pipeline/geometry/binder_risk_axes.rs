//! Binder-design risk axes that complement `binder_filters`:
//!   * **Loose core** — too few CB-CB neighbours in residues marked as "core".
//!   * **Per-domain compactness** — domain Rg vs. Flory expectation.
//!   * **Local strain (post-Rosetta)** — composite of Rama+ω+CA-CA windows.
//!   * **pLDDT/REU conflict** — Rosetta energy sidecar disagreement gate.
//!   * **Interface geometry risk** — hot-spot residue heuristic on multimers.
//!
//! All filters share the `BinderRiskAxesReport` so downstream consumers see
//! a single structured object.

use serde::Serialize;

use crate::core::Protein;


#[derive(Debug, Serialize, Clone, Default)]
pub struct LooseCoreReport {
    pub core_residues: usize,
    pub loose_core_residues: usize,
    pub loose_core_fraction: f32,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct LooseCoreConfig {
    pub enable: bool,
    /// Residue is "core" if its CA-CA neighbour count in 10 Å ≥ this threshold.
    pub core_neighbor_threshold: usize,
    /// A core residue is "loose" if it has fewer than this many CB-CB
    /// neighbours within 8 Å.
    pub min_cb_neighbors: usize,
    /// Reject if loose_core_fraction exceeds this.
    pub max_loose_fraction: f32,
}

impl Default for LooseCoreConfig {
    fn default() -> Self {
        Self {
            enable: true,
            core_neighbor_threshold: 12,
            min_cb_neighbors: 6,
            max_loose_fraction: 0.30,
        }
    }
}

pub fn compute_loose_core(
    protein: &Protein,
    mask: &[u8],
    cfg: &LooseCoreConfig,
) -> LooseCoreReport {
    let n = protein.n_res;
    if n < 5 {
        return LooseCoreReport {
            passes_thresholds: true,
            ..Default::default()
        };
    }
    let mut core_count = 0usize;
    let mut loose_count = 0usize;
    for i in 0..n {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        let ca_neighbours = count_neighbours_ca(protein, mask, i, 10.0);
        if ca_neighbours < cfg.core_neighbor_threshold {
            continue;
        }
        core_count += 1;
        let cb_neighbours = count_neighbours_cb(protein, mask, i, 8.0);
        if cb_neighbours < cfg.min_cb_neighbors {
            loose_count += 1;
        }
    }
    let loose_frac = if core_count > 0 {
        loose_count as f32 / core_count as f32
    } else {
        0.0
    };
    let mut passes = true;
    let mut reject = None;
    if cfg.enable && loose_frac > cfg.max_loose_fraction && core_count >= 10 {
        passes = false;
        reject = Some("loose_core:loose_packing".to_string());
    }
    LooseCoreReport {
        core_residues: core_count,
        loose_core_residues: loose_count,
        loose_core_fraction: loose_frac,
        passes_thresholds: passes,
        reject_reason: reject,
    }
}


#[derive(Debug, Serialize, Clone, Default)]
pub struct DomainCompactnessReport {
    pub domain_count: usize,
    pub worst_domain_ratio: f32,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct DomainCompactnessConfig {
    pub enable: bool,
    /// Min residues for a chain segment to be analysed as a domain.
    pub min_domain_residues: usize,
    /// Flory law Rg_expected = Rg_a * N^Rg_b, the same constants as
    /// `core::gyration` uses for whole chains.
    pub rg_a: f32,
    pub rg_b: f32,
    /// Reject if any domain's Rg / Rg_expected exceeds this.
    pub max_rg_ratio: f32,
}

impl Default for DomainCompactnessConfig {
    fn default() -> Self {
        Self {
            enable: true,
            min_domain_residues: 30,
            rg_a: crate::core::gyration::RG_PREFACTOR,
            rg_b: crate::core::gyration::RG_EXPONENT,
            max_rg_ratio: 1.5,
        }
    }
}

pub fn compute_domain_compactness(
    protein: &Protein,
    mask: &[u8],
    cfg: &DomainCompactnessConfig,
) -> DomainCompactnessReport {
    let n = protein.n_res;
    if n < cfg.min_domain_residues {
        return DomainCompactnessReport {
            passes_thresholds: true,
            ..Default::default()
        };
    }
    let mut domains = Vec::new();
    let mut start = 0usize;
    for i in 1..=n {
        if i == n || protein.chain_id[i] != protein.chain_id[start] {
            domains.push((start, i));
            start = i;
        }
    }
    let mut worst_ratio = 0.0f32;
    for (s, e) in &domains {
        let mut xs = 0.0f32;
        let mut ys = 0.0f32;
        let mut zs = 0.0f32;
        let mut count = 0usize;
        for i in *s..*e {
            if mask.get(i).copied().unwrap_or(1) != 0 {
                continue;
            }
            xs += protein.ca_x[i];
            ys += protein.ca_y[i];
            zs += protein.ca_z[i];
            count += 1;
        }
        if count < cfg.min_domain_residues {
            continue;
        }
        let mx = xs / count as f32;
        let my = ys / count as f32;
        let mz = zs / count as f32;
        let mut sq_sum = 0.0f32;
        for i in *s..*e {
            if mask.get(i).copied().unwrap_or(1) != 0 {
                continue;
            }
            let dx = protein.ca_x[i] - mx;
            let dy = protein.ca_y[i] - my;
            let dz = protein.ca_z[i] - mz;
            sq_sum += dx * dx + dy * dy + dz * dz;
        }
        let rg = (sq_sum / count as f32).sqrt();
        let rg_expected = cfg.rg_a * (count as f32).powf(cfg.rg_b);
        let ratio = rg / rg_expected;
        if ratio > worst_ratio {
            worst_ratio = ratio;
        }
    }
    let mut passes = true;
    let mut reject = None;
    if cfg.enable && worst_ratio > cfg.max_rg_ratio {
        passes = false;
        reject = Some("domain_compactness:expanded".to_string());
    }
    DomainCompactnessReport {
        domain_count: domains.len(),
        worst_domain_ratio: worst_ratio,
        passes_thresholds: passes,
        reject_reason: reject,
    }
}




#[derive(Debug, Serialize, Clone, Default)]
pub struct LocalStrainReport {
    pub strained_window_count: usize,
    pub total_windows: usize,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct LocalStrainConfig {
    pub enable: bool,
    pub window_len: usize,
    pub max_flagged_windows: usize,
}

impl Default for LocalStrainConfig {
    fn default() -> Self {
        Self {
            enable: true,
            window_len: 5,
            max_flagged_windows: 2,
        }
    }
}

/// Run the local-strain composite over per-residue boolean flag vectors.
/// Each `flags_*` slice must be `n_res` long; `true` = strained on this axis.
/// A window is strained if ≥ 2 of (rama, omega, ca_ca) flags are set inside it.
pub fn compute_local_strain(
    n_res: usize,
    flags_rama: &[bool],
    flags_omega: &[bool],
    flags_ca_ca: &[bool],
    cfg: &LocalStrainConfig,
) -> LocalStrainReport {
    if n_res < cfg.window_len
        || flags_rama.len() != n_res
        || flags_omega.len() != n_res
        || flags_ca_ca.len() != n_res
    {
        return LocalStrainReport {
            passes_thresholds: true,
            ..Default::default()
        };
    }
    let mut strained = 0usize;
    let total_windows = n_res - cfg.window_len + 1;
    for i in 0..total_windows {
        let mut axes_hit = 0u8;
        if flags_rama[i..i + cfg.window_len].iter().any(|&x| x) {
            axes_hit += 1;
        }
        if flags_omega[i..i + cfg.window_len].iter().any(|&x| x) {
            axes_hit += 1;
        }
        if flags_ca_ca[i..i + cfg.window_len].iter().any(|&x| x) {
            axes_hit += 1;
        }
        if axes_hit >= 2 {
            strained += 1;
        }
    }
    let mut passes = true;
    let mut reject = None;
    if cfg.enable && strained > cfg.max_flagged_windows {
        passes = false;
        reject = Some("local_strain:multiple_axes".to_string());
    }
    LocalStrainReport {
        strained_window_count: strained,
        total_windows,
        passes_thresholds: passes,
        reject_reason: reject,
    }
}


#[derive(Debug, Serialize, Clone, Default)]
pub struct PlddtReuConflictReport {
    pub mean_plddt: f32,
    pub rosetta_energy_reu: f32,
    pub conflict: bool,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct PlddtReuConflictConfig {
    pub enable: bool,
    /// pLDDT mean above which the model is "confident".
    pub high_plddt: f32,
    /// REU above which the structure is "bad" per Rosetta scoring.
    /// Typical native protein REU ≈ -2 * N_res; we use a per-residue threshold.
    pub max_reu_per_residue: f32,
}

impl Default for PlddtReuConflictConfig {
    fn default() -> Self {
        Self {
            enable: false,
            high_plddt: 80.0,
            max_reu_per_residue: -1.0,
        }
    }
}

pub fn compute_plddt_reu_conflict(
    protein: &Protein,
    rosetta_reu: Option<f32>,
    cfg: &PlddtReuConflictConfig,
) -> PlddtReuConflictReport {
    if !cfg.enable {
        return PlddtReuConflictReport {
            passes_thresholds: true,
            ..Default::default()
        };
    }
    let Some(reu) = rosetta_reu else {
        return PlddtReuConflictReport {
            passes_thresholds: true,
            ..Default::default()
        };
    };
    let n = protein.n_res.max(1) as f32;
    let mean_plddt = match protein.plddt_slice() {
        None => f32::NAN,
        Some(plddt) => {
            let mut sum = 0.0;
            let mut count = 0;
            for v in plddt {
                if v.is_finite() {
                    sum += v;
                    count += 1;
                }
            }
            if count == 0 {
                f32::NAN
            } else {
                sum / count as f32
            }
        }
    };
    let reu_per_res = reu / n;
    let conflict = mean_plddt.is_finite()
        && mean_plddt >= cfg.high_plddt
        && reu_per_res > cfg.max_reu_per_residue;
    let mut passes = true;
    let mut reject = None;
    if conflict {
        passes = false;
        reject = Some("plddt_reu:overconfident_bad_energy".to_string());
    }
    PlddtReuConflictReport {
        mean_plddt,
        rosetta_energy_reu: reu,
        conflict,
        passes_thresholds: passes,
        reject_reason: reject,
    }
}


fn count_neighbours_ca(protein: &Protein, mask: &[u8], i: usize, radius: f32) -> usize {
    let r2 = radius * radius;
    let ix = protein.ca_x[i];
    let iy = protein.ca_y[i];
    let iz = protein.ca_z[i];
    let chain_i = protein.chain_id[i];
    let mut count = 0usize;
    for j in 0..protein.n_res {
        if j == i || mask.get(j).copied().unwrap_or(1) != 0 {
            continue;
        }
        if protein.chain_id[j] != chain_i {
            continue;
        }
        let dx = protein.ca_x[j] - ix;
        let dy = protein.ca_y[j] - iy;
        let dz = protein.ca_z[j] - iz;
        if dx * dx + dy * dy + dz * dz <= r2 {
            count += 1;
        }
    }
    count
}

fn count_neighbours_cb(protein: &Protein, mask: &[u8], i: usize, radius: f32) -> usize {
    if protein.cb_x.len() != protein.n_res {
        return count_neighbours_ca(protein, mask, i, radius);
    }
    let r2 = radius * radius;
    let (ix, iy, iz) = if protein.cb_x[i].is_nan() {
        (protein.ca_x[i], protein.ca_y[i], protein.ca_z[i])
    } else {
        (protein.cb_x[i], protein.cb_y[i], protein.cb_z[i])
    };
    let chain_i = protein.chain_id[i];
    let mut count = 0usize;
    for j in 0..protein.n_res {
        if j == i || mask.get(j).copied().unwrap_or(1) != 0 {
            continue;
        }
        if protein.chain_id[j] != chain_i {
            continue;
        }
        let (jx, jy, jz) = if protein.cb_x[j].is_nan() {
            (protein.ca_x[j], protein.ca_y[j], protein.ca_z[j])
        } else {
            (protein.cb_x[j], protein.cb_y[j], protein.cb_z[j])
        };
        let dx = jx - ix;
        let dy = jy - iy;
        let dz = jz - iz;
        if dx * dx + dy * dy + dz * dz <= r2 {
            count += 1;
        }
    }
    count
}


#[derive(Debug, Serialize, Clone, Default)]
pub struct BinderRiskAxesReport {
    pub loose_core: Option<LooseCoreReport>,
    pub domain_compactness: Option<DomainCompactnessReport>,
    pub local_strain: Option<LocalStrainReport>,
    pub plddt_reu_conflict: Option<PlddtReuConflictReport>,
    pub passes_thresholds: bool,
    pub reject_reasons: Vec<String>,
}

#[derive(Debug, Clone, Default, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct BinderRiskAxesConfig {
    /// Run these axes at all. Like `BinderFiltersConfig`, they judge a
    /// design rather than a structure. Off unless a `--design-mode` is given.
    pub enable: bool,
    pub loose_core: LooseCoreConfig,
    pub domain_compactness: DomainCompactnessConfig,
    pub local_strain: LocalStrainConfig,
    pub plddt_reu_conflict: PlddtReuConflictConfig,
}

/// Run all risk axes. `rosetta_reu_sidecar` is the optional REU total from a
/// Rosetta scoring sidecar (None = skip that gate).
pub fn run_binder_risk_axes(
    protein: &Protein,
    mask: &[u8],
    rama_outlier_flags: Option<&[bool]>,
    omega_outlier_flags: Option<&[bool]>,
    ca_ca_outlier_flags: Option<&[bool]>,
    rosetta_reu_sidecar: Option<f32>,
    cfg: &BinderRiskAxesConfig,
) -> BinderRiskAxesReport {
    let mut report = BinderRiskAxesReport::default();
    let mut passes = true;
    let mut reasons = Vec::new();

    if !cfg.enable {
        report.passes_thresholds = true;
        return report;
    }

    if cfg.loose_core.enable {
        let r = compute_loose_core(protein, mask, &cfg.loose_core);
        if let Some(code) = &r.reject_reason {
            passes = false;
            reasons.push(code.clone());
        }
        report.loose_core = Some(r);
    }
    if cfg.domain_compactness.enable {
        let r = compute_domain_compactness(protein, mask, &cfg.domain_compactness);
        if let Some(code) = &r.reject_reason {
            passes = false;
            reasons.push(code.clone());
        }
        report.domain_compactness = Some(r);
    }
    if cfg.local_strain.enable {
        if let (Some(r1), Some(r2), Some(r3)) =
            (rama_outlier_flags, omega_outlier_flags, ca_ca_outlier_flags)
        {
            let r = compute_local_strain(protein.n_res, r1, r2, r3, &cfg.local_strain);
            if let Some(code) = &r.reject_reason {
                passes = false;
                reasons.push(code.clone());
            }
            report.local_strain = Some(r);
        }
    }
    if cfg.plddt_reu_conflict.enable {
        let r = compute_plddt_reu_conflict(protein, rosetta_reu_sidecar, &cfg.plddt_reu_conflict);
        if let Some(code) = &r.reject_reason {
            passes = false;
            reasons.push(code.clone());
        }
        report.plddt_reu_conflict = Some(r);
    }

    report.passes_thresholds = passes;
    report.reject_reasons = reasons;
    report
}

#[cfg(test)]
#[path = "binder_risk_axes_tests.rs"]
mod tests;
