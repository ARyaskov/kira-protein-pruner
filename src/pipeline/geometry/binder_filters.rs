//! Binder-design specific filters: cysteine liability, disordered terminal
//! tails, unrealistic buried charges, terminal SS instability, low-complexity
//! aggregation-prone stretches.
//!
//! These are *sequence/topology* checks that catch the most common reasons
//! a binder design fails in wet-lab even when its structural geometry looks
//! plausible to AlphaFold/Rosetta. Each filter has its own report struct and
//! can be enabled/disabled independently via `BinderFiltersConfig`.
//!
//! References (see `docs/research/`):
//!   * Pucci et al. 2020 — disulfide bonds in protein design.
//!   * Sankar et al. 2018 — five computational developability guidelines.
//!   * van der Lee et al. 2014 — intrinsic disorder & terminal regions.
//!   * Tartaglia & Vendruscolo 2008 — Zyggregator / TANGO sequence approach.

use serde::Serialize;

use crate::core::Protein;


#[derive(Debug, Serialize, Clone, Default)]
pub struct CysteineLiabilityReport {
    pub total_cys: usize,
    /// Cys residues with no other Cys within `pair_distance_max` Å (CA-CA).
    /// Free Cys are oxidation hazards and prevent stable disulfide patterns.
    pub free_cys: usize,
    /// Cys residues with high neighbour count (i.e. buried) — those that look
    /// like they ought to participate in S-S but lack a partner.
    pub buried_free_cys: usize,
    /// Sequence has odd number of Cys → cannot pair all of them.
    pub odd_count: bool,
    /// Indices of Cys residues classified as "liability".
    pub liabilities: Vec<usize>,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct CysteineConfig {
    pub enable: bool,
    /// Max CA-CA distance for two Cys to count as potential S-S partner. The
    /// experimentally observed CA-CA distance for an S-S bond is 5.5-7.0 Å.
    pub pair_distance_max: f32,
    /// Neighbour count above which a Cys is considered buried.
    pub buried_neighbour_threshold: usize,
    /// Reject if more than this many Cys lack a viable partner.
    pub max_free_cys: usize,
    /// Reject on odd Cys count (almost certainly broken disulfide pattern).
    pub reject_odd_count: bool,
}

impl Default for CysteineConfig {
    fn default() -> Self {
        Self {
            enable: true,
            pair_distance_max: 7.5,
            buried_neighbour_threshold: 10,
            max_free_cys: 0,
            reject_odd_count: false,
        }
    }
}

pub fn compute_cysteine_liability(
    protein: &Protein,
    mask: &[u8],
    cfg: &CysteineConfig,
) -> CysteineLiabilityReport {
    let n = protein.n_res;
    if n == 0 {
        return CysteineLiabilityReport::default();
    }

    let mut cys_idx: Vec<usize> = Vec::new();
    for i in 0..n {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        if protein.aa[i] == 1 {
            cys_idx.push(i);
        }
    }
    let total = cys_idx.len();
    let odd = total % 2 == 1;

    if total == 0 {
        return CysteineLiabilityReport {
            passes_thresholds: true,
            ..Default::default()
        };
    }

    let pair2 = cfg.pair_distance_max * cfg.pair_distance_max;
    let mut free = 0usize;
    let mut buried_free = 0usize;
    let mut liabilities = Vec::new();
    for &i in &cys_idx {
        let mut has_partner = false;
        let ix = protein.ca_x[i];
        let iy = protein.ca_y[i];
        let iz = protein.ca_z[i];
        for &j in &cys_idx {
            if i == j {
                continue;
            }
            let dx = protein.ca_x[j] - ix;
            let dy = protein.ca_y[j] - iy;
            let dz = protein.ca_z[j] - iz;
            if dx * dx + dy * dy + dz * dz <= pair2 {
                has_partner = true;
                break;
            }
        }
        if !has_partner {
            free += 1;
            let n_neighbours = count_ca_neighbours(protein, mask, i, 8.0);
            if n_neighbours >= cfg.buried_neighbour_threshold {
                buried_free += 1;
            }
            liabilities.push(i);
        }
    }

    let mut passes = true;
    let mut reject_reason = None;
    if cfg.enable {
        if cfg.reject_odd_count && odd {
            passes = false;
            reject_reason = Some("cysteine:odd_count".to_string());
        } else if free > cfg.max_free_cys {
            passes = false;
            reject_reason = Some("cysteine:free_unpaired".to_string());
        }
    }

    CysteineLiabilityReport {
        total_cys: total,
        free_cys: free,
        buried_free_cys: buried_free,
        odd_count: odd,
        liabilities,
        passes_thresholds: passes,
        reject_reason,
    }
}


#[derive(Debug, Serialize, Clone, Default)]
pub struct TerminalTailReport {
    pub n_term_tail_length: usize,
    pub c_term_tail_length: usize,
    pub n_term_low_plddt_run: usize,
    pub c_term_low_plddt_run: usize,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct TerminalTailConfig {
    pub enable: bool,
    /// Reject if either terminal coil/loop tail exceeds this length (residues).
    pub max_terminal_tail_length: usize,
    /// pLDDT below this counts as "disordered" for terminal-run detection.
    pub low_plddt_threshold: f32,
    /// Reject if the terminal low-pLDDT run is longer than this.
    pub max_low_plddt_run: usize,
}

impl Default for TerminalTailConfig {
    fn default() -> Self {
        Self {
            enable: true,
            max_terminal_tail_length: 15,
            low_plddt_threshold: 50.0,
            max_low_plddt_run: 10,
        }
    }
}

pub fn compute_terminal_tails(
    protein: &Protein,
    mask: &[u8],
    labels: Option<&[u8]>,
    cfg: &TerminalTailConfig,
) -> TerminalTailReport {
    let n = protein.n_res;
    if n == 0 {
        return TerminalTailReport::default();
    }

    let chain_starts = chain_boundaries(protein);
    let plddt = protein.plddt_slice();
    let mut max_n_tail = 0usize;
    let mut max_c_tail = 0usize;
    let mut max_n_low = 0usize;
    let mut max_c_low = 0usize;
    for (start, end) in &chain_starts {
        let mut n_tail = 0usize;
        let mut idx = *start;
        while idx < *end && is_terminal_coil(protein, mask, labels, idx) {
            n_tail += 1;
            idx += 1;
        }
        if n_tail > max_n_tail {
            max_n_tail = n_tail;
        }
        let mut c_tail = 0usize;
        let mut idx = end - 1;
        while idx >= *start && is_terminal_coil(protein, mask, labels, idx) {
            c_tail += 1;
            if idx == 0 {
                break;
            }
            idx -= 1;
        }
        if c_tail > max_c_tail {
            max_c_tail = c_tail;
        }
        let mut n_low = 0usize;
        let mut idx = *start;
        while idx < *end {
            let v = plddt.and_then(|p| p.get(idx)).copied().unwrap_or(f32::NAN);
            if v.is_finite() && v < cfg.low_plddt_threshold {
                n_low += 1;
                idx += 1;
            } else {
                break;
            }
        }
        if n_low > max_n_low {
            max_n_low = n_low;
        }
        let mut c_low = 0usize;
        let mut idx = end - 1;
        loop {
            let v = plddt.and_then(|p| p.get(idx)).copied().unwrap_or(f32::NAN);
            if v.is_finite() && v < cfg.low_plddt_threshold {
                c_low += 1;
            } else {
                break;
            }
            if idx == *start {
                break;
            }
            idx -= 1;
        }
        if c_low > max_c_low {
            max_c_low = c_low;
        }
    }

    let mut passes = true;
    let mut reject_reason = None;
    if cfg.enable {
        if max_n_tail > cfg.max_terminal_tail_length
            || max_c_tail > cfg.max_terminal_tail_length
        {
            passes = false;
            reject_reason = Some("terminal_tail:too_long".to_string());
        } else if max_n_low > cfg.max_low_plddt_run || max_c_low > cfg.max_low_plddt_run {
            passes = false;
            reject_reason = Some("terminal_tail:low_plddt_run".to_string());
        }
    }

    TerminalTailReport {
        n_term_tail_length: max_n_tail,
        c_term_tail_length: max_c_tail,
        n_term_low_plddt_run: max_n_low,
        c_term_low_plddt_run: max_c_low,
        passes_thresholds: passes,
        reject_reason,
    }
}

fn is_terminal_coil(protein: &Protein, mask: &[u8], labels: Option<&[u8]>, i: usize) -> bool {
    if mask.get(i).copied().unwrap_or(1) != 0 {
        return false;
    }
    if let Some(l) = labels {
        if l.get(i).copied().unwrap_or(0) != 0 {
            return false;
        }
    }
    let _ = protein;
    true
}

fn chain_boundaries(protein: &Protein) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    let n = protein.n_res;
    if n == 0 {
        return out;
    }
    let mut start = 0usize;
    for i in 1..n {
        if protein.chain_id[i] != protein.chain_id[start] {
            out.push((start, i));
            start = i;
        }
    }
    out.push((start, n));
    out
}


#[derive(Debug, Serialize, Clone, Default)]
pub struct BuriedChargesReport {
    pub buried_unpaired_pos: usize,
    pub buried_unpaired_neg: usize,
    pub worst_residues: Vec<usize>,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct BuriedChargesConfig {
    pub enable: bool,
    /// Min CA-CA neighbours in 8 Å for residue to count as buried.
    pub buried_neighbour_threshold: usize,
    /// Max CA-CA distance for a salt-bridge / charge pair (Å).
    pub salt_bridge_distance: f32,
    /// Max allowed total buried unpaired charged residues.
    pub max_unpaired_charges: usize,
}

impl Default for BuriedChargesConfig {
    fn default() -> Self {
        Self {
            enable: true,
            buried_neighbour_threshold: 12,
            salt_bridge_distance: 8.0,
            max_unpaired_charges: 2,
        }
    }
}

pub fn compute_buried_charges(
    protein: &Protein,
    mask: &[u8],
    cfg: &BuriedChargesConfig,
) -> BuriedChargesReport {
    let n = protein.n_res;
    if n == 0 {
        return BuriedChargesReport::default();
    }
    let sb2 = cfg.salt_bridge_distance * cfg.salt_bridge_distance;
    let mut pos_buried_unpaired = 0usize;
    let mut neg_buried_unpaired = 0usize;
    let mut worst = Vec::new();
    for i in 0..n {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        let is_pos = matches!(protein.aa[i], 8 | 14);
        let is_neg = matches!(protein.aa[i], 2 | 3);
        if !is_pos && !is_neg {
            continue;
        }
        let neighbours = count_ca_neighbours(protein, mask, i, 8.0);
        if neighbours < cfg.buried_neighbour_threshold {
            continue;
        }
        let ix = protein.ca_x[i];
        let iy = protein.ca_y[i];
        let iz = protein.ca_z[i];
        let mut has_partner = false;
        for j in 0..n {
            if j == i || mask.get(j).copied().unwrap_or(1) != 0 {
                continue;
            }
            let opposite = if is_pos {
                matches!(protein.aa[j], 2 | 3)
            } else {
                matches!(protein.aa[j], 8 | 14)
            };
            if !opposite {
                continue;
            }
            let dx = protein.ca_x[j] - ix;
            let dy = protein.ca_y[j] - iy;
            let dz = protein.ca_z[j] - iz;
            if dx * dx + dy * dy + dz * dz <= sb2 {
                has_partner = true;
                break;
            }
        }
        if !has_partner {
            if is_pos {
                pos_buried_unpaired += 1;
            } else {
                neg_buried_unpaired += 1;
            }
            if worst.len() < 5 {
                worst.push(i);
            }
        }
    }

    let total = pos_buried_unpaired + neg_buried_unpaired;
    let mut passes = true;
    let mut reject_reason = None;
    if cfg.enable && total > cfg.max_unpaired_charges {
        passes = false;
        reject_reason = Some("buried_charges:unpaired".to_string());
    }

    BuriedChargesReport {
        buried_unpaired_pos: pos_buried_unpaired,
        buried_unpaired_neg: neg_buried_unpaired,
        worst_residues: worst,
        passes_thresholds: passes,
        reject_reason,
    }
}


#[derive(Debug, Serialize, Clone, Default)]
pub struct AggregationStretchReport {
    /// Count of 6-residue windows with ≥5 hydrophobic AAs (TANGO-like).
    pub agg_window_count: usize,
    /// Count of 8-residue windows with low Shannon entropy (low complexity).
    pub low_complexity_window_count: usize,
    pub worst_residues: Vec<usize>,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct AggregationStretchConfig {
    pub enable: bool,
    pub max_aggregation_windows: usize,
    pub max_low_complexity_windows: usize,
}

impl Default for AggregationStretchConfig {
    fn default() -> Self {
        Self {
            enable: true,
            max_aggregation_windows: 2,
            max_low_complexity_windows: 5,
        }
    }
}

pub fn compute_aggregation_stretches(
    protein: &Protein,
    mask: &[u8],
    cfg: &AggregationStretchConfig,
) -> AggregationStretchReport {
    let n = protein.n_res;
    if n < 8 {
        return AggregationStretchReport {
            passes_thresholds: true,
            ..Default::default()
        };
    }

    let is_hydrophobic = |aa: u8| matches!(aa, 0 | 4 | 7 | 9 | 10 | 17 | 18 | 19);

    let mut agg_windows = 0usize;
    let mut lc_windows = 0usize;
    let mut worst = Vec::new();

    for i in 0..n.saturating_sub(5) {
        let mut hydro = 0usize;
        let mut valid = true;
        for k in 0..6 {
            if mask.get(i + k).copied().unwrap_or(1) != 0 {
                valid = false;
                break;
            }
            if is_hydrophobic(protein.aa[i + k]) {
                hydro += 1;
            }
        }
        if valid && hydro >= 5 {
            agg_windows += 1;
            if worst.len() < 5 {
                worst.push(i);
            }
        }
    }

    for i in 0..n.saturating_sub(7) {
        let mut counts = [0u32; 21];
        let mut valid = true;
        for k in 0..8 {
            if mask.get(i + k).copied().unwrap_or(1) != 0 {
                valid = false;
                break;
            }
            let aa = protein.aa[i + k].min(20);
            counts[aa as usize] += 1;
        }
        if !valid {
            continue;
        }
        let mut h = 0.0f32;
        for &c in &counts {
            if c == 0 {
                continue;
            }
            let p = c as f32 / 8.0;
            h -= p * p.log2();
        }
        if h < 2.0 {
            lc_windows += 1;
        }
    }

    let mut passes = true;
    let mut reject_reason = None;
    if cfg.enable {
        if agg_windows > cfg.max_aggregation_windows {
            passes = false;
            reject_reason = Some("aggregation:hydrophobic_stretches".to_string());
        } else if lc_windows > cfg.max_low_complexity_windows {
            passes = false;
            reject_reason = Some("aggregation:low_complexity".to_string());
        }
    }

    AggregationStretchReport {
        agg_window_count: agg_windows,
        low_complexity_window_count: lc_windows,
        worst_residues: worst,
        passes_thresholds: passes,
        reject_reason,
    }
}


#[derive(Debug, Serialize, Clone, Default)]
pub struct TerminalSsReport {
    /// True if the N-terminal SS segment is shorter than `min_terminal_helix_len`
    /// (for helix) or `min_terminal_sheet_len` (for sheet).
    pub n_unstable: bool,
    pub c_unstable: bool,
    pub n_segment_len: usize,
    pub c_segment_len: usize,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct TerminalSsConfig {
    pub enable: bool,
    pub min_terminal_helix_len: usize,
    pub min_terminal_sheet_len: usize,
}

impl Default for TerminalSsConfig {
    fn default() -> Self {
        Self {
            enable: true,
            min_terminal_helix_len: 6,
            min_terminal_sheet_len: 3,
        }
    }
}

pub fn compute_terminal_ss(
    protein: &Protein,
    mask: &[u8],
    labels: &[u8],
    cfg: &TerminalSsConfig,
) -> TerminalSsReport {
    let n = protein.n_res;
    if n < 4 || labels.len() != n {
        return TerminalSsReport {
            passes_thresholds: true,
            ..Default::default()
        };
    }
    let chains = chain_boundaries(protein);
    let mut n_unstable = false;
    let mut c_unstable = false;
    let mut max_n_len = 0usize;
    let mut max_c_len = 0usize;
    for (start, end) in &chains {
        let mut idx = *start;
        while idx < *end && (mask[idx] != 0 || labels[idx] == 0) {
            idx += 1;
        }
        if idx >= *end {
            continue;
        }
        let label = labels[idx];
        let segment_start = idx;
        while idx < *end && labels[idx] == label && mask[idx] == 0 {
            idx += 1;
        }
        let seg_len = idx - segment_start;
        let min_len = if label == 1 {
            cfg.min_terminal_helix_len
        } else {
            cfg.min_terminal_sheet_len
        };
        if seg_len < min_len {
            n_unstable = true;
        }
        if seg_len > max_n_len {
            max_n_len = seg_len;
        }
        let mut idx = end - 1;
        loop {
            if mask[idx] == 0 && labels[idx] != 0 {
                break;
            }
            if idx == *start {
                break;
            }
            idx -= 1;
        }
        let label = labels[idx];
        if label != 0 {
            let segment_end = idx + 1;
            let mut s = idx;
            while s > *start && labels[s - 1] == label && mask[s - 1] == 0 {
                s -= 1;
            }
            let seg_len = segment_end - s;
            let min_len = if label == 1 {
                cfg.min_terminal_helix_len
            } else {
                cfg.min_terminal_sheet_len
            };
            if seg_len < min_len {
                c_unstable = true;
            }
            if seg_len > max_c_len {
                max_c_len = seg_len;
            }
        }
    }

    let mut passes = true;
    let mut reject_reason = None;
    if cfg.enable && (n_unstable || c_unstable) {
        passes = false;
        reject_reason = Some("terminal_ss:unstable_terminal_segment".to_string());
    }

    TerminalSsReport {
        n_unstable,
        c_unstable,
        n_segment_len: max_n_len,
        c_segment_len: max_c_len,
        passes_thresholds: passes,
        reject_reason,
    }
}


fn count_ca_neighbours(protein: &Protein, mask: &[u8], i: usize, radius: f32) -> usize {
    let r2 = radius * radius;
    let ix = protein.ca_x[i];
    let iy = protein.ca_y[i];
    let iz = protein.ca_z[i];
    let mut count = 0usize;
    let chain_i = protein.chain_id[i];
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


#[derive(Debug, Serialize, Clone, Default)]
pub struct BinderFiltersReport {
    pub cysteine: Option<CysteineLiabilityReport>,
    pub terminal_tail: Option<TerminalTailReport>,
    pub buried_charges: Option<BuriedChargesReport>,
    pub aggregation_stretches: Option<AggregationStretchReport>,
    pub terminal_ss: Option<TerminalSsReport>,
    pub passes_thresholds: bool,
    pub reject_reasons: Vec<String>,
}

#[derive(Debug, Clone, Default, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct BinderFiltersConfig {
    /// Run these filters at all. They encode *design* liabilities, not
    /// structural correctness: a natural enzyme legitimately has a long
    /// terminal tail and hydrophobic stretches, and calling those defects
    /// is a category error. Off unless a `--design-mode` is given.
    pub enable: bool,
    pub cysteine: CysteineConfig,
    pub terminal_tail: TerminalTailConfig,
    pub buried_charges: BuriedChargesConfig,
    pub aggregation_stretches: AggregationStretchConfig,
    pub terminal_ss: TerminalSsConfig,
}

pub fn run_binder_filters(
    protein: &Protein,
    mask: &[u8],
    labels: Option<&[u8]>,
    cfg: &BinderFiltersConfig,
) -> BinderFiltersReport {
    let mut report = BinderFiltersReport::default();
    let mut passes = true;
    let mut reasons = Vec::new();

    if !cfg.enable {
        report.passes_thresholds = true;
        return report;
    }

    if cfg.cysteine.enable {
        let r = compute_cysteine_liability(protein, mask, &cfg.cysteine);
        if let Some(code) = &r.reject_reason {
            passes = false;
            reasons.push(code.clone());
        }
        report.cysteine = Some(r);
    }
    if cfg.terminal_tail.enable {
        let r = compute_terminal_tails(protein, mask, labels, &cfg.terminal_tail);
        if let Some(code) = &r.reject_reason {
            passes = false;
            reasons.push(code.clone());
        }
        report.terminal_tail = Some(r);
    }
    if cfg.buried_charges.enable {
        let r = compute_buried_charges(protein, mask, &cfg.buried_charges);
        if let Some(code) = &r.reject_reason {
            passes = false;
            reasons.push(code.clone());
        }
        report.buried_charges = Some(r);
    }
    if cfg.aggregation_stretches.enable {
        let r = compute_aggregation_stretches(protein, mask, &cfg.aggregation_stretches);
        if let Some(code) = &r.reject_reason {
            passes = false;
            reasons.push(code.clone());
        }
        report.aggregation_stretches = Some(r);
    }
    if let (Some(l), true) = (labels, cfg.terminal_ss.enable) {
        let r = compute_terminal_ss(protein, mask, l, &cfg.terminal_ss);
        if let Some(code) = &r.reject_reason {
            passes = false;
            reasons.push(code.clone());
        }
        report.terminal_ss = Some(r);
    }

    report.passes_thresholds = passes;
    report.reject_reasons = reasons;
    report
}

#[cfg(test)]
#[path = "binder_filters_tests.rs"]
mod tests;
