//! Ramachandran φ/ψ validation against the MolProbity Top8000 contours,
//! plus the ω (peptide-planarity) check.
//!
//! Each (φ, ψ) is looked up in the percentile contour grid of its residue
//! class — general, glycine, cis-proline, trans-proline, pre-proline,
//! isoleucine/valine — with bilinear interpolation, and classified with the
//! cutoffs from `ramalyze.evalScore` in cctbx:
//!
//!   * **Favored**  — contour value ≥ 0.02 (the 98 % contour).
//!   * **Allowed**  — ≥ 0.0005 (general), ≥ 0.002 (cis-Pro), ≥ 0.001 (rest).
//!   * **Outlier**  — below that.
//!
//! The numbers are therefore the ones MolProbity reports, and the production
//! targets it publishes apply directly: favored > 98 %, outliers < 0.05 %.
//! The previous implementation used separable bounding boxes per class,
//! which cannot follow the diagonal edges of the β and bridge regions and
//! had to run 10× looser to avoid false rejects.
//!
//! Grid data and licence: `data/top8000_rama/NOTICE.md`.
//!
//! ## ω (peptide bond planarity)
//!
//! ω = dihedral(CA_i, C_i, N_{i+1}, CA_{i+1}) should be close to ±180°
//! (trans) or near 0° (cis, almost always X-Pro). Flagged:
//!   * `trans_outlier`  : |ω − 180°| > 30° and not cis
//!   * `cis_pro`        : |ω| < 30° and residue i+1 is Pro (normal, counted)
//!   * `cis_non_pro`    : |ω| < 30° and residue i+1 is not Pro (artefact)
use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::geometry::rama_tables::{Zone, class_for, contour_value, zone_for_value};

#[derive(Debug, Serialize, Clone, Default)]
pub struct RamachandranReport {
    /// Total (φ, ψ) pairs examined (skips chain breaks and missing atoms).
    pub total_evaluated: usize,
    pub favored: usize,
    pub allowed: usize,
    pub outlier: usize,
    pub favored_fraction: f32,
    pub outlier_fraction: f32,
    /// Top-K residue indices with the worst Ramachandran score.
    pub worst_residues: Vec<usize>,

    /// ω-angle (peptide planarity) statistics.
    pub omega_evaluated: usize,
    /// |ω - 180°| > 30° AND not a cis-Pro. These are strained peptide bonds.
    pub omega_trans_outliers: usize,
    /// |ω| < 30° AND residue is Pro. Normal cis-Pro — reported for diagnostics.
    pub cis_pro_count: usize,
    /// |ω| < 30° AND residue is NOT Pro. Almost always a model artefact.
    pub cis_non_pro_count: usize,

    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

/// Fewer outliers than this never reject, whatever the fraction.
pub const MIN_OUTLIERS_TO_REJECT: usize = 3;

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct RamachandranConfig {
    pub enable: bool,
    /// Reject if (outliers / total) exceeds this. MolProbity's production
    /// goal is < 0.05 %; the default here is 1 %, which a 1.5 Å crystal
    /// structure clears with room and a 3.5 Å cryo-EM model still clears,
    /// while a model with a broken backbone does not.
    /// Reject when the outlier fraction exceeds this and there are at least
    /// `MIN_OUTLIERS_TO_REJECT` outliers.
    pub max_outlier_fraction: f32,
    /// Reject if (favored / total) drops below this. MolProbity's goal is
    /// > 98 %; 90 % leaves room for medium-resolution experimental models.
    pub min_favored_fraction: f32,
    /// Max allowed cis-non-Pro count. cis-non-Pro is biologically nearly
    /// impossible — even 1 is a strong reject signal.
    pub max_cis_non_pro: usize,
    /// Max allowed |ω - 180°| > 30° AND not cis-Pro residues.
    pub max_trans_outliers: usize,
}

impl Default for RamachandranConfig {
    fn default() -> Self {
        Self {
            enable: true,
            max_outlier_fraction: 0.01,
            min_favored_fraction: 0.90,
            max_cis_non_pro: 0,
            max_trans_outliers: 5,
        }
    }
}

pub fn compute_ramachandran(
    protein: &Protein,
    mask: &[u8],
    cfg: &RamachandranConfig,
) -> RamachandranReport {
    let n = protein.n_res;
    if n < 3 || mask.len() != n {
        return RamachandranReport::default();
    }

    let mut total = 0usize;
    let mut favored = 0usize;
    let mut allowed = 0usize;
    let mut outlier = 0usize;
    let mut worst_buf: Vec<(f32, usize)> = Vec::with_capacity(16);

    let mut omega_total = 0usize;
    let mut omega_trans_out = 0usize;
    let mut cis_pro = 0usize;
    let mut cis_non_pro = 0usize;

    for i in 1..n - 1 {
        if mask[i] != 0 {
            continue;
        }
        let chain_i = protein.chain_id[i];
        if protein.chain_id[i - 1] != chain_i || protein.chain_id[i + 1] != chain_i {
            continue;
        }
        if mask[i - 1] != 0 || mask[i + 1] != 0 {
            continue;
        }
        // φ needs the peptide bond into residue i, ψ and ω the one out of
        // it. Across an unmodelled gap neither bond exists, and a dihedral
        // measured through the gap is noise: on the spike trimer the 39 gaps
        // produced 8 "cis non-proline" peptides and 26 "strained" ones that
        // an independent count of the real bonds does not contain.
        if !protein.is_sequential(i - 1) || !protein.is_sequential(i) {
            continue;
        }

        let phi = dihedral(
            protein.c_x[i - 1], protein.c_y[i - 1], protein.c_z[i - 1],
            protein.n_x[i], protein.n_y[i], protein.n_z[i],
            protein.ca_x[i], protein.ca_y[i], protein.ca_z[i],
            protein.c_x[i], protein.c_y[i], protein.c_z[i],
        );
        let psi = dihedral(
            protein.n_x[i], protein.n_y[i], protein.n_z[i],
            protein.ca_x[i], protein.ca_y[i], protein.ca_z[i],
            protein.c_x[i], protein.c_y[i], protein.c_z[i],
            protein.n_x[i + 1], protein.n_y[i + 1], protein.n_z[i + 1],
        );

        if let (Some(phi), Some(psi)) = (phi, psi) {
            total += 1;
            // ω of the peptide *entering* residue i decides cis/trans Pro.
            let omega_prev = dihedral(
                protein.ca_x[i - 1], protein.ca_y[i - 1], protein.ca_z[i - 1],
                protein.c_x[i - 1], protein.c_y[i - 1], protein.c_z[i - 1],
                protein.n_x[i], protein.n_y[i], protein.n_z[i],
                protein.ca_x[i], protein.ca_y[i], protein.ca_z[i],
            );
            let class = class_for(protein.aa[i], Some(protein.aa[i + 1]), omega_prev);
            let value = contour_value(phi, psi, class);
            match zone_for_value(value, class) {
                Zone::Favored => favored += 1,
                Zone::Allowed => allowed += 1,
                Zone::Outlier => {
                    outlier += 1;
                    // Lower contour value = deeper into forbidden territory.
                    push_worst(&mut worst_buf, -value, i);
                }
            }
        }

        let omega = dihedral(
            protein.ca_x[i], protein.ca_y[i], protein.ca_z[i],
            protein.c_x[i], protein.c_y[i], protein.c_z[i],
            protein.n_x[i + 1], protein.n_y[i + 1], protein.n_z[i + 1],
            protein.ca_x[i + 1], protein.ca_y[i + 1], protein.ca_z[i + 1],
        );
        if let Some(omega) = omega {
            omega_total += 1;
            let abs_omega = omega.abs();
            if abs_omega <= 30.0 {
                if protein.aa[i + 1] == 12 {
                    cis_pro += 1;
                } else {
                    cis_non_pro += 1;
                }
            } else if (abs_omega - 180.0).abs() > 30.0 {
                omega_trans_out += 1;
            }
        }
    }

    let favored_fraction = if total > 0 { favored as f32 / total as f32 } else { 0.0 };
    let outlier_fraction = if total > 0 { outlier as f32 / total as f32 } else { 0.0 };

    let mut passes = true;
    let mut reject_reason = None;
    if cfg.enable {
        // One or two outliers in a small protein are within what a 2 A
        // crystal structure shows; the fraction gate needs at least three.
        if outlier_fraction > cfg.max_outlier_fraction && outlier >= MIN_OUTLIERS_TO_REJECT {
            passes = false;
            reject_reason = Some("ramachandran:too_many_outliers".to_string());
        } else if favored_fraction < cfg.min_favored_fraction && total >= 20 {
            passes = false;
            reject_reason = Some("ramachandran:favored_too_low".to_string());
        } else if cis_non_pro > cfg.max_cis_non_pro {
            passes = false;
            reject_reason = Some("ramachandran:cis_non_pro".to_string());
        } else if omega_trans_out > cfg.max_trans_outliers {
            passes = false;
            reject_reason = Some("ramachandran:omega_non_planar".to_string());
        }
    }

    worst_buf.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal));
    worst_buf.truncate(5);
    let worst_residues = worst_buf.into_iter().map(|(_, idx)| idx).collect();

    RamachandranReport {
        total_evaluated: total,
        favored,
        allowed,
        outlier,
        favored_fraction,
        outlier_fraction,
        worst_residues,
        omega_evaluated: omega_total,
        omega_trans_outliers: omega_trans_out,
        cis_pro_count: cis_pro,
        cis_non_pro_count: cis_non_pro,
        passes_thresholds: passes,
        reject_reason,
    }
}

/// Public classifier for the `per_residue` stage. Returns `0` = favored,
/// `1` = allowed, `2` = outlier. `omega_prev` is the ω of the peptide bond
/// entering the residue (needed to tell cis- from trans-proline); pass
/// `None` when unknown.
pub fn classify_zone_public(phi: f32, psi: f32, aa_i: u8, aa_next: u8, omega_prev: Option<f32>) -> u8 {
    let class = class_for(aa_i, Some(aa_next), omega_prev);
    zone_for_value(contour_value(phi, psi, class), class).as_code()
}

/// Contour value for the `per_residue` stage's `rama_score` column: the
/// MolProbity score (× 0.01), continuous, higher is more typical.
pub fn rama_score_public(phi: f32, psi: f32, aa_i: u8, aa_next: u8, omega_prev: Option<f32>) -> f32 {
    let class = class_for(aa_i, Some(aa_next), omega_prev);
    contour_value(phi, psi, class)
}

fn push_worst(buf: &mut Vec<(f32, usize)>, score: f32, idx: usize) {
    if buf.len() < 16 {
        buf.push((score, idx));
        return;
    }
    let (mut min_i, mut min_v) = (0, buf[0].0);
    for (i, &(s, _)) in buf.iter().enumerate().skip(1) {
        if s < min_v {
            min_i = i;
            min_v = s;
        }
    }
    if score > min_v {
        buf[min_i] = (score, idx);
    }
}

/// Compute a torsion angle in degrees from four points. Returns `None` if
/// any coordinate is NaN or the two crossing vectors are degenerate.
/// Twelve-scalar adapter onto the shared, sign-validated
/// `core::geom::dihedral`.
#[inline]
fn dihedral(
    ax: f32, ay: f32, az: f32,
    bx: f32, by: f32, bz: f32,
    cx: f32, cy: f32, cz: f32,
    dx: f32, dy: f32, dz: f32,
) -> Option<f32> {
    crate::core::geom::dihedral([ax, ay, az], [bx, by, bz], [cx, cy, cz], [dx, dy, dz])
}




#[cfg(test)]
#[path = "ramachandran_tests.rs"]
mod tests;
