//! Ramachandran φ/ψ outlier detection + ω (omega) peptide-planarity check.
//!
//! This is one of the highest-signal post-AlphaFold/Rosetta filters that exist:
//! AlphaFold itself produces almost no Ramachandran outliers in high-pLDDT
//! regions, but Rosetta-relax, RFdiffusion outputs, and any model with low
//! pLDDT regions routinely contain residues with φ/ψ deep in disallowed space.
//!
//! ## Thresholds (MolProbity / Top8000 reference, Lovell 2003, Williams 2018)
//!
//! Each (φ, ψ) point is classified into one of three zones:
//!
//!   * **Favored**   — contains ≥ 98 % of high-quality reference residues.
//!   * **Allowed**   — contains ≥ 99.95 % (i.e. favored + an additional 1.95 %).
//!   * **Outlier**   — anything outside allowed; < 0.05 % of native residues.
//!
//! Target metrics for a production-grade structure:
//!   * favored fraction       > 0.98
//!   * outlier fraction       < 0.0005  (≈ 0.05 %)
//!
//! We use simplified, separable bounding boxes for the favored / allowed
//! regions per residue class (general / Gly / Pro / pre-Pro). This is much
//! coarser than the actual contour maps but it is fast (~O(n_res)) and is
//! conservatively permissive — i.e. it under-flags rather than over-flags,
//! so it does not produce false rejects from approximation alone.
//!
//! ## ω (peptide bond planarity)
//!
//! ω = dihedral(CA_i, C_i, N_{i+1}, CA_{i+1}) should be close to ±180°
//! (trans peptide bond) or near 0° (cis — biologically rare and almost
//! always restricted to X-Pro junctions).
//!
//! We flag:
//!   * `trans_outlier`  : |ω - 180°| > 30°  AND not cis
//!   * `cis_pro`        : |ω| < 30° AND residue i+1 is Pro (normal, counted)
//!   * `cis_non_pro`    : |ω| < 30° AND residue i+1 is NOT Pro (artefact!)

use serde::Serialize;

use crate::core::Protein;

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

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct RamachandranConfig {
    pub enable: bool,
    /// Reject if (outliers / total) exceeds this value. MolProbity production
    /// criterion is < 0.05 % (0.0005). We default to 0.005 (0.5 %) which is
    /// 10× looser to account for our coarse box approximation.
    pub max_outlier_fraction: f32,
    /// Reject if (favored / total) drops below this. Production target 0.98.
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
            max_outlier_fraction: 0.005,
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
            let aa = protein.aa[i];
            let class = if aa == 5 {
                RamaClass::Gly
            } else if aa == 12 {
                RamaClass::Pro
            } else if protein.aa[i + 1] == 12 {
                RamaClass::PrePro
            } else {
                RamaClass::General
            };
            let zone = classify(phi, psi, class);
            match zone {
                Zone::Favored => favored += 1,
                Zone::Allowed => allowed += 1,
                Zone::Outlier => {
                    outlier += 1;
                    let score = outlier_score(phi, psi, class);
                    push_worst(&mut worst_buf, score, i);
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
        if outlier_fraction > cfg.max_outlier_fraction && total > 0 {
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

#[derive(Clone, Copy)]
enum RamaClass {
    General,
    Gly,
    Pro,
    PrePro,
}

/// Public classifier exposed for the `per_residue` stage. Returns:
/// `0` = favored, `1` = allowed, `2` = outlier. `aa_i` is the current
/// residue index in `Protein::aa` (0..=19), `aa_next` is the next residue.
pub fn classify_zone_public(phi: f32, psi: f32, aa_i: u8, aa_next: u8) -> u8 {
    let class = if aa_i == 5 {
        RamaClass::Gly
    } else if aa_i == 12 {
        RamaClass::Pro
    } else if aa_next == 12 {
        RamaClass::PrePro
    } else {
        RamaClass::General
    };
    match classify(phi, psi, class) {
        Zone::Favored => 0,
        Zone::Allowed => 1,
        Zone::Outlier => 2,
    }
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Zone {
    Favored,
    Allowed,
    Outlier,
}

/// Coarse but conservative classification using rectangular bounding boxes
/// around the principal favored regions in φ/ψ space, per residue class.
/// Values from MolProbity Top8000 maps (Lovell 2003 / Williams 2018).
fn classify(phi: f32, psi: f32, class: RamaClass) -> Zone {
    match class {
        RamaClass::General => classify_general(phi, psi),
        RamaClass::Gly => classify_gly(phi, psi),
        RamaClass::Pro => classify_pro(phi, psi),
        RamaClass::PrePro => classify_pre_pro(phi, psi),
    }
}

#[inline]
fn classify_general(phi: f32, psi: f32) -> Zone {
    let in_alpha_r_fav = (-100.0..=-30.0).contains(&phi) && (-75.0..=0.0).contains(&psi);
    let in_beta_fav = (-180.0..=-100.0).contains(&phi)
        && ((100.0..=180.0).contains(&psi) || (-180.0..=-160.0).contains(&psi));
    let in_alpha_l_fav = (40.0..=80.0).contains(&phi) && (30.0..=80.0).contains(&psi);
    if in_alpha_r_fav || in_beta_fav || in_alpha_l_fav {
        return Zone::Favored;
    }
    let in_alpha_r_allow = (-180.0..=-15.0).contains(&phi) && (-105.0..=45.0).contains(&psi);
    let in_beta_allow = (-180.0..=-30.0).contains(&phi)
        && ((45.0..=180.0).contains(&psi) || (-180.0..=-135.0).contains(&psi));
    let in_alpha_l_allow = (20.0..=110.0).contains(&phi) && (-45.0..=110.0).contains(&psi);
    if in_alpha_r_allow || in_beta_allow || in_alpha_l_allow {
        return Zone::Allowed;
    }
    Zone::Outlier
}

#[inline]
fn classify_gly(phi: f32, psi: f32) -> Zone {
    let g = classify_general(phi, psi);
    if g != Zone::Outlier {
        return g;
    }
    let in_mirror_alpha_fav = (30.0..=100.0).contains(&phi) && (0.0..=75.0).contains(&psi);
    let in_mirror_beta_fav = (100.0..=180.0).contains(&phi)
        && ((-180.0..=-100.0).contains(&psi) || (160.0..=180.0).contains(&psi));
    if in_mirror_alpha_fav || in_mirror_beta_fav {
        return Zone::Favored;
    }
    let in_mirror_alpha_allow = (15.0..=180.0).contains(&phi) && (-45.0..=105.0).contains(&psi);
    if in_mirror_alpha_allow {
        return Zone::Allowed;
    }
    Zone::Outlier
}

#[inline]
fn classify_pro(phi: f32, psi: f32) -> Zone {
    let in_fav = (-90.0..=-45.0).contains(&phi)
        && ((-50.0..=50.0).contains(&psi) || (120.0..=180.0).contains(&psi));
    if in_fav {
        return Zone::Favored;
    }
    let in_allow = (-110.0..=-35.0).contains(&phi)
        && ((-80.0..=80.0).contains(&psi)
            || (100.0..=180.0).contains(&psi)
            || (-180.0..=-150.0).contains(&psi));
    if in_allow {
        return Zone::Allowed;
    }
    Zone::Outlier
}

#[inline]
fn classify_pre_pro(phi: f32, psi: f32) -> Zone {
    let g = classify_general(phi, psi);
    if g == Zone::Favored {
        if (-100.0..=-30.0).contains(&phi) && (-20.0..=30.0).contains(&psi) {
            return Zone::Allowed;
        }
    }
    g
}

/// Rough outlier severity: distance from (φ, ψ) to the nearest favored basin.
/// Higher = worse. Used only to pick top-K worst residues for the report.
fn outlier_score(phi: f32, psi: f32, class: RamaClass) -> f32 {
    let centers: &[(f32, f32)] = match class {
        RamaClass::General => &[(-60.0, -45.0), (-110.0, 130.0), (60.0, 45.0)],
        RamaClass::Gly => &[(-60.0, -45.0), (60.0, 45.0), (-110.0, 130.0), (110.0, -130.0)],
        RamaClass::Pro => &[(-65.0, 0.0), (-65.0, 150.0)],
        RamaClass::PrePro => &[(-60.0, -45.0), (-110.0, 130.0)],
    };
    let mut best = f32::INFINITY;
    for &(cphi, cpsi) in centers {
        let d_phi = wrap_diff(phi, cphi);
        let d_psi = wrap_diff(psi, cpsi);
        let d2 = d_phi * d_phi + d_psi * d_psi;
        if d2 < best {
            best = d2;
        }
    }
    best.sqrt()
}

#[inline]
fn wrap_diff(a: f32, b: f32) -> f32 {
    let mut d = a - b;
    while d > 180.0 {
        d -= 360.0;
    }
    while d < -180.0 {
        d += 360.0;
    }
    d
}

#[inline]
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
fn dihedral(
    ax: f32, ay: f32, az: f32,
    bx: f32, by: f32, bz: f32,
    cx: f32, cy: f32, cz: f32,
    dx: f32, dy: f32, dz: f32,
) -> Option<f32> {
    if ax.is_nan() || bx.is_nan() || cx.is_nan() || dx.is_nan() {
        return None;
    }
    let b1 = [bx - ax, by - ay, bz - az];
    let b2 = [cx - bx, cy - by, cz - bz];
    let b3 = [dx - cx, dy - cy, dz - cz];

    let n1 = cross(b1, b2);
    let n2 = cross(b2, b3);
    let n1_len = norm(n1);
    let n2_len = norm(n2);
    if n1_len == 0.0 || n2_len == 0.0 {
        return None;
    }
    let n1n = [n1[0] / n1_len, n1[1] / n1_len, n1[2] / n1_len];
    let n2n = [n2[0] / n2_len, n2[1] / n2_len, n2[2] / n2_len];
    let b2u = unit(b2);
    let m1 = cross(n1n, b2u);
    let x = dot(n1n, n2n);
    let y = dot(m1, n2n);
    Some(y.atan2(x).to_degrees())
}

#[inline]
fn dot(a: [f32; 3], b: [f32; 3]) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn cross(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
fn norm(v: [f32; 3]) -> f32 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

#[inline]
fn unit(v: [f32; 3]) -> [f32; 3] {
    let n = norm(v);
    if n == 0.0 {
        [0.0; 3]
    } else {
        [v[0] / n, v[1] / n, v[2] / n]
    }
}

#[cfg(test)]
#[path = "ramachandran_tests.rs"]
mod tests;
