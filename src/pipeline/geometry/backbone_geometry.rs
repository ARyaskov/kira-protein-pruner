use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::geometry::GeometryConfig;

#[derive(Debug, Serialize, Clone)]
pub struct BackboneGeometryReport {
    pub bond_outliers: usize,
    pub angle_outliers: usize,
    pub dihedral_outliers: usize,
    /// Number of checks actually executed (i.e. all atoms present, no NaN).
    /// Previously this was incremented unconditionally; that artificially
    /// lowered `fraction_outliers` on structures with many missing atoms,
    /// silently letting damaged inputs through the filter.
    pub total_checked: usize,
    /// Number of checks skipped because at least one required atom was missing
    /// or had NaN coordinates. Surfaced for diagnostics — a high skip rate
    /// means parser fed in an incomplete structure.
    pub skipped_missing_atoms: usize,
    pub fraction_outliers: f32,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
    pub worst_residues: Vec<usize>,
}

pub fn compute_backbone_geometry(
    protein: &Protein,
    mask: &[u8],
    cfg: &GeometryConfig,
) -> BackboneGeometryReport {
    let mut bond_outliers = 0usize;
    let mut angle_outliers = 0usize;
    let mut dihedral_outliers = 0usize;
    let mut total_checked = 0usize;
    let mut skipped = 0usize;
    let mut worst_residues = Vec::new();


    for i in 0..protein.n_res {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }

        if i + 1 < protein.n_res && protein.chain_id[i] == protein.chain_id[i + 1] {
            match check_bond(
                protein.n_x[i + 1], protein.n_y[i + 1], protein.n_z[i + 1],
                protein.c_x[i], protein.c_y[i], protein.c_z[i],
                1.20, 1.45,
            ) {
                Some(true) => total_checked += 1,
                Some(false) => {
                    total_checked += 1;
                    bond_outliers += 1;
                    push_worst(&mut worst_residues, i);
                }
                None => skipped += 1,
            }
        }

        match check_bond(
            protein.n_x[i], protein.n_y[i], protein.n_z[i],
            protein.ca_x[i], protein.ca_y[i], protein.ca_z[i],
            1.35, 1.55,
        ) {
            Some(true) => total_checked += 1,
            Some(false) => {
                total_checked += 1;
                bond_outliers += 1;
                push_worst(&mut worst_residues, i);
            }
            None => skipped += 1,
        }

        match check_bond(
            protein.ca_x[i], protein.ca_y[i], protein.ca_z[i],
            protein.c_x[i], protein.c_y[i], protein.c_z[i],
            1.40, 1.60,
        ) {
            Some(true) => total_checked += 1,
            Some(false) => {
                total_checked += 1;
                bond_outliers += 1;
                push_worst(&mut worst_residues, i);
            }
            None => skipped += 1,
        }

        match check_bond(
            protein.c_x[i], protein.c_y[i], protein.c_z[i],
            protein.o_x[i], protein.o_y[i], protein.o_z[i],
            1.15, 1.35,
        ) {
            Some(true) => total_checked += 1,
            Some(false) => {
                total_checked += 1;
                bond_outliers += 1;
                push_worst(&mut worst_residues, i);
            }
            None => skipped += 1,
        }

        if let Some(angle) = angle_deg(
            protein.n_x[i], protein.n_y[i], protein.n_z[i],
            protein.ca_x[i], protein.ca_y[i], protein.ca_z[i],
            protein.c_x[i], protein.c_y[i], protein.c_z[i],
        ) {
            total_checked += 1;
            if !in_range(angle, 100.0, 130.0) {
                angle_outliers += 1;
                push_worst(&mut worst_residues, i);
            }
        } else {
            skipped += 1;
        }

        if i + 1 < protein.n_res && protein.chain_id[i] == protein.chain_id[i + 1] {
            if let Some(omega) = dihedral_deg(
                protein.ca_x[i], protein.ca_y[i], protein.ca_z[i],
                protein.c_x[i], protein.c_y[i], protein.c_z[i],
                protein.n_x[i + 1], protein.n_y[i + 1], protein.n_z[i + 1],
                protein.ca_x[i + 1], protein.ca_y[i + 1], protein.ca_z[i + 1],
            ) {
                total_checked += 1;
                let abs_omega = omega.abs();
                let trans_ok = (150.0..=180.0).contains(&abs_omega);
                let cis_ok = abs_omega <= 30.0;
                if !(trans_ok || cis_ok) {
                    dihedral_outliers += 1;
                    push_worst(&mut worst_residues, i);
                }
            } else {
                skipped += 1;
            }
        }
    }

    let fraction_outliers = if total_checked > 0 {
        (bond_outliers + angle_outliers + dihedral_outliers) as f32 / total_checked as f32
    } else {
        0.0
    };
    let mut passes = true;
    let mut reject_reason = None;
    if fraction_outliers > cfg.backbone_outlier_fraction_max {
        passes = false;
        reject_reason = Some("backbone_geometry:outliers".to_string());
    } else if total_checked == 0 && skipped > 0 {
        passes = false;
        reject_reason = Some("backbone_geometry:no_complete_residues".to_string());
    }

    BackboneGeometryReport {
        bond_outliers,
        angle_outliers,
        dihedral_outliers,
        total_checked,
        skipped_missing_atoms: skipped,
        fraction_outliers,
        passes_thresholds: passes,
        reject_reason,
        worst_residues,
    }
}

/// Returns:
///   * `Some(true)`  — bond present and within [min, max]
///   * `Some(false)` — bond present but length outside [min, max] (outlier)
///   * `None`        — at least one atom missing (NaN); caller should not
///                     count this as either pass or fail.
fn check_bond(
    ax: f32, ay: f32, az: f32, bx: f32, by: f32, bz: f32, min: f32, max: f32,
) -> Option<bool> {
    if ax.is_nan() || bx.is_nan() {
        return None;
    }
    let dx = ax - bx;
    let dy = ay - by;
    let dz = az - bz;
    let dist = (dx * dx + dy * dy + dz * dz).sqrt();
    Some(dist >= min && dist <= max)
}

fn angle_deg(
    ax: f32,
    ay: f32,
    az: f32,
    bx: f32,
    by: f32,
    bz: f32,
    cx: f32,
    cy: f32,
    cz: f32,
) -> Option<f32> {
    if ax.is_nan() || bx.is_nan() || cx.is_nan() {
        return None;
    }
    let v1 = [ax - bx, ay - by, az - bz];
    let v2 = [cx - bx, cy - by, cz - bz];
    let dot = v1[0] * v2[0] + v1[1] * v2[1] + v1[2] * v2[2];
    let n1 = (v1[0] * v1[0] + v1[1] * v1[1] + v1[2] * v1[2]).sqrt();
    let n2 = (v2[0] * v2[0] + v2[1] * v2[1] + v2[2] * v2[2]).sqrt();
    if n1 == 0.0 || n2 == 0.0 {
        return None;
    }
    let cos = (dot / (n1 * n2)).clamp(-1.0, 1.0);
    Some(cos.acos().to_degrees())
}

fn dihedral_deg(
    ax: f32,
    ay: f32,
    az: f32,
    bx: f32,
    by: f32,
    bz: f32,
    cx: f32,
    cy: f32,
    cz: f32,
    dx: f32,
    dy: f32,
    dz: f32,
) -> Option<f32> {
    if ax.is_nan() || bx.is_nan() || cx.is_nan() || dx.is_nan() {
        return None;
    }
    let b1 = [ax - bx, ay - by, az - bz];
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
    let m1 = cross(n1n, unit(b2));
    let x = dot(n1n, n2n);
    let y = dot(m1, n2n);
    Some(y.atan2(x).to_degrees())
}

fn dot(a: [f32; 3], b: [f32; 3]) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn norm(v: [f32; 3]) -> f32 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

fn unit(v: [f32; 3]) -> [f32; 3] {
    let n = norm(v);
    if n == 0.0 {
        [0.0, 0.0, 0.0]
    } else {
        [v[0] / n, v[1] / n, v[2] / n]
    }
}

fn in_range(value: f32, min: f32, max: f32) -> bool {
    value >= min && value <= max
}

fn push_worst(worst: &mut Vec<usize>, res_idx: usize) {
    if worst.len() < 5 && !worst.contains(&res_idx) {
        worst.push(res_idx);
    }
}
