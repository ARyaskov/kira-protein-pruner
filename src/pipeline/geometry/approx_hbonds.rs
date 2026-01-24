use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::geometry::GeometryConfig;

#[derive(Debug, Serialize, Clone)]
pub struct ApproxHbondReport {
    pub total_hbonds: usize,
    pub backbone_backbone: usize,
    pub hbonds_per_residue: f32,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
    pub hbonded_atoms: Vec<(usize, AtomKind)>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub enum AtomKind {
    N,
    O,
}

pub fn compute_approx_hbonds(
    protein: &Protein,
    mask: &[u8],
    cfg: &GeometryConfig,
) -> ApproxHbondReport {
    let mut total = 0usize;
    let mut backbone = 0usize;
    let mut hbonded_atoms = Vec::new();

    let donors = collect_donors(protein, mask);
    let acceptors = collect_acceptors(protein, mask);
    let max_dist2 = 3.5f32 * 3.5f32;

    for d in &donors {
        for a in &acceptors {
            if d.res_idx == a.res_idx && d.chain_id == a.chain_id {
                continue;
            }
            let dx = d.x - a.x;
            let dy = d.y - a.y;
            let dz = d.z - a.z;
            let dist2 = dx * dx + dy * dy + dz * dz;
            if dist2 > max_dist2 {
                continue;
            }
            let angle_d = angle_deg(d.prev_x, d.prev_y, d.prev_z, d.x, d.y, d.z, a.x, a.y, a.z);
            let angle_a = angle_deg(d.x, d.y, d.z, a.x, a.y, a.z, a.prev_x, a.prev_y, a.prev_z);
            if angle_d.unwrap_or(180.0) >= 120.0 && angle_a.unwrap_or(180.0) >= 120.0 {
                total += 1;
                backbone += 1;
                hbonded_atoms.push((d.res_idx, AtomKind::N));
                hbonded_atoms.push((a.res_idx, AtomKind::O));
            }
        }
    }

    let residues = protein.n_res.max(1) as f32;
    let hbonds_per_residue = total as f32 / residues;
    let mut passes = true;
    let mut reject_reason = None;
    if total < cfg.min_hbonds {
        passes = false;
        reject_reason = Some("approx_hbonds:too_few".to_string());
    }

    ApproxHbondReport {
        total_hbonds: total,
        backbone_backbone: backbone,
        hbonds_per_residue,
        passes_thresholds: passes,
        reject_reason,
        hbonded_atoms,
    }
}

#[derive(Clone, Copy)]
struct Donor {
    res_idx: usize,
    chain_id: u8,
    x: f32,
    y: f32,
    z: f32,
    prev_x: f32,
    prev_y: f32,
    prev_z: f32,
}

#[derive(Clone, Copy)]
struct Acceptor {
    res_idx: usize,
    chain_id: u8,
    x: f32,
    y: f32,
    z: f32,
    prev_x: f32,
    prev_y: f32,
    prev_z: f32,
}

fn collect_donors(protein: &Protein, mask: &[u8]) -> Vec<Donor> {
    let mut donors = Vec::new();
    for i in 0..protein.n_res {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        if protein.n_x[i].is_nan() || protein.ca_x[i].is_nan() {
            continue;
        }
        donors.push(Donor {
            res_idx: i,
            chain_id: protein.chain_id[i],
            x: protein.n_x[i],
            y: protein.n_y[i],
            z: protein.n_z[i],
            prev_x: protein.ca_x[i],
            prev_y: protein.ca_y[i],
            prev_z: protein.ca_z[i],
        });
    }
    donors
}

fn collect_acceptors(protein: &Protein, mask: &[u8]) -> Vec<Acceptor> {
    let mut acceptors = Vec::new();
    for i in 0..protein.n_res {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        if protein.o_x[i].is_nan() || protein.c_x[i].is_nan() {
            continue;
        }
        acceptors.push(Acceptor {
            res_idx: i,
            chain_id: protein.chain_id[i],
            x: protein.o_x[i],
            y: protein.o_y[i],
            z: protein.o_z[i],
            prev_x: protein.c_x[i],
            prev_y: protein.c_y[i],
            prev_z: protein.c_z[i],
        });
    }
    acceptors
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
