use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::geometry::{GeometryConfig, approx_hbonds::ApproxHbondReport};

#[derive(Debug, Serialize, Clone)]
pub struct UnsatisfiedPolarReport {
    pub unsatisfied_buried_polar_count: usize,
    pub rate_per_residue: f32,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
    pub worst_residues: Vec<usize>,
}

pub fn compute_unsatisfied_polar(
    protein: &Protein,
    mask: &[u8],
    cfg: &GeometryConfig,
    hbonds: Option<&ApproxHbondReport>,
) -> UnsatisfiedPolarReport {
    let mut unsat = 0usize;
    let mut worst_residues = Vec::new();
    let mut hbonded = std::collections::HashSet::new();
    if let Some(report) = hbonds {
        for (res_idx, _kind) in &report.hbonded_atoms {
            hbonded.insert(*res_idx);
        }
    }

    let mut total = 0usize;
    for i in 0..protein.n_res {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        total += 1;
        let buried = local_contacts(protein, mask, i, 8.0) >= 10;
        if !buried {
            continue;
        }
        let has_polar = !protein.n_x[i].is_nan() || !protein.o_x[i].is_nan();
        if !has_polar {
            continue;
        }
        if !hbonded.contains(&i) {
            unsat += 1;
            if worst_residues.len() < 5 {
                worst_residues.push(i);
            }
        }
    }

    let total = total.max(1) as f32;
    let rate = unsat as f32 / total;
    let mut passes = true;
    let mut reject_reason = None;
    if unsat > cfg.unsatisfied_polar_max {
        passes = false;
        reject_reason = Some("unsatisfied_polar:too_many".to_string());
    }

    UnsatisfiedPolarReport {
        unsatisfied_buried_polar_count: unsat,
        rate_per_residue: rate,
        passes_thresholds: passes,
        reject_reason,
        worst_residues,
    }
}

fn local_contacts(protein: &Protein, mask: &[u8], idx: usize, radius: f32) -> usize {
    crate::core::simd::local_contacts::count_local_contacts_same_chain(protein, mask, idx, radius)
}
