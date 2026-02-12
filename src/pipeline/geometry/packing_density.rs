use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::geometry::GeometryConfig;

#[derive(Debug, Serialize, Clone)]
pub struct PackingDensityReport {
    pub void_fraction: f32,
    pub packing_score: f32,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

pub fn compute_packing_density(
    protein: &Protein,
    mask: &[u8],
    cfg: &GeometryConfig,
) -> PackingDensityReport {
    let mut total = 0usize;
    let mut low_density = 0usize;
    for i in 0..protein.n_res {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        total += 1;
        let neighbors = local_contacts(protein, mask, i, 10.0);
        if neighbors < 6 {
            low_density += 1;
        }
    }
    let total = total.max(1);
    let void_fraction = low_density as f32 / total as f32;
    let packing_score = (1.0 - void_fraction).clamp(0.0, 1.0);
    let mut passes = true;
    let mut reject_reason = None;
    if void_fraction > cfg.packing_void_fraction_max {
        passes = false;
        reject_reason = Some("packing_density:too_loose".to_string());
    }
    PackingDensityReport {
        void_fraction,
        packing_score,
        passes_thresholds: passes,
        reject_reason,
    }
}

fn local_contacts(protein: &Protein, mask: &[u8], idx: usize, radius: f32) -> usize {
    crate::core::simd::local_contacts::count_local_contacts_same_chain(protein, mask, idx, radius)
}
