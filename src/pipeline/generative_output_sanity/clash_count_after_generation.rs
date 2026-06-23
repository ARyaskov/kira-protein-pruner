use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::generative_output_sanity::GenerativeSanityConfig;
use crate::pipeline::geometry::{GeometryConfig, GeometryReport, steric_clashes};

#[derive(Debug, Serialize, Clone)]
pub struct ClashCountReport {
    pub clash_count: usize,
    pub severe_clash_count: usize,
    pub reject_code: Option<String>,
    /// `true` if this report was produced by *re-running* the steric clash
    /// detector. `false` if we reused a pre-computed `GeometryReport`
    /// (saving an O(N) cell-grid build + cross-pair pass).
    pub recomputed: bool,
}

pub fn compute_clash_count_after_generation(
    protein: &Protein,
    mask: &[u8],
    geometry: Option<&GeometryReport>,
    cfg: &GenerativeSanityConfig,
) -> ClashCountReport {
    if let Some(geom) = geometry {
        if let Some(sc) = &geom.steric_clashes {
            let total = sc.total_clashes;
            let severe = sc.severe_clashes;
            let mut reject_code = None;
            if total > cfg.max_clashes || severe > cfg.max_severe_clashes {
                reject_code = Some("gen_sanity:too_many_clashes".to_string());
            }
            return ClashCountReport {
                clash_count: total,
                severe_clash_count: severe,
                reject_code,
                recomputed: false,
            };
        }
    }

    let geom_cfg = GeometryConfig {
        max_clashes: cfg.max_clashes,
        max_severe_clashes: cfg.max_severe_clashes,
        ..GeometryConfig::default()
    };
    let report = steric_clashes::compute_steric_clashes(protein, mask, &geom_cfg);
    let mut reject_code = None;
    if report.total_clashes > cfg.max_clashes || report.severe_clashes > cfg.max_severe_clashes {
        reject_code = Some("gen_sanity:too_many_clashes".to_string());
    }
    ClashCountReport {
        clash_count: report.total_clashes,
        severe_clash_count: report.severe_clashes,
        reject_code,
        recomputed: true,
    }
}
