use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::generative_output_sanity::GenerativeSanityConfig;
use crate::pipeline::geometry::{GeometryConfig, GeometryReport, steric_clashes};

#[derive(Debug, Serialize, Clone)]
pub struct ClashCountReport {
    pub clash_count: usize,
    pub severe_clash_count: usize,
    pub reject_code: Option<String>,
}

pub fn compute_clash_count_after_generation(
    protein: &Protein,
    mask: &[u8],
    _geometry: Option<&GeometryReport>,
    cfg: &GenerativeSanityConfig,
) -> ClashCountReport {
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
    }
}
