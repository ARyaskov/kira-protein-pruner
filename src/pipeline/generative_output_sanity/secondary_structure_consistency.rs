use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::generative_output_sanity::{DesignConstraints, GenerativeSanityConfig};
use crate::pipeline::secondary::compute_secondary_labels;

#[derive(Debug, Serialize, Clone)]
pub struct SecondaryConsistencyReport {
    pub expected_pattern: Option<String>,
    pub alpha_fraction: f32,
    pub beta_fraction: f32,
    pub deviation_score: f32,
    pub reject_code: Option<String>,
}

pub fn compute_secondary_structure_consistency(
    protein: &Protein,
    mask: &[u8],
    // Precomputed secondary-structure labels for this protein and mask.
    // `None` recomputes them; the stage passes the batch's cached
    // assignment so DSSP runs once per input rather than once per stage.
    labels: Option<&[u8]>,
    constraints: &DesignConstraints,
    cfg: &GenerativeSanityConfig,
) -> SecondaryConsistencyReport {
    let owned;
    let labels: &[u8] = match labels {
        Some(l) if l.len() == protein.n_res => l,
        _ => {
            owned = compute_secondary_labels(protein, mask);
            &owned
        }
    };
    let (alpha, beta, total) = count_fractions(labels, mask);
    let alpha_fraction = if total > 0 {
        alpha as f32 / total as f32
    } else {
        0.0
    };
    let beta_fraction = if total > 0 {
        beta as f32 / total as f32
    } else {
        0.0
    };

    let mut expected_alpha = constraints.expected_alpha_fraction;
    let mut expected_beta = constraints.expected_beta_fraction;
    let expected_pattern = constraints.expected_pattern.clone();

    if let Some(pattern) = expected_pattern.as_deref() {
        match pattern {
            "alpha_bundle" => {
                expected_alpha = Some(0.6);
                expected_beta = Some(0.05);
            }
            "beta_sheet" => {
                expected_alpha = Some(0.1);
                expected_beta = Some(0.5);
            }
            _ => {}
        }
    }

    let tolerance = constraints
        .ss_tolerance
        .unwrap_or(cfg.ss_fraction_tolerance);
    let mut deviation = 0.0;
    if let Some(exp) = expected_alpha {
        deviation += (alpha_fraction - exp).abs();
    }
    if let Some(exp) = expected_beta {
        deviation += (beta_fraction - exp).abs();
    }

    let mut reject_code = None;
    if deviation > tolerance {
        reject_code = Some("gen_sanity:ss_mismatch".to_string());
    }

    SecondaryConsistencyReport {
        expected_pattern,
        alpha_fraction,
        beta_fraction,
        deviation_score: deviation,
        reject_code,
    }
}

fn count_fractions(labels: &[u8], mask: &[u8]) -> (usize, usize, usize) {
    let mut alpha = 0usize;
    let mut beta = 0usize;
    let mut total = 0usize;
    for (i, label) in labels.iter().enumerate() {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        total += 1;
        if *label == 1 {
            alpha += 1;
        } else if *label == 2 {
            beta += 1;
        }
    }
    (alpha, beta, total)
}
