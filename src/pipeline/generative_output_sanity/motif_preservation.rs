use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::generative_output_sanity::{DesignConstraints, MotifDistance};

#[derive(Debug, Serialize, Clone)]
pub struct MotifPreservationReport {
    pub preserved_fraction: f32,
    pub broken_motifs: usize,
    pub reject_code: Option<String>,
}

pub fn compute_motif_preservation(
    protein: &Protein,
    mask: &[u8],
    constraints: &DesignConstraints,
) -> MotifPreservationReport {
    let motifs = match constraints.motifs.as_ref() {
        Some(motifs) if !motifs.is_empty() => motifs,
        _ => {
            return MotifPreservationReport {
                preserved_fraction: 1.0,
                broken_motifs: 0,
                reject_code: None,
            };
        }
    };

    let mut preserved = 0usize;
    for motif in motifs {
        if motif.index >= protein.n_res {
            continue;
        }
        if mask.get(motif.index).copied().unwrap_or(1) != 0 {
            continue;
        }
        if let Some(chain) = motif.chain.as_deref() {
            if chain.as_bytes().first().copied() != Some(protein.chain_id[motif.index]) {
                continue;
            }
        }
        if let Some(aa) = motif.aa.as_deref() {
            if let Some(expected) = aa_one_letter(aa) {
                if protein.aa[motif.index] != expected {
                    continue;
                }
            }
        }
        preserved += 1;
    }

    let mut broken = motifs.len().saturating_sub(preserved);

    if let Some(distances) = constraints.distance_constraints.as_ref() {
        broken += count_distance_breaks(protein, distances);
    }

    let preserved_fraction = if motifs.is_empty() {
        1.0
    } else {
        preserved as f32 / motifs.len() as f32
    };

    let mut reject_code = None;
    if broken > 0 {
        reject_code = Some("gen_sanity:motif_broken".to_string());
    }

    MotifPreservationReport {
        preserved_fraction,
        broken_motifs: broken,
        reject_code,
    }
}

fn aa_one_letter(code: &str) -> Option<u8> {
    match code.chars().next()? {
        'A' => Some(0),
        'C' => Some(1),
        'D' => Some(2),
        'E' => Some(3),
        'F' => Some(4),
        'G' => Some(5),
        'H' => Some(6),
        'I' => Some(7),
        'K' => Some(8),
        'L' => Some(9),
        'M' => Some(10),
        'N' => Some(11),
        'P' => Some(12),
        'Q' => Some(13),
        'R' => Some(14),
        'S' => Some(15),
        'T' => Some(16),
        'V' => Some(17),
        'W' => Some(18),
        'Y' => Some(19),
        _ => None,
    }
}

fn count_distance_breaks(protein: &Protein, distances: &[MotifDistance]) -> usize {
    let mut broken = 0usize;
    for d in distances {
        if d.i >= protein.n_res || d.j >= protein.n_res {
            broken += 1;
            continue;
        }
        let dist2 = ca_dist2(protein, d.i, d.j);
        let dist = dist2.sqrt();
        if let Some(min_d) = d.min_dist {
            if dist < min_d {
                broken += 1;
                continue;
            }
        }
        if let Some(max_d) = d.max_dist {
            if dist > max_d {
                broken += 1;
            }
        }
    }
    broken
}

fn ca_dist2(protein: &Protein, i: usize, j: usize) -> f32 {
    let dx = protein.ca_x[j] - protein.ca_x[i];
    let dy = protein.ca_y[j] - protein.ca_y[i];
    let dz = protein.ca_z[j] - protein.ca_z[i];
    dx * dx + dy * dy + dz * dz
}
