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

/// Parse either a one-letter (`A`, `G`, `K`, …) or three-letter (`ALA`, `GLY`,
/// `LYS`, …) amino-acid code into the canonical 0..=19 index used by
/// `Protein::aa`. Returns `None` for unknown codes or empty input.
///
/// Case-insensitive. Whitespace is stripped.
///
/// Previously this function looked at only the first character of the input,
/// silently turning `"GLU"` into `'G'` (Gly, index 5) instead of `'E'` (Glu,
/// index 3) — a critical bug that broke every user who fed in 3-letter codes
/// via constraints JSON.
fn aa_one_letter(code: &str) -> Option<u8> {
    let trimmed = code.trim();
    if trimmed.is_empty() {
        return None;
    }
    if trimmed.len() >= 3 {
        let upper3: [u8; 3] = {
            let bytes = trimmed.as_bytes();
            [
                bytes[0].to_ascii_uppercase(),
                bytes[1].to_ascii_uppercase(),
                bytes[2].to_ascii_uppercase(),
            ]
        };
        if let Some(idx) = three_letter_to_index(&upper3) {
            return Some(idx);
        }
    }
    if trimmed.len() == 1 {
        return one_letter_to_index(trimmed.as_bytes()[0].to_ascii_uppercase());
    }
    None
}

#[inline]
fn one_letter_to_index(c: u8) -> Option<u8> {
    match c {
        b'A' => Some(0),
        b'C' => Some(1),
        b'D' => Some(2),
        b'E' => Some(3),
        b'F' => Some(4),
        b'G' => Some(5),
        b'H' => Some(6),
        b'I' => Some(7),
        b'K' => Some(8),
        b'L' => Some(9),
        b'M' => Some(10),
        b'N' => Some(11),
        b'P' => Some(12),
        b'Q' => Some(13),
        b'R' => Some(14),
        b'S' => Some(15),
        b'T' => Some(16),
        b'V' => Some(17),
        b'W' => Some(18),
        b'Y' => Some(19),
        _ => None,
    }
}

#[inline]
fn three_letter_to_index(c: &[u8; 3]) -> Option<u8> {
    match c {
        b"ALA" => Some(0),
        b"CYS" => Some(1),
        b"ASP" => Some(2),
        b"GLU" => Some(3),
        b"PHE" => Some(4),
        b"GLY" => Some(5),
        b"HIS" => Some(6),
        b"ILE" => Some(7),
        b"LYS" => Some(8),
        b"LEU" => Some(9),
        b"MET" => Some(10),
        b"ASN" => Some(11),
        b"PRO" => Some(12),
        b"GLN" => Some(13),
        b"ARG" => Some(14),
        b"SER" => Some(15),
        b"THR" => Some(16),
        b"VAL" => Some(17),
        b"TRP" => Some(18),
        b"TYR" => Some(19),
        _ => None,
    }
}

#[cfg(test)]
#[path = "motif_preservation_tests.rs"]
mod tests;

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
