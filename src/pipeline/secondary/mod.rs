use anyhow::{Result, anyhow};
use serde::Serialize;
use std::path::PathBuf;

use crate::core::{Batch, RunReport, Stage};

#[derive(Debug, Serialize, Clone)]
pub struct Stage2SecondaryStats {
    pub helix_residues: usize,
    pub strand_residues: usize,
    pub loop_residues: usize,
    pub short_loop_residues: usize,
    pub long_loop_residues: usize,
    pub loop_segments: usize,
    pub max_loop_len: usize,
    pub helix_segments: usize,
    pub strand_segments: usize,
    pub max_helix_len: usize,
    pub max_strand_len: usize,
    pub helix_loop_helix: usize,
    pub loop_fraction: f32,
}

pub struct Stage2Secondary {
    min_helix_len: usize,
    min_strand_len: usize,
    max_loop_fraction: f32,
    min_hlh: usize,
    long_loop_min_len: usize,
}

#[derive(Debug, Clone)]
pub struct LoopSegment {
    pub chain_id: u8,
    pub start_res: usize,
    pub end_res: usize,
    pub length: usize,
    pub connects_structured: bool,
}

impl Stage2Secondary {
    pub fn new(
        min_helix_len: usize,
        min_strand_len: usize,
        max_loop_fraction: f32,
        min_hlh: usize,
        long_loop_min_len: usize,
    ) -> Self {
        Self {
            min_helix_len,
            min_strand_len,
            max_loop_fraction,
            min_hlh,
            long_loop_min_len,
        }
    }
}

impl Stage for Stage2Secondary {
    fn name(&self) -> &'static str {
        "stage2_5_secondary"
    }

    fn run(&self, _inputs: &[PathBuf], batch: &mut Batch, report: &mut RunReport) -> Result<()> {
        if report.entries.len() != batch.proteins.len() {
            return Err(anyhow!(
                "report entries ({}) do not match proteins ({})",
                report.entries.len(),
                batch.proteins.len()
            ));
        }
        if batch.bad_masks.len() != batch.proteins.len() {
            return Err(anyhow!("missing bad-region masks"));
        }

        for idx in 0..batch.proteins.len() {
            let protein = &batch.proteins[idx];
            let mask = &batch.bad_masks[idx];
            let (stats, reject_reason, labels) = compute_secondary_stats_with_labels(
                protein,
                mask,
                self.min_helix_len,
                self.min_strand_len,
                self.max_loop_fraction,
                self.min_hlh,
                self.long_loop_min_len,
            )?;
            let entry = &mut report.entries[idx];
            entry.stage2_5 = Some(stats);
            if batch.secondary_labels.len() != batch.proteins.len() {
                batch.secondary_labels = vec![None; batch.proteins.len()];
            }
            batch.secondary_labels[idx] = Some(labels);
            if let Some(reason) = reject_reason {
                entry.reject = true;
                if entry.reject_reason.is_none() {
                    entry.reject_reason = Some(reason);
                }
            }
        }

        Ok(())
    }
}

pub(crate) fn compute_secondary_stats(
    protein: &crate::core::Protein,
    mask: &[u8],
    min_helix_len: usize,
    min_strand_len: usize,
    max_loop_fraction: f32,
    min_hlh: usize,
    long_loop_min_len: usize,
) -> Result<(Stage2SecondaryStats, Option<String>)> {
    let (stats, reject, _labels) = compute_secondary_stats_with_labels(
        protein,
        mask,
        min_helix_len,
        min_strand_len,
        max_loop_fraction,
        min_hlh,
        long_loop_min_len,
    )?;
    Ok((stats, reject))
}

pub(crate) fn compute_secondary_stats_from_labels(
    protein: &crate::core::Protein,
    mask: &[u8],
    labels: &[u8],
    min_helix_len: usize,
    min_strand_len: usize,
    max_loop_fraction: f32,
    min_hlh: usize,
    long_loop_min_len: usize,
) -> Result<(Stage2SecondaryStats, Option<String>)> {
    let n = protein.n_res;
    if n < 4 || mask.len() != n || labels.len() != n {
        let stats = Stage2SecondaryStats {
            helix_residues: 0,
            strand_residues: 0,
            loop_residues: 0,
            short_loop_residues: 0,
            long_loop_residues: 0,
            loop_segments: 0,
            max_loop_len: 0,
            helix_segments: 0,
            strand_segments: 0,
            max_helix_len: 0,
            max_strand_len: 0,
            helix_loop_helix: 0,
            loop_fraction: 0.0,
        };
        return Ok((stats, None));
    }

    let mut helix_segments = 0usize;
    let mut strand_segments = 0usize;
    let mut helix_residues = 0usize;
    let mut strand_residues = 0usize;
    let mut loop_residues = 0usize;
    let mut short_loop_residues = 0usize;
    let mut long_loop_residues = 0usize;
    let mut loop_segments = 0usize;
    let mut max_loop_len = 0usize;
    let mut max_helix_len = 0usize;
    let mut max_strand_len = 0usize;

    let effective =
        apply_secondary_thresholds(protein, mask, labels, min_helix_len, min_strand_len);

    let mut i = 0usize;
    while i < n {
        if mask[i] != 0 {
            i += 1;
            continue;
        }
        let chain_id = protein.chain_id[i];
        let label = effective[i];
        if label == 0 {
            let mut len = 1usize;
            i += 1;
            while i < n && mask[i] == 0 && effective[i] == 0 && protein.chain_id[i] == chain_id {
                len += 1;
                i += 1;
            }
            loop_segments += 1;
            if len > max_loop_len {
                max_loop_len = len;
            }
            if len >= long_loop_min_len {
                long_loop_residues += len;
                loop_residues += len;
            } else {
                short_loop_residues += len;
            }
            continue;
        }
        let mut len = 1usize;
        i += 1;
        while i < n && mask[i] == 0 && effective[i] == label && protein.chain_id[i] == chain_id {
            len += 1;
            i += 1;
        }
        if label == 1 {
            if len >= min_helix_len {
                helix_segments += 1;
                helix_residues += len;
                if len > max_helix_len {
                    max_helix_len = len;
                }
            } else {
                short_loop_residues += len;
            }
        } else if label == 2 {
            if len >= min_strand_len {
                strand_segments += 1;
                strand_residues += len;
                if len > max_strand_len {
                    max_strand_len = len;
                }
            } else {
                short_loop_residues += len;
            }
        }
    }

    let valid_residues = helix_residues + strand_residues + loop_residues + short_loop_residues;
    let loop_fraction = if valid_residues > 0 {
        loop_residues as f32 / valid_residues as f32
    } else {
        0.0
    };

    let helix_loop_helix =
        count_helix_loop_helix(effective.as_slice(), mask, protein.chain_id.as_slice());

    let stats = Stage2SecondaryStats {
        helix_residues,
        strand_residues,
        loop_residues,
        short_loop_residues,
        long_loop_residues,
        loop_segments,
        max_loop_len,
        helix_segments,
        strand_segments,
        max_helix_len,
        max_strand_len,
        helix_loop_helix,
        loop_fraction,
    };

    let mut reject_reason = None;
    if loop_fraction > max_loop_fraction {
        reject_reason = Some("loop_fraction_high".to_string());
    } else if helix_segments == 0 && strand_segments == 0 {
        reject_reason = Some("no_secondary_structure".to_string());
    } else if helix_loop_helix < min_hlh {
        reject_reason = Some("no_helix_loop_helix".to_string());
    }

    Ok((stats, reject_reason))
}

pub(crate) fn compute_secondary_stats_with_labels(
    protein: &crate::core::Protein,
    mask: &[u8],
    min_helix_len: usize,
    min_strand_len: usize,
    max_loop_fraction: f32,
    min_hlh: usize,
    long_loop_min_len: usize,
) -> Result<(Stage2SecondaryStats, Option<String>, Vec<u8>)> {
    let n = protein.n_res;
    if n < 4 || mask.len() != n {
        let stats = Stage2SecondaryStats {
            helix_residues: 0,
            strand_residues: 0,
            loop_residues: 0,
            short_loop_residues: 0,
            long_loop_residues: 0,
            loop_segments: 0,
            max_loop_len: 0,
            helix_segments: 0,
            strand_segments: 0,
            max_helix_len: 0,
            max_strand_len: 0,
            helix_loop_helix: 0,
            loop_fraction: 0.0,
        };
        return Ok((stats, None, vec![0u8; n]));
    }

    let labels = compute_secondary_labels(protein, mask);

    let mut helix_segments = 0usize;
    let mut strand_segments = 0usize;
    let mut helix_residues = 0usize;
    let mut strand_residues = 0usize;
    let mut loop_residues = 0usize;
    let mut short_loop_residues = 0usize;
    let mut long_loop_residues = 0usize;
    let mut loop_segments = 0usize;
    let mut max_loop_len = 0usize;
    let mut max_helix_len = 0usize;
    let mut max_strand_len = 0usize;

    let mut i = 0usize;
    while i < n {
        if mask[i] != 0 {
            i += 1;
            continue;
        }
        let chain_id = protein.chain_id[i];
        let label = labels[i];
        if label == 0 {
            let mut len = 1usize;
            i += 1;
            while i < n && mask[i] == 0 && labels[i] == 0 && protein.chain_id[i] == chain_id {
                len += 1;
                i += 1;
            }
            loop_segments += 1;
            if len > max_loop_len {
                max_loop_len = len;
            }
            if len >= long_loop_min_len {
                long_loop_residues += len;
                loop_residues += len;
            } else {
                short_loop_residues += len;
            }
            continue;
        }
        let mut len = 1usize;
        i += 1;
        while i < n && mask[i] == 0 && labels[i] == label && protein.chain_id[i] == chain_id {
            len += 1;
            i += 1;
        }
        if label == 1 {
            if len >= min_helix_len {
                helix_segments += 1;
                helix_residues += len;
                if len > max_helix_len {
                    max_helix_len = len;
                }
            } else {
                short_loop_residues += len;
            }
        } else if label == 2 {
            if len >= min_strand_len {
                strand_segments += 1;
                strand_residues += len;
                if len > max_strand_len {
                    max_strand_len = len;
                }
            } else {
                short_loop_residues += len;
            }
        }
    }

    let valid_residues = helix_residues + strand_residues + loop_residues + short_loop_residues;
    let loop_fraction = if valid_residues > 0 {
        loop_residues as f32 / valid_residues as f32
    } else {
        0.0
    };

    let helix_loop_helix =
        count_helix_loop_helix(labels.as_slice(), mask, protein.chain_id.as_slice());

    let stats = Stage2SecondaryStats {
        helix_residues,
        strand_residues,
        loop_residues,
        short_loop_residues,
        long_loop_residues,
        loop_segments,
        max_loop_len,
        helix_segments,
        strand_segments,
        max_helix_len,
        max_strand_len,
        helix_loop_helix,
        loop_fraction,
    };

    let mut reject_reason = None;
    if loop_fraction > max_loop_fraction {
        reject_reason = Some("loop_fraction_high".to_string());
    } else if helix_segments == 0 && strand_segments == 0 {
        reject_reason = Some("no_secondary_structure".to_string());
    } else if helix_loop_helix < min_hlh {
        reject_reason = Some("no_helix_loop_helix".to_string());
    }

    Ok((stats, reject_reason, labels))
}

pub(crate) fn compute_secondary_labels(protein: &crate::core::Protein, mask: &[u8]) -> Vec<u8> {
    let n = protein.n_res;
    let mut labels = vec![0u8; n];
    if n < 4 || mask.len() != n {
        return labels;
    }
    for i in 1..(n - 2) {
        let chain_id = protein.chain_id[i];
        if protein.chain_id[i - 1] != chain_id
            || protein.chain_id[i + 1] != chain_id
            || protein.chain_id[i + 2] != chain_id
        {
            continue;
        }
        if mask[i - 1] != 0 || mask[i] != 0 || mask[i + 1] != 0 || mask[i + 2] != 0 {
            continue;
        }
        let angle = ca_angle(
            protein.ca_x[i - 1],
            protein.ca_y[i - 1],
            protein.ca_z[i - 1],
            protein.ca_x[i],
            protein.ca_y[i],
            protein.ca_z[i],
            protein.ca_x[i + 1],
            protein.ca_y[i + 1],
            protein.ca_z[i + 1],
        );
        let d_i_i3 = ca_distance(
            protein.ca_x[i - 1],
            protein.ca_y[i - 1],
            protein.ca_z[i - 1],
            protein.ca_x[i + 2],
            protein.ca_y[i + 2],
            protein.ca_z[i + 2],
        );
        if angle >= 85.0 && angle <= 105.0 && d_i_i3 >= 5.0 && d_i_i3 <= 6.0 {
            labels[i] = 1;
        } else if angle >= 120.0 && angle <= 150.0 && d_i_i3 >= 9.5 && d_i_i3 <= 11.5 {
            labels[i] = 2;
        }
    }
    labels
}

pub(crate) fn collect_loop_segments(
    protein: &crate::core::Protein,
    mask: &[u8],
    labels: &[u8],
) -> Vec<LoopSegment> {
    let n = protein.n_res;
    let mut out = Vec::new();
    if n == 0 || mask.len() != n || labels.len() != n {
        return out;
    }
    let mut i = 0usize;
    while i < n {
        if mask[i] != 0 {
            i += 1;
            continue;
        }
        let chain_id = protein.chain_id[i];
        if labels[i] != 0 {
            i += 1;
            continue;
        }
        let start = i;
        let mut len = 1usize;
        i += 1;
        while i < n && mask[i] == 0 && labels[i] == 0 && protein.chain_id[i] == chain_id {
            len += 1;
            i += 1;
        }
        let end = start + len - 1;
        let left_structured = start > 0
            && protein.chain_id[start - 1] == chain_id
            && mask[start - 1] == 0
            && labels[start - 1] != 0;
        let right_structured = end + 1 < n
            && protein.chain_id[end + 1] == chain_id
            && mask[end + 1] == 0
            && labels[end + 1] != 0;
        out.push(LoopSegment {
            chain_id,
            start_res: start,
            end_res: end,
            length: len,
            connects_structured: left_structured && right_structured,
        });
    }
    out
}

pub(crate) fn collect_loop_segments_with_thresholds(
    protein: &crate::core::Protein,
    mask: &[u8],
    labels: &[u8],
    min_helix_len: usize,
    min_strand_len: usize,
) -> Vec<LoopSegment> {
    let effective =
        apply_secondary_thresholds(protein, mask, labels, min_helix_len, min_strand_len);
    collect_loop_segments(protein, mask, &effective)
}

pub(crate) fn apply_secondary_thresholds(
    protein: &crate::core::Protein,
    mask: &[u8],
    labels: &[u8],
    min_helix_len: usize,
    min_strand_len: usize,
) -> Vec<u8> {
    let n = protein.n_res;
    let mut effective = labels.to_vec();
    let mut i = 0usize;
    while i < n {
        if mask[i] != 0 {
            i += 1;
            continue;
        }
        let chain_id = protein.chain_id[i];
        let label = effective[i];
        if label == 0 {
            i += 1;
            continue;
        }
        let mut len = 1usize;
        i += 1;
        while i < n && mask[i] == 0 && effective[i] == label && protein.chain_id[i] == chain_id {
            len += 1;
            i += 1;
        }
        let min_len = if label == 1 {
            min_helix_len
        } else {
            min_strand_len
        };
        if len < min_len {
            let start = i - len;
            for idx in start..(start + len) {
                effective[idx] = 0;
            }
        }
    }
    effective
}

fn ca_angle(
    ax: f32,
    ay: f32,
    az: f32,
    bx: f32,
    by: f32,
    bz: f32,
    cx: f32,
    cy: f32,
    cz: f32,
) -> f32 {
    let v1x = ax - bx;
    let v1y = ay - by;
    let v1z = az - bz;
    let v2x = cx - bx;
    let v2y = cy - by;
    let v2z = cz - bz;
    let dot = v1x * v2x + v1y * v2y + v1z * v2z;
    let n1 = (v1x * v1x + v1y * v1y + v1z * v1z).sqrt();
    let n2 = (v2x * v2x + v2y * v2y + v2z * v2z).sqrt();
    if n1 == 0.0 || n2 == 0.0 {
        return 180.0;
    }
    let cos = (dot / (n1 * n2)).clamp(-1.0, 1.0);
    cos.acos().to_degrees()
}

fn ca_distance(ax: f32, ay: f32, az: f32, bx: f32, by: f32, bz: f32) -> f32 {
    let dx = ax - bx;
    let dy = ay - by;
    let dz = az - bz;
    (dx * dx + dy * dy + dz * dz).sqrt()
}

fn count_helix_loop_helix(labels: &[u8], mask: &[u8], chains: &[u8]) -> usize {
    let n = labels.len();
    let mut count = 0usize;
    let mut i = 0usize;
    while i < n {
        if mask[i] != 0 || labels[i] != 1 {
            i += 1;
            continue;
        }
        let chain_id = chains[i];
        let mut h1_end = i;
        while h1_end < n && mask[h1_end] == 0 && labels[h1_end] == 1 && chains[h1_end] == chain_id {
            h1_end += 1;
        }
        let mut loop_end = h1_end;
        let mut loop_len = 0usize;
        while loop_end < n
            && mask[loop_end] == 0
            && labels[loop_end] == 0
            && chains[loop_end] == chain_id
            && loop_len <= 3
        {
            loop_len += 1;
            loop_end += 1;
        }
        if loop_len == 0 || loop_len > 3 {
            i = h1_end;
            continue;
        }
        let mut h2_end = loop_end;
        while h2_end < n && mask[h2_end] == 0 && labels[h2_end] == 1 && chains[h2_end] == chain_id {
            h2_end += 1;
        }
        if h2_end > loop_end {
            count += 1;
            i = h2_end;
        } else {
            i = h1_end;
        }
    }
    count
}
