use anyhow::{Result, anyhow};
use serde::Serialize;
use std::path::PathBuf;

use crate::core::{Batch, RunReport, Stage};

const CONTACT_CUTOFF: f32 = 8.0;

#[derive(Debug, Serialize, Clone, Copy, PartialEq, Eq)]
pub enum FlexibleClass {
    LinkerLike,
    Hinge,
    DisorderedLike,
}

#[derive(Debug, Serialize, Clone)]
pub struct FlexibleRegion {
    /// Internal dense chain index; not part of the report.
    #[serde(skip)]
    pub chain_id: u8,
    /// Author chain label as written in the input (`A`, `H`, `AB` …).
    pub chain: String,
    /// Author residue number of the first residue, insertion code included.
    pub auth_start: String,
    /// Author residue number of the last residue, insertion code included.
    pub auth_end: String,
    pub start_res: usize,
    pub end_res: usize,
    pub class: FlexibleClass,
}

#[derive(Debug, Serialize, Clone)]
pub struct Stage2FlexibleStats {
    pub flexible_regions: Vec<FlexibleRegion>,
    pub linker_like: usize,
    pub hinge: usize,
    pub disordered_like: usize,
}

pub struct Stage2Flexible {
    min_helix_len: usize,
    min_strand_len: usize,
}

impl Stage2Flexible {
    pub fn new(min_helix_len: usize, min_strand_len: usize) -> Self {
        Self {
            min_helix_len,
            min_strand_len,
        }
    }
}

impl Stage for Stage2Flexible {
    fn name(&self) -> &'static str {
        "stage2_2_flexible"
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
            let labels = batch.ensure_secondary(idx).labels.clone();
            let protein = batch.proteins[idx].clone();
            let mask = batch.bad_masks[idx].clone();
            let graph = batch
                .ensure_contact_graph_chain(idx, &protein, &mask, CONTACT_CUTOFF)
                .clone();
            let stats = compute_flexible_stats_with_graph(
                &protein,
                &mask,
                &graph,
                Some(&labels),
                self.min_helix_len,
                self.min_strand_len,
            )?;
            report.entries[idx].stage2_2 = Some(stats);
        }

        Ok(())
    }
}

/// Builds the contact graph itself; the stage passes the batch cache.
#[cfg(test)]
pub(crate) fn compute_flexible_stats(
    protein: &crate::core::Protein,
    mask: &[u8],
    min_helix_len: usize,
    min_strand_len: usize,
) -> Result<Stage2FlexibleStats> {
    if mask.len() != protein.n_res {
        return Err(anyhow!("bad mask length mismatch"));
    }
    let graph = crate::core::contact_graph::build_contact_graph(protein, mask, CONTACT_CUTOFF);
    compute_flexible_stats_with_graph(protein, mask, &graph, None, min_helix_len, min_strand_len)
}

/// Preferred entry point: uses a pre-built CA-CA contact graph from the
/// batch cache, avoiding the previous O(N²) rebuild that ran once per
/// dependent stage.
pub(crate) fn compute_flexible_stats_with_graph(
    protein: &crate::core::Protein,
    mask: &[u8],
    graph: &crate::core::contact_graph::ContactGraph,
    // Precomputed secondary-structure labels for this protein and mask.
    // `None` recomputes them; the stage passes the batch's cached
    // assignment so DSSP runs once per input rather than once per stage.
    labels: Option<&[u8]>,
    min_helix_len: usize,
    min_strand_len: usize,
) -> Result<Stage2FlexibleStats> {
    if mask.len() != protein.n_res {
        return Err(anyhow!("bad mask length mismatch"));
    }
    let owned;
    let labels: &[u8] = match labels {
        Some(l) if l.len() == protein.n_res => l,
        _ => {
            owned = crate::pipeline::secondary::compute_secondary_labels(protein, mask);
            &owned
        }
    };
    let effective_labels = crate::pipeline::secondary::apply_secondary_thresholds(
        protein,
        mask,
        labels,
        min_helix_len,
        min_strand_len,
    );
    let loops = crate::pipeline::secondary::collect_loop_segments_with_thresholds(
        protein,
        mask,
        labels,
        min_helix_len,
        min_strand_len,
    );

    let mut flexible_regions = Vec::new();
    let mut linker_like = 0usize;
    let mut hinge = 0usize;
    let mut disordered_like = 0usize;

    for seg in loops {
        let (contacts_total, contacts_left, contacts_right) =
            loop_contacts(graph, &effective_labels, seg.start_res, seg.end_res);
        let len = seg.length as f32;
        let contact_density = if len > 0.0 {
            contacts_total as f32 / len
        } else {
            0.0
        };
        let left_density = contacts_left as f32 / len.max(1.0);
        let right_density = contacts_right as f32 / len.max(1.0);
        let (min_side, max_side) = if left_density < right_density {
            (left_density, right_density)
        } else {
            (right_density, left_density)
        };
        let asymmetric = max_side >= 0.18 && max_side >= 3.0 * min_side + 0.05;

        let class = if seg.length > 15 && contact_density < 0.08 {
            FlexibleClass::DisorderedLike
        } else if (5..=15).contains(&seg.length) && asymmetric {
            FlexibleClass::Hinge
        } else if (5..=20).contains(&seg.length)
            && seg.connects_structured
            && contact_density >= 0.10
            && contact_density <= 0.60
        {
            FlexibleClass::LinkerLike
        } else if seg.length > 15 {
            FlexibleClass::DisorderedLike
        } else {
            FlexibleClass::LinkerLike
        };

        match class {
            FlexibleClass::LinkerLike => linker_like += 1,
            FlexibleClass::Hinge => hinge += 1,
            FlexibleClass::DisorderedLike => disordered_like += 1,
        }

        flexible_regions.push(FlexibleRegion {
            chain_id: seg.chain_id,
            chain: protein.chain_label_of(seg.chain_id),
            // `seg.start_res` is a global index at this point; salvage may
            // shift the numeric fields later, the author labels stay put.
            auth_start: protein.auth_residue(seg.start_res),
            auth_end: protein.auth_residue(seg.end_res),
            start_res: seg.start_res,
            end_res: seg.end_res,
            class,
        });
    }

    Ok(Stage2FlexibleStats {
        flexible_regions,
        linker_like,
        hinge,
        disordered_like,
    })
}

fn loop_contacts(
    graph: &crate::core::contact_graph::ContactGraph,
    labels: &[u8],
    start: usize,
    end: usize,
) -> (usize, usize, usize) {
    let mut total = 0usize;
    let mut left = 0usize;
    let mut right = 0usize;
    for i in start..=end {
        for j in graph.neighbors(i) {
            if labels[j] == 0 {
                continue;
            }
            total += 1;
            if j < start {
                left += 1;
            } else if j > end {
                right += 1;
            }
        }
    }
    (total, left, right)
}
