use anyhow::{Result, anyhow};
use serde::Serialize;
use std::path::PathBuf;

use crate::core::{Batch, RunReport, Stage};

const CONTACT_CUTOFF: f32 = 8.0;
const MIN_LARGEST_FRAGMENT_FRACTION: f32 = 0.6;
/// Chains shorter than this do not take part in the Rg gate.
const RG_MIN_CHAIN_RESIDUES: usize = 30;
const MAX_VOLUME_PER_RESIDUE: f32 = 2000.0;

#[derive(Debug, Serialize, Clone)]
pub struct Stage2Stats {
    pub radius_of_gyration: f32,
    pub contacts_per_residue: f32,
    /// Total number of contiguous unmasked runs across every chain. A clean
    /// n-chain assembly has exactly n of them, so this number is not
    /// comparable between a monomer and a trimer — it is reported, not gated.
    pub fragment_count: usize,
    /// Largest run as a fraction of all unmasked residues. Bounded above by
    /// `1 / n_chains`, so likewise reported rather than gated.
    pub largest_fragment_fraction: f32,
    /// Number of chains with at least one unmasked residue.
    pub chain_count: usize,
    /// Worst chain's run count: 1 means every chain is in one piece. This is
    /// what the fragment gate uses, so that a well-formed assembly is not
    /// rejected for having more chains than a monomer.
    pub max_fragments_per_chain: usize,
    /// Worst chain's largest run as a fraction of that chain's own residues.
    /// 1.0 means no chain is broken; this is what the "fragment too small"
    /// gate uses.
    pub min_chain_intact_fraction: f32,
}

pub struct Stage2Topology {
    rg_min_mult: f32,
    rg_max_mult: f32,
    min_contacts: f32,
    max_fragments: usize,
    hard_reject: bool,
}

impl Stage2Topology {
    pub fn new(
        rg_min_mult: f32,
        rg_max_mult: f32,
        min_contacts: f32,
        max_fragments: usize,
        hard_reject: bool,
    ) -> Self {
        Self {
            rg_min_mult,
            rg_max_mult,
            min_contacts,
            max_fragments,
            hard_reject,
        }
    }
}

impl Stage for Stage2Topology {
    fn name(&self) -> &'static str {
        "stage2_topology"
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

        if batch.contact_graph_chain.len() != batch.proteins.len() {
            batch.contact_graph_chain = vec![None; batch.proteins.len()];
        }
        for idx in 0..batch.proteins.len() {
            let protein = &batch.proteins[idx];
            let mask = &batch.bad_masks[idx];
            // Build the cached graph first and count contacts from it. The
            // stats used to be computed with an O(N²) pairwise sweep and the
            // very same graph was then built right afterwards for later
            // stages.
            if batch.contact_graph_chain[idx].is_none() {
                batch.contact_graph_chain[idx] = Some(
                    crate::core::contact_graph::build_contact_graph(protein, mask, CONTACT_CUTOFF),
                );
            }
            let graph = batch.contact_graph_chain[idx].as_ref();
            let (stats, reject_reason) = compute_topology_stats(
                protein,
                mask,
                self.rg_min_mult,
                self.rg_max_mult,
                self.min_contacts,
                self.max_fragments,
                graph,
            )?;
            let entry = &mut report.entries[idx];
            entry.stage2 = Some(stats);
            if let Some(reason) = reject_reason {
                entry.reject = true;
                if entry.reject_reason.is_none() {
                    entry.reject_reason = Some(reason);
                }
                if self.hard_reject {
                }
            }
        }

        Ok(())
    }
}

pub(crate) fn compute_topology_stats(
    protein: &crate::core::Protein,
    mask: &[u8],
    rg_min_mult: f32,
    rg_max_mult: f32,
    min_contacts: f32,
    max_fragments: usize,
    contact_graph: Option<&crate::core::contact_graph::ContactGraph>,
) -> Result<(Stage2Stats, Option<String>)> {
    let n_res = protein.n_res;
    if n_res == 0 {
        let stats = Stage2Stats {
            radius_of_gyration: 0.0,
            contacts_per_residue: 0.0,
            fragment_count: 0,
            largest_fragment_fraction: 0.0,
            chain_count: 0,
            max_fragments_per_chain: 0,
            min_chain_intact_fraction: 0.0,
        };
        return Ok((stats, Some("no_residues".to_string())));
    }
    if mask.len() != n_res {
        return Err(anyhow!("bad mask length mismatch"));
    }

    let mut valid_indices = Vec::with_capacity(n_res);
    for i in 0..n_res {
        if mask[i] == 0 {
            valid_indices.push(i);
        }
    }
    let n_valid = valid_indices.len();
    if n_valid == 0 {
        let stats = Stage2Stats {
            radius_of_gyration: 0.0,
            contacts_per_residue: 0.0,
            fragment_count: 0,
            largest_fragment_fraction: 0.0,
            chain_count: 0,
            max_fragments_per_chain: 0,
            min_chain_intact_fraction: 0.0,
        };
        return Ok((stats, Some("no_valid_residues".to_string())));
    }

    let mut mean_x = 0.0f32;
    let mut mean_y = 0.0f32;
    let mut mean_z = 0.0f32;
    for &i in &valid_indices {
        mean_x += protein.ca_x[i];
        mean_y += protein.ca_y[i];
        mean_z += protein.ca_z[i];
    }
    let inv = 1.0f32 / n_valid as f32;
    mean_x *= inv;
    mean_y *= inv;
    mean_z *= inv;

    let mut rg_sum = 0.0f32;
    let mut min_x = f32::INFINITY;
    let mut min_y = f32::INFINITY;
    let mut min_z = f32::INFINITY;
    let mut max_x = f32::NEG_INFINITY;
    let mut max_y = f32::NEG_INFINITY;
    let mut max_z = f32::NEG_INFINITY;

    for &i in &valid_indices {
        let x = protein.ca_x[i];
        let y = protein.ca_y[i];
        let z = protein.ca_z[i];
        let dx = x - mean_x;
        let dy = y - mean_y;
        let dz = z - mean_z;
        rg_sum += dx * dx + dy * dy + dz * dz;

        if x < min_x {
            min_x = x;
        }
        if y < min_y {
            min_y = y;
        }
        if z < min_z {
            min_z = z;
        }
        if x > max_x {
            max_x = x;
        }
        if y > max_y {
            max_y = y;
        }
        if z > max_z {
            max_z = z;
        }
    }
    let radius_of_gyration = (rg_sum / n_valid as f32).sqrt();

    let dx = (max_x - min_x).max(0.0);
    let dy = (max_y - min_y).max(0.0);
    let dz = (max_z - min_z).max(0.0);
    let volume = dx * dy * dz;
    let volume_per_residue = volume / n_valid as f32;

    // Contacts are intra-chain CA pairs within CONTACT_CUTOFF, read off the
    // batch's cached graph when the stage supplies it and built the same way
    // otherwise, so both paths count the same thing.
    let built;
    let graph: &crate::core::contact_graph::ContactGraph = match contact_graph {
        Some(g) => g,
        None => {
            built = crate::core::contact_graph::build_contact_graph(protein, mask, CONTACT_CUTOFF);
            &built
        }
    };
    let mut contacts = 0usize;
    for &ia in &valid_indices {
        for ib in graph.neighbors(ia) {
            if ib > ia && mask[ib] == 0 {
                contacts += 1;
            }
        }
    }
    let contacts_per_residue = contacts as f32 / n_valid as f32;

    let mut fragment_count = 0usize;
    let mut largest_fragment = 0usize;
    let mut chain_count = 0usize;
    let mut max_fragments_per_chain = 0usize;
    let mut min_chain_intact_fraction = 1.0f32;
    let mut start = 0usize;
    while start < n_res {
        let chain_id = protein.chain_id[start];
        let mut end = start + 1;
        while end < n_res && protein.chain_id[end] == chain_id {
            end += 1;
        }
        let mut chain_fragments = 0usize;
        let mut chain_largest = 0usize;
        let mut chain_valid = 0usize;
        let mut i = start;
        while i < end {
            if mask[i] != 0 {
                i += 1;
                continue;
            }
            chain_fragments += 1;
            let mut len = 1usize;
            i += 1;
            while i < end && mask[i] == 0 {
                len += 1;
                i += 1;
            }
            chain_valid += len;
            if len > chain_largest {
                chain_largest = len;
            }
        }
        if chain_valid > 0 {
            chain_count += 1;
            fragment_count += chain_fragments;
            if chain_largest > largest_fragment {
                largest_fragment = chain_largest;
            }
            if chain_fragments > max_fragments_per_chain {
                max_fragments_per_chain = chain_fragments;
            }
            let intact = chain_largest as f32 / chain_valid as f32;
            if intact < min_chain_intact_fraction {
                min_chain_intact_fraction = intact;
            }
        }
        start = end;
    }
    let largest_fragment_fraction = largest_fragment as f32 / n_valid as f32;

    let stats = Stage2Stats {
        radius_of_gyration,
        contacts_per_residue,
        fragment_count,
        largest_fragment_fraction,
        chain_count,
        max_fragments_per_chain,
        min_chain_intact_fraction,
    };

    let mut reject_reason = None;
    // The Rg window is evaluated per chain against the shared scaling law
    // (see `core::gyration`): the multipliers are ratio bounds, not absolute
    // ones, and an assembly is judged by its least compact chain rather than
    // by its overall size.
    let gyration = crate::core::compute_gyration(
        protein,
        mask,
        crate::core::gyration::RG_PREFACTOR,
        crate::core::gyration::RG_EXPONENT,
        RG_MIN_CHAIN_RESIDUES,
    );
    let rg_ratio = if gyration.max_chain_ratio.is_finite() {
        gyration.max_chain_ratio
    } else {
        let expected = crate::core::gyration::expected_rg(n_valid);
        if expected > 0.0 {
            radius_of_gyration / expected
        } else {
            1.0
        }
    };

    if rg_ratio < rg_min_mult || rg_ratio > rg_max_mult {
        reject_reason = Some("rg_out_of_range".to_string());
    } else if contacts_per_residue < min_contacts {
        reject_reason = Some("low_contact_density".to_string());
    } else if volume_per_residue > MAX_VOLUME_PER_RESIDUE {
        reject_reason = Some("volume_too_large".to_string());
    } else if max_fragments_per_chain > max_fragments {
        // Judged per chain: an n-chain assembly has n runs by construction,
        // and that is not fragmentation.
        reject_reason = Some("too_many_fragments".to_string());
    } else if min_chain_intact_fraction < MIN_LARGEST_FRAGMENT_FRACTION {
        reject_reason = Some("fragment_too_small".to_string());
    }

    Ok((stats, reject_reason))
}
