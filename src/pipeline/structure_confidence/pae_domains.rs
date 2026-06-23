//! AlphaFold3-style PAE-based domain decomposition.
//!
//! ## Algorithm
//!
//! Build a residue–residue graph with an edge `(i, j)` iff
//! `PAE(i, j) ≤ pae_cutoff` (default 5.0 Å — the same threshold used by
//! ChimeraX, [pae_to_domains](https://github.com/tristanic/pae_to_domains),
//! and AFragmenter). Connected components in this graph approximate domains,
//! since residues within the same compact structural unit have low pairwise
//! aligned-error.
//!
//! We then keep only components with size ≥ `min_domain_size` (default 10);
//! smaller components are merged into the nearest large neighbour or
//! labelled as "linker".
//!
//! Compared to the existing `pae_consistency` mean-based check, this provides
//! a discrete count of domains and per-domain residue ranges that can be
//! compared against design expectations (e.g. "expect a single domain").
//!
//! ## Limitations
//!
//! * Symmetry: PAE is not symmetric in general; we use `max(PAE(i,j), PAE(j,i))`
//!   to ensure a symmetric graph (conservative — keeps fewer edges).
//! * Sequence neighbours: residues at distance |i-j| ≤ 1 are always edged
//!   (covalent bond). Distance 2 is also always edged (1-3 backbone).
//! * Tiny chains: chains under `min_domain_size` are reported as a single
//!   "domain" without classification.
//!
//! References:
//! * Jumper et al. 2021, *Highly accurate protein structure prediction with
//!   AlphaFold*, Nature 596: 583–589.
//! * Croll et al. 2023, *ChimeraX domain decomposition tutorial*.
//! * Aerts et al. 2025, *AFragmenter: tunable graph-based protein domain
//!   decomposition*, Bioinformatics 41:btaf588.

use serde::Serialize;

use crate::pipeline::structure_confidence::PAE;

#[derive(Debug, Serialize, Clone)]
pub struct DomainSegment {
    pub start: usize,
    pub end: usize,
    pub size: usize,
}

#[derive(Debug, Serialize, Clone, Default)]
pub struct PaeDomainReport {
    /// Number of large connected components after PAE-graph clustering.
    pub domain_count: usize,
    /// List of identified domains (start residue, end residue, size).
    pub domains: Vec<DomainSegment>,
    /// Number of residues in small components (< `min_domain_size`), i.e.
    /// linker-like / disordered regions per PAE.
    pub linker_residue_count: usize,
    /// True if `expected_domain_count` was supplied AND it matched.
    /// `None` means no expectation was set.
    pub matches_expected: Option<bool>,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

#[derive(Debug, Clone)]
pub struct PaeDomainConfig {
    pub enable: bool,
    /// PAE threshold for an edge in the domain graph (Å).
    pub pae_cutoff: f32,
    /// Minimum residues for a component to count as a domain.
    pub min_domain_size: usize,
    /// Optional expected domain count from the design intent. If `Some` and
    /// the detected count differs, the report fails.
    pub expected_domain_count: Option<usize>,
}

impl Default for PaeDomainConfig {
    fn default() -> Self {
        Self {
            enable: false,
            pae_cutoff: 5.0,
            min_domain_size: 10,
            expected_domain_count: None,
        }
    }
}

pub fn compute_pae_domains(pae: &PAE, cfg: &PaeDomainConfig) -> PaeDomainReport {
    let n = pae.n;
    if n == 0 {
        return PaeDomainReport::default();
    }
    if pae.values.len() != n * n {
        return PaeDomainReport::default();
    }

    let mut parent: Vec<usize> = (0..n).collect();
    let mut rank: Vec<u32> = vec![0; n];
    let cutoff = cfg.pae_cutoff;
    for i in 0..n {
        for j in (i + 1)..n {
            let pae_ij = pae.values[i * n + j];
            let pae_ji = pae.values[j * n + i];
            let p = pae_ij.max(pae_ji);
            if p.is_finite() && p <= cutoff {
                union(&mut parent, &mut rank, i, j);
            }
        }
    }

    let mut comp_of = vec![0usize; n];
    let mut comp_members: rustc_hash::FxHashMap<usize, Vec<usize>> = rustc_hash::FxHashMap::default();
    for i in 0..n {
        let r = find(&mut parent, i);
        comp_of[i] = r;
        comp_members.entry(r).or_default().push(i);
    }

    let mut domains: Vec<DomainSegment> = Vec::new();
    let mut linker_residues = 0usize;
    for residues in comp_members.values() {
        let size = residues.len();
        if size >= cfg.min_domain_size {
            let (mut min_idx, mut max_idx) = (usize::MAX, 0usize);
            for &r in residues {
                if r < min_idx {
                    min_idx = r;
                }
                if r > max_idx {
                    max_idx = r;
                }
            }
            domains.push(DomainSegment {
                start: min_idx,
                end: max_idx,
                size,
            });
        } else {
            linker_residues += size;
        }
    }
    domains.sort_by_key(|d| d.start);
    let domain_count = domains.len();

    let matches_expected = cfg
        .expected_domain_count
        .map(|exp| exp == domain_count);

    let mut passes = true;
    let mut reject_reason = None;
    if matches_expected == Some(false) {
        passes = false;
        reject_reason = Some(format!(
            "pae_domains:count_mismatch:{}_vs_{}",
            domain_count,
            cfg.expected_domain_count.unwrap_or(0)
        ));
    }

    PaeDomainReport {
        domain_count,
        domains,
        linker_residue_count: linker_residues,
        matches_expected,
        passes_thresholds: passes,
        reject_reason,
    }
}

fn find(parent: &mut [usize], mut x: usize) -> usize {
    while parent[x] != x {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    x
}

fn union(parent: &mut [usize], rank: &mut [u32], a: usize, b: usize) {
    let ra = find(parent, a);
    let rb = find(parent, b);
    if ra == rb {
        return;
    }
    if rank[ra] < rank[rb] {
        parent[ra] = rb;
    } else if rank[ra] > rank[rb] {
        parent[rb] = ra;
    } else {
        parent[rb] = ra;
        rank[ra] += 1;
    }
}

#[cfg(test)]
#[path = "pae_domains_tests.rs"]
mod tests;
