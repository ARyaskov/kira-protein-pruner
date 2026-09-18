//! Backbone hydrogen bonds.
//!
//! This filter used to carry its own approximation: N as donor with the
//! *same residue's CA* standing in for the hydrogen, a flat 3.5 Å cutoff on
//! N···O, two angles above 120°, no limit on how many acceptors one donor
//! could reach, and an O(N²) sweep with no spatial index. It counted 45
//! buried polar atoms of lysozyme as unsatisfied and rejected a 1.5 Å
//! crystal structure.
//!
//! There is no reason for a second H-bond engine to exist: the DSSP module
//! already computes the Kabsch–Sander electrostatic energy with a properly
//! reconstructed amide hydrogen, keeps the two lowest-energy acceptors per
//! donor, and searches on a grid. This module now reports from that network.
//!
//! Scope, unchanged: backbone only. Side-chain donors and acceptors are not
//! parsed, so a buried Ser OG or His ND1 is invisible here, and so is an
//! ordered water. That limitation is why the unsatisfied-polar count is a
//! screen and not an energy term.

use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::geometry::GeometryConfig;
use crate::pipeline::secondary::dssp::{HBondSet, compute_hbonds};

#[derive(Debug, Serialize, Clone)]
pub struct ApproxHbondReport {
    /// Backbone N–H···O=C bonds with Kabsch–Sander energy below −0.5
    /// kcal/mol. A donor contributes at most two.
    pub total_hbonds: usize,
    pub backbone_backbone: usize,
    pub hbonds_per_residue: f32,
    /// Residues whose N–H donates at least one bond.
    pub donor_residues: usize,
    /// Residues whose C=O accepts at least one bond.
    pub acceptor_residues: usize,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
}

/// Computes the network and the report together, so a caller that needs both
/// does not pay twice.
pub fn compute_hbond_network(
    protein: &Protein,
    mask: &[u8],
    cfg: &GeometryConfig,
) -> (HBondSet, ApproxHbondReport) {
    let bonds = compute_hbonds(protein, mask);
    let total = bonds.total();
    let n = protein.n_res;
    let donor_residues = (0..n).filter(|&i| bonds.donates(i)).count();
    let acceptor_residues = (0..n).filter(|&i| bonds.accepts(i)).count();

    let residues = n.max(1) as f32;
    let mut passes = true;
    let mut reject_reason = None;
    if total < cfg.min_hbonds {
        passes = false;
        reject_reason = Some("approx_hbonds:too_few".to_string());
    }

    let report = ApproxHbondReport {
        total_hbonds: total,
        // Every bond in this network is backbone-to-backbone by
        // construction; the field is kept so the report shape is stable.
        backbone_backbone: total,
        hbonds_per_residue: total as f32 / residues,
        donor_residues,
        acceptor_residues,
        passes_thresholds: passes,
        reject_reason,
    };
    (bonds, report)
}

pub fn compute_approx_hbonds(
    protein: &Protein,
    mask: &[u8],
    cfg: &GeometryConfig,
) -> ApproxHbondReport {
    compute_hbond_network(protein, mask, cfg).1
}
