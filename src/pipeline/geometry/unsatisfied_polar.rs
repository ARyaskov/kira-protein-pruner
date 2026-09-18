//! Buried backbone polar atoms without a hydrogen bond.
//!
//! A backbone N–H or C=O buried in the core and left without a partner costs
//! roughly the desolvation penalty of a polar group, on the order of one to
//! two kcal/mol each, and is one of the more reliable signatures of a
//! mis-folded or over-compacted model. Native proteins satisfy almost all of
//! theirs through secondary structure.
//!
//! ## What is counted
//!
//! The unit is the **atom**, not the residue:
//!
//!   * an N–H is unsatisfied when the residue is buried, has an amide
//!     hydrogen (not proline, not the first residue of its chain) and donates
//!     no backbone H-bond;
//!   * a C=O is unsatisfied when the residue is buried, is not the last of
//!     its chain (the C-terminal carboxylate is charged and solvated) and
//!     accepts no backbone H-bond.
//!
//! The bond network is the Kabsch–Sander one from the DSSP module, so this
//! filter and the secondary-structure assignment agree by construction on
//! what a hydrogen bond is. The previous version treated a residue as
//! satisfied if *either* of its atoms appeared anywhere in a loose
//! distance-and-angle bond list, counted every buried residue with a
//! backbone as "polar", and reported 45 unsatisfied atoms on lysozyme.
//!
//! ## What it cannot see
//!
//! Side chains and water are not parsed. A buried backbone C=O capped by a
//! Ser/Thr/Asn side chain, or an N–H donating to a buried water, looks
//! unsatisfied here. Native structures therefore never score zero; the
//! threshold is calibrated on them (see `unsatisfied_polar_max`) rather than
//! set to a physical ideal.
//!
//! Burial is a CA-neighbour count within 8 Å, computed on a grid.

use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::geometry::GeometryConfig;
use crate::pipeline::secondary::dssp::HBondSet;

/// Residues with at least this many CA neighbours within `BURIAL_RADIUS`
/// count as buried.
const BURIAL_NEIGHBORS: u32 = 10;
const BURIAL_RADIUS: f32 = 8.0;

#[derive(Debug, Serialize, Clone)]
pub struct UnsatisfiedPolarReport {
    /// Unsatisfied buried N–H plus unsatisfied buried C=O.
    pub unsatisfied_buried_polar_count: usize,
    /// Buried N–H groups without a backbone acceptor.
    pub unsatisfied_nh: usize,
    /// Buried C=O groups without a backbone donor.
    pub unsatisfied_co: usize,
    /// Buried backbone polar atoms examined (N–H that can donate plus C=O).
    pub buried_polar_atoms: usize,
    /// `unsatisfied_buried_polar_count / buried_polar_atoms`; the
    /// length-independent form of the count.
    pub unsatisfied_fraction: f32,
    /// `unsatisfied_buried_polar_count / unmasked residues`.
    pub rate_per_residue: f32,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
    /// Up to five residues carrying unsatisfied atoms, internal indices.
    pub worst_residues: Vec<usize>,
}

pub fn compute_unsatisfied_polar(
    protein: &Protein,
    mask: &[u8],
    cfg: &GeometryConfig,
    bonds: Option<&HBondSet>,
) -> UnsatisfiedPolarReport {
    let n = protein.n_res;
    let owned;
    let bonds = match bonds {
        Some(b) => b,
        None => {
            owned = crate::pipeline::secondary::dssp::compute_hbonds(protein, mask);
            &owned
        }
    };
    let neighbors = crate::core::neighbors::ca_neighbor_counts(protein, mask, BURIAL_RADIUS, true);

    let mut unsat_nh = 0usize;
    let mut unsat_co = 0usize;
    let mut buried_polar_atoms = 0usize;
    let mut total = 0usize;
    let mut worst_residues = Vec::new();

    for i in 0..n {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        total += 1;
        if neighbors[i] < BURIAL_NEIGHBORS {
            continue;
        }
        let mut residue_unsat = false;

        if bonds.can_donate(i) {
            buried_polar_atoms += 1;
            if !bonds.donates(i) {
                unsat_nh += 1;
                residue_unsat = true;
            }
        }

        let last_of_chain = i + 1 >= n || protein.chain_id[i + 1] != protein.chain_id[i];
        if !protein.o_x[i].is_nan() && !last_of_chain {
            buried_polar_atoms += 1;
            if !bonds.accepts(i) {
                unsat_co += 1;
                residue_unsat = true;
            }
        }

        if residue_unsat && worst_residues.len() < 5 {
            worst_residues.push(i);
        }
    }

    let unsat = unsat_nh + unsat_co;
    let rate = unsat as f32 / total.max(1) as f32;
    let unsatisfied_fraction = unsat as f32 / buried_polar_atoms.max(1) as f32;

    let mut passes = true;
    let mut reject_reason = None;
    let over_absolute = cfg
        .unsatisfied_polar_max
        .map(|cap| unsat > cap)
        .unwrap_or(false);
    if unsatisfied_fraction > cfg.unsatisfied_polar_fraction_max || over_absolute {
        passes = false;
        reject_reason = Some("unsatisfied_polar:too_many".to_string());
    }

    UnsatisfiedPolarReport {
        unsatisfied_buried_polar_count: unsat,
        unsatisfied_nh: unsat_nh,
        unsatisfied_co: unsat_co,
        buried_polar_atoms,
        unsatisfied_fraction,
        rate_per_residue: rate,
        passes_thresholds: passes,
        reject_reason,
        worst_residues,
    }
}
