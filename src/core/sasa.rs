//! Solvent-accessible surface area by the Shrake–Rupley algorithm.
//!
//! Every exposure measure in the pipeline used to be a neighbour count with a
//! threshold: `n10 >= 18` meant core, `1 - n/16` stood in for accessible
//! area. Those numbers depend on local packing density and are not comparable
//! with anything published. This module computes the real thing for the atoms
//! the parser keeps.
//!
//! ## Method
//!
//! Shrake & Rupley 1973: roll a probe of radius `PROBE_RADIUS` over the
//! van der Waals surface. Each atom gets a sphere of radius `r + probe`
//! sampled at `POINTS` directions; a direction counts as accessible when it
//! falls outside every neighbouring atom's expanded sphere. The atom's area
//! is then `4π(r + probe)² × accessible_fraction`.
//!
//! ## Scope
//!
//! Only N, CA, C, O and the virtual CB exist in this model, so a side chain
//! never shields its own backbone and buried polar side-chain atoms are
//! invisible. The absolute areas are therefore not comparable with an
//! all-atom calculation. What *is* comparable across residues and across
//! structures is the relative exposure
//!
//! ```text
//! rsa_i = sasa_i(in the structure) / sasa_i(the same atoms, isolated)
//! ```
//!
//! which is 1.0 for a residue with nothing near it and 0.0 for one fully
//! enclosed. The reference denominator is computed with the same code on the
//! residue alone, so no external table of maximum areas is needed and there
//! is no fitted constant anywhere in the chain.

use crate::core::Protein;
use crate::core::cell_list::CellList;

/// Water probe radius, Å.
pub const PROBE_RADIUS: f32 = 1.4;
/// Sphere sample count. 92 is the classic Shrake–Rupley value; the error on
/// a per-residue area is a fraction of a square ångström.
pub const POINTS: usize = 92;

/// Van der Waals radii, Å (Bondi). Index matches [`AtomKind`].
const RADII: [f32; 5] = [1.55, 1.70, 1.70, 1.52, 1.70];

/// The five atoms this model carries.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(usize)]
pub enum AtomKind {
    N = 0,
    CA = 1,
    C = 2,
    O = 3,
    CB = 4,
}

impl AtomKind {
    #[inline]
    pub fn radius(self) -> f32 {
        RADII[self as usize]
    }

    pub const ALL: [AtomKind; 5] = [
        AtomKind::N,
        AtomKind::CA,
        AtomKind::C,
        AtomKind::O,
        AtomKind::CB,
    ];
}

/// Per-residue solvent accessibility.
#[derive(Debug, Clone, Default)]
pub struct SasaResult {
    /// Absolute area of each residue's present atoms, Å².
    pub residue_sasa: Vec<f32>,
    /// `residue_sasa` divided by the same residue's area in isolation, in
    /// [0, 1]. NaN when the residue has no atoms.
    pub relative_sasa: Vec<f32>,
    /// Total area of the structure, Å².
    pub total: f32,
}

/// Unit vectors spread over the sphere by the golden-angle spiral, which
/// gives a near-uniform covering for any point count without a table.
fn sphere_points() -> [[f32; 3]; POINTS] {
    let mut pts = [[0.0f32; 3]; POINTS];
    let golden = std::f64::consts::PI * (3.0 - 5.0f64.sqrt());
    for (i, p) in pts.iter_mut().enumerate() {
        // z from 1 to -1, avoiding the poles landing on a single sample.
        let z = 1.0 - 2.0 * (i as f64 + 0.5) / POINTS as f64;
        let r = (1.0 - z * z).max(0.0).sqrt();
        let theta = golden * i as f64;
        *p = [
            (r * theta.cos()) as f32,
            (r * theta.sin()) as f32,
            z as f32,
        ];
    }
    pts
}

/// One atom in the calculation.
#[derive(Debug, Clone, Copy)]
struct Atom {
    res: u32,
    x: f32,
    y: f32,
    z: f32,
    /// Radius already expanded by the probe.
    r: f32,
}

/// Computes per-residue SASA for the unmasked residues.
pub fn compute(protein: &Protein, mask: &[u8]) -> SasaResult {
    let n = protein.n_res;
    let mut out = SasaResult {
        residue_sasa: vec![0.0; n],
        relative_sasa: vec![f32::NAN; n],
        total: 0.0,
    };
    if n == 0 || mask.len() != n {
        return out;
    }

    let atoms = collect_atoms(protein, mask);
    if atoms.is_empty() {
        return out;
    }

    let points = sphere_points();
    let max_r = atoms.iter().fold(0.0f32, |m, a| m.max(a.r));
    let cell = 2.0 * max_r;
    let xs: Vec<f32> = atoms.iter().map(|a| a.x).collect();
    let ys: Vec<f32> = atoms.iter().map(|a| a.y).collect();
    let zs: Vec<f32> = atoms.iter().map(|a| a.z).collect();
    let cells = CellList::build(&xs, &ys, &zs, |_| true, cell);
    let radii: Vec<f32> = cells.idx.iter().map(|&k| atoms[k as usize].r).collect();

    // Isolated-atom reference areas per residue, for the relative measure.
    let mut isolated = vec![0.0f32; n];

    let mut neighbours: Vec<u32> = Vec::with_capacity(64);
    for (idx, a) in atoms.iter().enumerate() {
        let full = 4.0 * std::f32::consts::PI * a.r * a.r;
        isolated[a.res as usize] += full;

        neighbours.clear();
        cells.for_each_candidate(a.x, a.y, a.z, |p, d2| {
            let reach = a.r + radii[p];
            if cells.idx[p] as usize != idx && d2 < reach * reach {
                neighbours.push(cells.idx[p]);
            }
        });

        let mut accessible = 0usize;
        for p in &points {
            let px = a.x + a.r * p[0];
            let py = a.y + a.r * p[1];
            let pz = a.z + a.r * p[2];
            let mut buried = false;
            for &j in &neighbours {
                let b = &atoms[j as usize];
                let ddx = px - b.x;
                let ddy = py - b.y;
                let ddz = pz - b.z;
                if ddx * ddx + ddy * ddy + ddz * ddz < b.r * b.r {
                    buried = true;
                    break;
                }
            }
            if !buried {
                accessible += 1;
            }
        }
        let area = full * accessible as f32 / POINTS as f32;
        out.residue_sasa[a.res as usize] += area;
        out.total += area;
    }

    for (i, &iso) in isolated.iter().enumerate() {
        if iso > 0.0 {
            out.relative_sasa[i] = (out.residue_sasa[i] / iso).clamp(0.0, 1.0);
        }
    }
    out
}

fn collect_atoms(protein: &Protein, mask: &[u8]) -> Vec<Atom> {
    let n = protein.n_res;
    let mut atoms = Vec::with_capacity(n * 5);
    for i in 0..n {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        for kind in AtomKind::ALL {
            let (xs, ys, zs) = match kind {
                AtomKind::N => (&protein.n_x, &protein.n_y, &protein.n_z),
                AtomKind::CA => (&protein.ca_x, &protein.ca_y, &protein.ca_z),
                AtomKind::C => (&protein.c_x, &protein.c_y, &protein.c_z),
                AtomKind::O => (&protein.o_x, &protein.o_y, &protein.o_z),
                AtomKind::CB => (&protein.cb_x, &protein.cb_y, &protein.cb_z),
            };
            if xs.len() != n || xs[i].is_nan() {
                continue;
            }
            atoms.push(Atom {
                res: i as u32,
                x: xs[i],
                y: ys[i],
                z: zs[i],
                r: kind.radius() + PROBE_RADIUS,
            });
        }
    }
    atoms
}

#[cfg(test)]
#[path = "sasa_tests.rs"]
mod tests;
