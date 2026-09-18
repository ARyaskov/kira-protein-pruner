//! Top8000 Ramachandran contour tables.
//!
//! The six MolProbity percentile grids are packed by `build.rs` into one
//! dense binary blob and embedded here. Each grid is 180 × 180 bins of 2°
//! over φ, ψ ∈ [−180°, 180°), wrapping on both axes, stored row-major with φ
//! as the outer index. A cell holds the contour value in fourth-root space
//! as a `u16`, so decoding is `(q / 65535)^4`.
//!
//! A value is the fraction of the reference set lying in *lower*-density
//! regions, which is why the cutoffs read as percentiles: 0.02 is the 98 %
//! contour (favored), 0.0005 the 99.95 % one (allowed, general case).
//!
//! Data: Richardson Lab, CC BY 4.0. See `data/top8000_rama/NOTICE.md`.

/// Bins per axis.
pub const BINS: usize = 180;
/// Degrees per bin.
pub const BIN_WIDTH: f32 = 2.0;

const TABLE_CELLS: usize = BINS * BINS;
const PACKED: &[u8] = include_bytes!(concat!(env!("OUT_DIR"), "/rama8000.bin"));

/// Residue classes, in the order `build.rs` packed them. These are the six
/// classes MolProbity distinguishes; each has its own reference distribution
/// because the backbone is differently constrained in each.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(usize)]
pub enum RamaClass {
    /// Everything that is not one of the special cases below.
    General = 0,
    /// Glycine: no side chain, so the left-handed regions are fully
    /// populated. The grid is symmetrised.
    Gly = 1,
    /// Proline in a cis peptide bond.
    CisPro = 2,
    /// Proline in a trans peptide bond.
    TransPro = 3,
    /// Any residue whose *next* residue is proline: the following ring
    /// restricts ψ.
    PrePro = 4,
    /// Isoleucine and valine: β-branched, so φ/ψ is tighter than general.
    IleVal = 5,
}

impl RamaClass {
    pub fn as_str(self) -> &'static str {
        match self {
            RamaClass::General => "general",
            RamaClass::Gly => "glycine",
            RamaClass::CisPro => "cis-proline",
            RamaClass::TransPro => "trans-proline",
            RamaClass::PrePro => "pre-proline",
            RamaClass::IleVal => "isoleucine-valine",
        }
    }

    /// Contour value at or above which a residue is *allowed*, from
    /// `ramalyze.evalScore` in cctbx: 0.0005 for the general case, 0.002 for
    /// cis-proline, 0.001 for everything else.
    #[inline]
    pub fn allowed_cutoff(self) -> f32 {
        match self {
            RamaClass::General => 0.0005,
            RamaClass::CisPro => 0.0020,
            _ => 0.0010,
        }
    }
}

/// Contour value at or above which a residue is *favored*, for every class.
pub const FAVORED_CUTOFF: f32 = 0.02;

/// Three-state verdict.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Zone {
    Favored,
    Allowed,
    Outlier,
}

impl Zone {
    /// Encoding used by the per-residue TSV: 0 favored, 1 allowed, 2 outlier.
    pub fn as_code(self) -> u8 {
        match self {
            Zone::Favored => 0,
            Zone::Allowed => 1,
            Zone::Outlier => 2,
        }
    }
}

#[inline]
fn decode(q: u16) -> f32 {
    let r = q as f32 / 65535.0;
    r * r * r * r
}

#[inline]
fn cell(class: RamaClass, i: usize, j: usize) -> f32 {
    let base = (class as usize) * TABLE_CELLS * 2;
    let off = base + (i * BINS + j) * 2;
    let q = u16::from_le_bytes([PACKED[off], PACKED[off + 1]]);
    decode(q)
}

/// Wraps an angle into `[-180, 180)`.
#[inline]
pub fn wrap180(mut a: f32) -> f32 {
    while a < -180.0 {
        a += 360.0;
    }
    while a >= 180.0 {
        a -= 360.0;
    }
    a
}

/// Contour value at `(phi, psi)` for `class`, bilinearly interpolated
/// between bin centres with wrap-around on both axes.
///
/// Bin centres sit at −179, −177, …, 179. Interpolating rather than taking
/// the nearest bin removes the 2° staircase at zone boundaries, which
/// otherwise shows up as a handful of residues flipping class on a
/// structure that was merely re-refined.
pub fn contour_value(phi: f32, psi: f32, class: RamaClass) -> f32 {
    if !phi.is_finite() || !psi.is_finite() {
        return 0.0;
    }
    let (i0, di) = bin_and_frac(phi);
    let (j0, dj) = bin_and_frac(psi);
    let i1 = (i0 + 1) % BINS;
    let j1 = (j0 + 1) % BINS;

    let v00 = cell(class, i0, j0);
    let v10 = cell(class, i1, j0);
    let v01 = cell(class, i0, j1);
    let v11 = cell(class, i1, j1);

    let a = v00 + (v10 - v00) * di;
    let b = v01 + (v11 - v01) * di;
    a + (b - a) * dj
}

/// Lower bin index and the fractional position between that bin's centre
/// and the next one.
#[inline]
fn bin_and_frac(angle: f32) -> (usize, f32) {
    // Centre of bin k is -179 + 2k, so the position in "centre units" is
    // (angle + 179) / 2, which may be negative for angles below -179.
    let t = (wrap180(angle) + 179.0) / BIN_WIDTH;
    let floor = t.floor();
    let frac = t - floor;
    let idx = floor as i32;
    let idx = idx.rem_euclid(BINS as i32) as usize;
    (idx, frac)
}

/// Classifies `(phi, psi)` for `class` with the MolProbity cutoffs.
pub fn classify(phi: f32, psi: f32, class: RamaClass) -> Zone {
    zone_for_value(contour_value(phi, psi, class), class)
}

#[inline]
pub fn zone_for_value(value: f32, class: RamaClass) -> Zone {
    if value >= FAVORED_CUTOFF {
        Zone::Favored
    } else if value >= class.allowed_cutoff() {
        Zone::Allowed
    } else {
        Zone::Outlier
    }
}

/// Picks the residue class the way `ramalyze` does, in this order: glycine,
/// proline (cis or trans by the preceding ω), pre-proline, Ile/Val, general.
///
/// `omega_prev` is the ω of the peptide bond *entering* this residue, i.e.
/// the ω reported for residue `i-1`. cctbx calls a peptide cis-like when
/// |ω| < 90°. `None` means unknown, and a proline then counts as trans,
/// which is the common case by roughly 20:1.
pub fn class_for(aa: u8, aa_next: Option<u8>, omega_prev: Option<f32>) -> RamaClass {
    const GLY: u8 = 5;
    const PRO: u8 = 12;
    const ILE: u8 = 7;
    const VAL: u8 = 17;
    if aa == GLY {
        RamaClass::Gly
    } else if aa == PRO {
        let cis = omega_prev
            .map(|o| wrap180(o).abs() < 90.0)
            .unwrap_or(false);
        if cis {
            RamaClass::CisPro
        } else {
            RamaClass::TransPro
        }
    } else if aa_next == Some(PRO) {
        RamaClass::PrePro
    } else if aa == ILE || aa == VAL {
        RamaClass::IleVal
    } else {
        RamaClass::General
    }
}

#[cfg(test)]
#[path = "rama_tables_tests.rs"]
mod tests;
