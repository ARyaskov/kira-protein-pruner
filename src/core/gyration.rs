//! Radius of gyration, its expected value, and shape anisotropy.
//!
//! The pipeline used to carry two unrelated expectations for the radius of
//! gyration and gate rejects on both:
//!
//!   * `topology_basic`: absolute bounds `[a, b] · N^(1/3)`.
//!   * `structure_topology`: `2.0 · N^0.333`, with a ratio window.
//!
//! Neither matched the measured scaling, and both were applied to whole
//! assemblies using a single-domain law. Measured on lysozyme (1AKI, N = 129,
//! Rg = 13.8 Å) the old expectation was 10.1 Å, a ratio of 1.36 for a
//! textbook-compact protein — so a native monomer sat two thirds of the way
//! to the reject threshold before anything was wrong with it.
//!
//! This module holds the single law both stages now use, plus the per-chain
//! decomposition that makes the number meaningful for multimers.
//!
//! ## The scaling law
//!
//! For compact globular proteins the folded-state radius of gyration follows
//! a power law in chain length:
//!
//! ```text
//! Rg_expected = 2.2 · N^0.38   (Å)
//! ```
//!
//! The exponent is the folded-state value (Dima & Thirumalai 2004 report
//! ~0.4 for folded proteins against ~0.6 for a random coil); the prefactor is
//! the standard fit. Checked against the structures in this repository:
//!
//! | Structure | N (chain) | Rg measured | Rg expected | ratio |
//! |---|---|---|---|---|
//! | 1AKI (lysozyme) | 129 | 13.8 Å | 13.9 Å | 0.99 |
//! | 6VSB chain A | 959 | 45.5 Å | 29.9 Å | 1.52 |
//!
//! Lysozyme lands on 1.00. The spike protomer is genuinely elongated — it is
//! a spring-loaded fusion machine, not a globule — and a ratio of 1.5 is the
//! honest answer for it rather than an artefact of the law.
//!
//! ## Assemblies
//!
//! The radius of gyration of an assembly is not related to the single-chain
//! law: three protomers arranged around a threefold axis have a larger Rg
//! than any of them. Gating on the assembly value rejects every multimer.
//! [`GyrationReport`] therefore reports the assembly value for information
//! and gates on the per-chain ratios.

use serde::Serialize;

use crate::core::Protein;

/// Prefactor of the folded-state scaling law, Å.
pub const RG_PREFACTOR: f32 = 2.2;
/// Exponent of the folded-state scaling law.
pub const RG_EXPONENT: f32 = 0.38;

/// Expected radius of gyration of a compact globular chain of `n` residues.
/// Returns 0 for `n == 0`.
#[inline]
pub fn expected_rg(n: usize) -> f32 {
    expected_rg_with(n, RG_PREFACTOR, RG_EXPONENT)
}

/// [`expected_rg`] with an explicit prefactor and exponent, for callers that
/// expose them as configuration.
#[inline]
pub fn expected_rg_with(n: usize, prefactor: f32, exponent: f32) -> f32 {
    if n == 0 {
        return 0.0;
    }
    prefactor * (n as f32).powf(exponent)
}

/// Radius of gyration of the given CA coordinates.
pub fn radius_of_gyration(xs: &[f32], ys: &[f32], zs: &[f32], indices: &[usize]) -> f32 {
    let n = indices.len();
    if n == 0 {
        return 0.0;
    }
    let inv = 1.0f64 / n as f64;
    let mut cx = 0.0f64;
    let mut cy = 0.0f64;
    let mut cz = 0.0f64;
    for &i in indices {
        cx += xs[i] as f64;
        cy += ys[i] as f64;
        cz += zs[i] as f64;
    }
    cx *= inv;
    cy *= inv;
    cz *= inv;
    let mut sum = 0.0f64;
    for &i in indices {
        let dx = xs[i] as f64 - cx;
        let dy = ys[i] as f64 - cy;
        let dz = zs[i] as f64 - cz;
        sum += dx * dx + dy * dy + dz * dz;
    }
    (sum * inv).sqrt() as f32
}

/// One chain's gyration numbers.
#[derive(Debug, Serialize, Clone)]
pub struct ChainGyration {
    /// Author chain label.
    pub chain: String,
    /// Residues of this chain that survived the mask.
    pub residues: usize,
    pub rg: f32,
    pub rg_expected: f32,
    /// `rg / rg_expected`. 1.0 means "as compact as a globular protein of
    /// this length".
    pub ratio: f32,
    /// Asphericity in [0, 1] from the gyration tensor: 0 for a sphere, 1 for
    /// a line. Distinguishes "elongated" (a coiled-coil or a fusion spike,
    /// high asphericity, high ratio) from "swollen" (a collapsed-but-loose
    /// design, low asphericity, high ratio) — two failure modes the ratio
    /// alone cannot tell apart.
    pub asphericity: f32,
}

/// Gyration analysis of a structure: per chain, plus the assembly value.
#[derive(Debug, Serialize, Clone, Default)]
pub struct GyrationReport {
    /// Radius of gyration of every unmasked residue, all chains together.
    /// Reported for information; never gated, because the single-chain law
    /// does not apply to an assembly.
    pub assembly_rg: f32,
    /// Asphericity of the whole assembly.
    pub assembly_asphericity: f32,
    pub chains: Vec<ChainGyration>,
    /// Largest per-chain ratio, i.e. the least compact chain. This is the
    /// number to gate on.
    pub max_chain_ratio: f32,
    /// Smallest per-chain ratio.
    pub min_chain_ratio: f32,
    /// Label of the chain that produced `max_chain_ratio`.
    pub worst_chain: Option<String>,
}

/// Computes per-chain and assembly gyration for the unmasked residues.
///
/// Chains shorter than `min_chain_residues` are measured but excluded from
/// `max_chain_ratio`/`min_chain_ratio`: the scaling law is meaningless for a
/// handful of residues, and a short peptide tail would otherwise dominate the
/// verdict.
pub fn compute_gyration(
    protein: &Protein,
    mask: &[u8],
    prefactor: f32,
    exponent: f32,
    min_chain_residues: usize,
) -> GyrationReport {
    let n = protein.n_res;
    let mut all: Vec<usize> = Vec::with_capacity(n);
    for i in 0..n {
        if mask.get(i).copied().unwrap_or(1) == 0 {
            all.push(i);
        }
    }
    if all.is_empty() {
        return GyrationReport::default();
    }

    let mut report = GyrationReport {
        assembly_rg: radius_of_gyration(&protein.ca_x, &protein.ca_y, &protein.ca_z, &all),
        assembly_asphericity: asphericity(&protein.ca_x, &protein.ca_y, &protein.ca_z, &all),
        chains: Vec::new(),
        max_chain_ratio: f32::NAN,
        min_chain_ratio: f32::NAN,
        worst_chain: None,
    };

    // Group the unmasked residues by chain id. Ids are dense and small, so a
    // single pass over `all` with a running id is enough — residues of one
    // chain are contiguous in the parsed order.
    let mut start = 0usize;
    while start < all.len() {
        let chain_id = protein.chain_id[all[start]];
        let mut end = start + 1;
        while end < all.len() && protein.chain_id[all[end]] == chain_id {
            end += 1;
        }
        let indices = &all[start..end];
        let residues = indices.len();
        let rg = radius_of_gyration(&protein.ca_x, &protein.ca_y, &protein.ca_z, indices);
        let rg_expected = expected_rg_with(residues, prefactor, exponent);
        let ratio = if rg_expected > 0.0 {
            rg / rg_expected
        } else {
            f32::NAN
        };
        report.chains.push(ChainGyration {
            chain: protein.chain_label_of(chain_id),
            residues,
            rg,
            rg_expected,
            ratio,
            asphericity: asphericity(&protein.ca_x, &protein.ca_y, &protein.ca_z, indices),
        });
        start = end;
    }

    for chain in &report.chains {
        if chain.residues < min_chain_residues || !chain.ratio.is_finite() {
            continue;
        }
        if !report.max_chain_ratio.is_finite() || chain.ratio > report.max_chain_ratio {
            report.max_chain_ratio = chain.ratio;
            report.worst_chain = Some(chain.chain.clone());
        }
        if !report.min_chain_ratio.is_finite() || chain.ratio < report.min_chain_ratio {
            report.min_chain_ratio = chain.ratio;
        }
    }

    report
}

/// Asphericity from the gyration tensor, normalised to [0, 1].
///
/// With eigenvalues `l1 >= l2 >= l3` of the gyration tensor,
/// `delta = 1 - 3·(l1·l2 + l2·l3 + l3·l1) / (l1+l2+l3)²`, which is 0 for a
/// sphere and 1 for a straight line. Computed in closed form from the
/// characteristic polynomial: the tensor is real symmetric 3×3, so no
/// iterative eigensolver is needed.
pub fn asphericity(xs: &[f32], ys: &[f32], zs: &[f32], indices: &[usize]) -> f32 {
    let n = indices.len();
    if n < 3 {
        return 0.0;
    }
    let inv = 1.0f64 / n as f64;
    let (mut cx, mut cy, mut cz) = (0.0f64, 0.0f64, 0.0f64);
    for &i in indices {
        cx += xs[i] as f64;
        cy += ys[i] as f64;
        cz += zs[i] as f64;
    }
    cx *= inv;
    cy *= inv;
    cz *= inv;

    let mut t = [[0.0f64; 3]; 3];
    for &i in indices {
        let d = [xs[i] as f64 - cx, ys[i] as f64 - cy, zs[i] as f64 - cz];
        for a in 0..3 {
            for b in 0..3 {
                t[a][b] += d[a] * d[b];
            }
        }
    }
    for row in t.iter_mut() {
        for v in row.iter_mut() {
            *v *= inv;
        }
    }

    // Invariants of the symmetric tensor: trace, and the sum of principal
    // 2x2 minors, which equals l1*l2 + l2*l3 + l3*l1.
    let trace = t[0][0] + t[1][1] + t[2][2];
    if trace <= 0.0 {
        return 0.0;
    }
    let minor_sum = (t[0][0] * t[1][1] - t[0][1] * t[1][0])
        + (t[1][1] * t[2][2] - t[1][2] * t[2][1])
        + (t[0][0] * t[2][2] - t[0][2] * t[2][0]);
    let delta = 1.0 - 3.0 * minor_sum / (trace * trace);
    (delta.clamp(0.0, 1.0)) as f32
}

#[cfg(test)]
#[path = "gyration_tests.rs"]
mod tests;
