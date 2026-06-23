//! Per-residue feature extraction.
//!
//! Emits a long-format table where each row describes one residue of one
//! protein, with topology- and chemistry-derived features used by downstream
//! statistical analyses (mutation effects vs. WT residue centrality, etc).
//!
//! Fields:
//!   * `protein_id`         — `pdb_stem` for the input file.
//!   * `chain`              — bijective base-26 chain label ("A", "B", …).
//!   * `residue_index`      — 1-based position in the protein.
//!   * `aa`                 — one-letter amino acid (`X` for unknown).
//!   * `plddt`              — per-residue pLDDT (or NaN).
//!   * `phi`, `psi`, `omega` — backbone dihedrals in degrees.
//!   * `ss_label`           — 0=coil, 1=helix, 2=strand.
//!   * `degree_8a`          — number of CA neighbours within 8 Å with
//!                            sequence separation > 2 (true structural contacts).
//!   * `neighbor_count_10a` — CA neighbours within 10 Å (no sequence filter).
//!                            Used as a burial proxy.
//!   * `cb_neighbor_count_8a` — CB-CB neighbours within 8 Å (Gly falls back to CA).
//!   * `hydrophobic_neighbor_count` — number of 8-Å neighbours whose aa is
//!                                    in {A, V, I, L, M, F, W, Y}.
//!   * `charged_neighbor_count` — number of 8-Å neighbours whose aa is in
//!                                {D, E, K, R}.
//!   * `is_core`            — `neighbor_count_10a >= 18`.
//!   * `is_surface`         — `neighbor_count_10a <= 10`.
//!   * `local_contact_density` — `degree_8a / (length of local 5-window)`.
//!   * `sap_value`          — Lauer 2012 SAP at this residue.
//!   * `rama_zone`          — 0=favored, 1=allowed, 2=outlier.
//!   * `ca_bond_outlier`    — `|d(CA_i, CA_{i+1}) - 3.8| > 0.5`, intra-chain.
//!   * `omega_strained`     — `|ω - 180°|>30°` AND not cis-Pro.
//!   * `is_hydrophobic`     — quick chemistry flag.
//!   * `is_charged`         — quick chemistry flag.
//!
//! This module is intentionally self-contained: it does NOT depend on the
//! Stage/Batch/RunReport machinery, so it can be invoked directly from
//! `cmd_run` after the parse stage. The output is a TSV path.

use anyhow::{Context, Result};
use serde::Serialize;
use std::io::Write;
use std::path::Path;

use crate::core::Protein;
use crate::pipeline::geometry::ramachandran;
use crate::pipeline::secondary;

pub mod centrality;
pub mod mutation_risk;

const AA_ONE_LETTER: [&str; 21] = [
    "A", "C", "D", "E", "F", "G", "H", "I", "K", "L",
    "M", "N", "P", "Q", "R", "S", "T", "V", "W", "Y", "X",
];

/// Hydrophobic set (Black & Mould top half): A, V, I, L, M, F, W, Y.
#[inline]
fn is_hydrophobic(aa: u8) -> bool {
    matches!(aa, 0 | 4 | 7 | 9 | 10 | 17 | 18 | 19)
}

/// Charged set at neutral pH: D, E, K, R.
#[inline]
fn is_charged(aa: u8) -> bool {
    matches!(aa, 2 | 3 | 8 | 14)
}

#[derive(Debug, Serialize, Clone)]
pub struct ResidueRow {
    pub protein_id: String,
    pub chain: String,
    pub residue_index: u32,
    pub aa: &'static str,
    pub plddt: f32,
    pub phi: f32,
    pub psi: f32,
    pub omega: f32,
    pub ss_label: u8,
    pub degree_8a: u32,
    pub neighbor_count_10a: u32,
    pub cb_neighbor_count_8a: u32,
    pub hydrophobic_neighbor_count: u32,
    pub charged_neighbor_count: u32,
    pub is_core: bool,
    pub is_surface: bool,
    pub local_contact_density: f32,
    pub sap_value: f32,
    pub rama_zone: u8,
    pub ca_bond_outlier: bool,
    pub omega_strained: bool,
    pub is_hydrophobic: bool,
    pub is_charged: bool,
    /// Brandes betweenness centrality (normalised, ∈ [0, 1]).
    pub betweenness: f32,
    /// k-core membership: largest k such that the residue is in the k-core
    /// of the intra-chain 8 Å contact graph.
    pub k_core: u32,
    /// Number of fundamental cycles (relative to a BFS spanning tree)
    /// passing through this residue.
    pub cycle_participation: u32,
    /// Topological Lock Score ∈ [0, 1]. See `centrality::compute_tls`.
    /// 5× enrichment for strong-destabilising mutations at TLS > 0.5.
    pub tls: f32,
    /// Discrete risk band derived from TLS: `none` / `elevated` / `lock`.
    pub tls_label: &'static str,
    /// **Conditional TLS**: rank-norm of betweenness within
    /// (protein × is_core × degree_bin × wt_aa). NaN if the slice has
    /// fewer than 3 residues. Removes the three biggest confounders.
    pub ctls: f32,
    /// Refined structural location type: one of `deep_core` / `mid_core` /
    /// `boundary_lock` / `bridge` / `surface_bridge` / `other`. See
    /// `centrality::LocationType` docs.
    pub location_type: &'static str,
    /// **Position risk tier** derived from `location_type` alone (mutation
    /// chemistry not yet known). One of `extreme` / `very_high` / `high` /
    /// `moderate_high` / `moderate` / `low`. See
    /// `mutation_risk::position_risk_tier`.
    pub position_risk_tier: &'static str,
    /// `true` when the residue is a buried aromatic anchor: WT ∈ {F, Y, W}
    /// AND `location_type` is `deep_core` or `mid_core`. Tsuboyama 2023:
    /// removing such an anchor lands a median ΔΔG of about −2.5 kcal/mol.
    pub is_aromatic_anchor: bool,
    /// Within-protein rank-normalised betweenness ∈ [0, 1]. Cheap surrogate
    /// for "is this residue in the per-protein high-betweenness regime that
    /// triggers the topology-modulated insertion rules in `mutation_risk`".
    pub betw_pct: f32,
    /// `true` when this residue (one of C, H, D, E) sits in a 3D cluster of
    /// ≥3 potential metal-coordinating ligands (all-pairwise CB-CB < 8 Å).
    /// Flags probable Zn²⁺ / Fe²⁺ / Mg²⁺ / Cu²⁺ binding sites that
    /// AlphaFold does not model directly.  See
    /// `centrality::compute_metal_anchor_clusters`.
    pub is_metal_anchor: bool,
}

/// Compute per-residue features for one protein.
pub fn compute(protein_id: &str, protein: &Protein) -> Vec<ResidueRow> {
    compute_with_options(protein_id, protein, &centrality::CentralityOptions::default())
}

/// Variant of `compute` that accepts tunable centrality options (e.g.
/// approximate Brandes betweenness via source sampling).
pub fn compute_with_options(
    protein_id: &str,
    protein: &Protein,
    opts: &centrality::CentralityOptions,
) -> Vec<ResidueRow> {
    let n = protein.n_res;
    let mut rows = Vec::with_capacity(n);

    let mask = vec![0u8; n];
    let ss = secondary::compute_secondary_labels(protein, &mask);
    let (phis, psis, omegas, rama_zones) = compute_backbone_dihedrals_and_rama(protein);
    let sap = compute_per_residue_sap(protein);
    let degree_8 = ca_degree(protein, 8.0, true);
    let n10 = ca_degree(protein, 10.0, false);
    let cb_n8 = cb_degree(protein, 8.0);
    let (hydro_n, charged_n) = chemistry_neighbours(protein, 8.0);
    let ca_outliers = ca_bond_outliers(protein);
    let cent = centrality::compute_with_options(protein, opts);
    let betw_pct = mutation_risk::betweenness_percentile(&cent.betweenness);

    for i in 0..n {
        let aa_idx = protein.aa.get(i).copied().unwrap_or(20) as usize;
        let aa = AA_ONE_LETTER[aa_idx.min(20)];
        let omega = omegas[i];
        let omega_strained = if omega.is_finite() {
            let abs_omega = omega.abs();
            let trans_ok = (150.0..=180.0).contains(&abs_omega);
            let cis_pro = abs_omega <= 30.0 && aa_idx == 12;
            !(trans_ok || cis_pro)
        } else {
            false
        };
        let degree = degree_8[i];
        let local_density = if n > 0 {
            let lo = i.saturating_sub(2);
            let hi = (i + 3).min(n);
            let window = hi - lo;
            if window > 0 {
                degree as f32 / window as f32
            } else {
                0.0
            }
        } else {
            0.0
        };
        rows.push(ResidueRow {
            protein_id: protein_id.to_string(),
            chain: Protein::chain_label(protein.chain_id.get(i).copied().unwrap_or(0)),
            residue_index: (i as u32) + 1,
            aa,
            plddt: protein.plddt.get(i).copied().unwrap_or(f32::NAN),
            phi: phis[i],
            psi: psis[i],
            omega: omegas[i],
            ss_label: ss[i],
            degree_8a: degree,
            neighbor_count_10a: n10[i],
            cb_neighbor_count_8a: cb_n8[i],
            hydrophobic_neighbor_count: hydro_n[i],
            charged_neighbor_count: charged_n[i],
            is_core: n10[i] >= 18,
            is_surface: n10[i] <= 10,
            local_contact_density: local_density,
            sap_value: sap.get(i).copied().unwrap_or(0.0),
            rama_zone: rama_zones[i],
            ca_bond_outlier: ca_outliers[i],
            omega_strained,
            is_hydrophobic: is_hydrophobic(protein.aa.get(i).copied().unwrap_or(20)),
            is_charged: is_charged(protein.aa.get(i).copied().unwrap_or(20)),
            betweenness: cent.betweenness.get(i).copied().unwrap_or(0.0),
            k_core: cent.k_core.get(i).copied().unwrap_or(0),
            cycle_participation: cent.cycle_participation.get(i).copied().unwrap_or(0),
            tls: cent.tls.get(i).copied().unwrap_or(0.0),
            tls_label: cent
                .tls_label
                .get(i)
                .copied()
                .unwrap_or(centrality::TlsLabel::None)
                .as_str(),
            ctls: cent.ctls.get(i).copied().unwrap_or(f32::NAN),
            location_type: cent
                .location_type
                .get(i)
                .copied()
                .unwrap_or(centrality::LocationType::Other)
                .as_str(),
            position_risk_tier: mutation_risk::position_risk_tier_full(
                cent.location_type
                    .get(i)
                    .copied()
                    .unwrap_or(centrality::LocationType::Other),
                protein.plddt.get(i).copied().unwrap_or(f32::NAN),
                cent.is_metal_anchor.get(i).copied().unwrap_or(false),
            )
            .as_str(),
            is_aromatic_anchor: {
                let loc = cent
                    .location_type
                    .get(i)
                    .copied()
                    .unwrap_or(centrality::LocationType::Other);
                let aromatic = matches!(aa_idx, 4 | 18 | 19);
                aromatic
                    && matches!(
                        loc,
                        centrality::LocationType::DeepCore | centrality::LocationType::MidCore
                    )
            },
            betw_pct: betw_pct.get(i).copied().unwrap_or(0.0),
            is_metal_anchor: cent.is_metal_anchor.get(i).copied().unwrap_or(false),
        });
    }
    rows
}

/// Write a header-less single-protein TSV (used in batch mode where the
/// header is emitted once by the caller).
pub fn write_tsv(path: &Path, rows: &[ResidueRow], emit_header: bool) -> Result<()> {
    let mut f = std::fs::File::create(path)
        .with_context(|| format!("create per-residue TSV {}", path.display()))?;
    if emit_header {
        writeln!(
            f,
            "protein_id\tchain\tresidue_index\taa\tplddt\tphi\tpsi\tomega\tss_label\t\
             degree_8a\tneighbor_count_10a\tcb_neighbor_count_8a\t\
             hydrophobic_neighbor_count\tcharged_neighbor_count\t\
             is_core\tis_surface\tlocal_contact_density\tsap_value\trama_zone\t\
             ca_bond_outlier\tomega_strained\tis_hydrophobic\tis_charged\t\
             betweenness\tk_core\tcycle_participation\ttls\ttls_label\tctls\tlocation_type\t\
             position_risk_tier\tis_aromatic_anchor\tbetw_pct\tis_metal_anchor"
        )?;
    }
    for r in rows {
        writeln!(
            f,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}",
            r.protein_id,
            r.chain,
            r.residue_index,
            r.aa,
            f32_or_nan(r.plddt),
            f32_or_nan(r.phi),
            f32_or_nan(r.psi),
            f32_or_nan(r.omega),
            r.ss_label,
            r.degree_8a,
            r.neighbor_count_10a,
            r.cb_neighbor_count_8a,
            r.hydrophobic_neighbor_count,
            r.charged_neighbor_count,
            r.is_core,
            r.is_surface,
            r.local_contact_density,
            r.sap_value,
            r.rama_zone,
            r.ca_bond_outlier,
            r.omega_strained,
            r.is_hydrophobic,
            r.is_charged,
            r.betweenness,
            r.k_core,
            r.cycle_participation,
            r.tls,
            r.tls_label,
            f32_or_nan(r.ctls),
            r.location_type,
            r.position_risk_tier,
            r.is_aromatic_anchor,
            r.betw_pct,
            r.is_metal_anchor,
        )?;
    }
    Ok(())
}

fn f32_or_nan(v: f32) -> String {
    if v.is_nan() {
        "NaN".to_string()
    } else {
        format!("{:.4}", v)
    }
}


fn ca_degree(protein: &Protein, radius: f32, exclude_short_range: bool) -> Vec<u32> {
    let n = protein.n_res;
    let r2 = radius * radius;
    let mut out = vec![0u32; n];
    for i in 0..n {
        let ix = protein.ca_x[i];
        let iy = protein.ca_y[i];
        let iz = protein.ca_z[i];
        let chain_i = protein.chain_id[i];
        for j in 0..n {
            if j == i {
                continue;
            }
            if protein.chain_id[j] != chain_i {
                continue;
            }
            if exclude_short_range && i.abs_diff(j) <= 2 {
                continue;
            }
            let dx = protein.ca_x[j] - ix;
            let dy = protein.ca_y[j] - iy;
            let dz = protein.ca_z[j] - iz;
            if dx * dx + dy * dy + dz * dz <= r2 {
                out[i] += 1;
            }
        }
    }
    out
}

fn cb_degree(protein: &Protein, radius: f32) -> Vec<u32> {
    let n = protein.n_res;
    if protein.cb_x.len() != n {
        return ca_degree(protein, radius, false);
    }
    let r2 = radius * radius;
    let mut out = vec![0u32; n];
    for i in 0..n {
        let (ix, iy, iz) = if protein.cb_x[i].is_nan() {
            (protein.ca_x[i], protein.ca_y[i], protein.ca_z[i])
        } else {
            (protein.cb_x[i], protein.cb_y[i], protein.cb_z[i])
        };
        let chain_i = protein.chain_id[i];
        for j in 0..n {
            if j == i {
                continue;
            }
            if protein.chain_id[j] != chain_i {
                continue;
            }
            let (jx, jy, jz) = if protein.cb_x[j].is_nan() {
                (protein.ca_x[j], protein.ca_y[j], protein.ca_z[j])
            } else {
                (protein.cb_x[j], protein.cb_y[j], protein.cb_z[j])
            };
            let dx = jx - ix;
            let dy = jy - iy;
            let dz = jz - iz;
            if dx * dx + dy * dy + dz * dz <= r2 {
                out[i] += 1;
            }
        }
    }
    out
}

fn chemistry_neighbours(protein: &Protein, radius: f32) -> (Vec<u32>, Vec<u32>) {
    let n = protein.n_res;
    let r2 = radius * radius;
    let mut hydro = vec![0u32; n];
    let mut charged = vec![0u32; n];
    for i in 0..n {
        let ix = protein.ca_x[i];
        let iy = protein.ca_y[i];
        let iz = protein.ca_z[i];
        let chain_i = protein.chain_id[i];
        for j in 0..n {
            if j == i {
                continue;
            }
            if protein.chain_id[j] != chain_i {
                continue;
            }
            if i.abs_diff(j) <= 2 {
                continue;
            }
            let dx = protein.ca_x[j] - ix;
            let dy = protein.ca_y[j] - iy;
            let dz = protein.ca_z[j] - iz;
            if dx * dx + dy * dy + dz * dz <= r2 {
                let aa_j = protein.aa[j];
                if is_hydrophobic(aa_j) {
                    hydro[i] += 1;
                }
                if is_charged(aa_j) {
                    charged[i] += 1;
                }
            }
        }
    }
    (hydro, charged)
}

fn ca_bond_outliers(protein: &Protein) -> Vec<bool> {
    let n = protein.n_res;
    let mut out = vec![false; n];
    for i in 0..n.saturating_sub(1) {
        if protein.chain_id[i] != protein.chain_id[i + 1] {
            continue;
        }
        let dx = protein.ca_x[i + 1] - protein.ca_x[i];
        let dy = protein.ca_y[i + 1] - protein.ca_y[i];
        let dz = protein.ca_z[i + 1] - protein.ca_z[i];
        let d = (dx * dx + dy * dy + dz * dz).sqrt();
        if (d - 3.8).abs() > 0.5 {
            out[i] = true;
            out[i + 1] = true;
        }
    }
    out
}

fn compute_backbone_dihedrals_and_rama(
    protein: &Protein,
) -> (Vec<f32>, Vec<f32>, Vec<f32>, Vec<u8>) {
    let n = protein.n_res;
    let mut phis = vec![f32::NAN; n];
    let mut psis = vec![f32::NAN; n];
    let mut omegas = vec![f32::NAN; n];
    let mut zones = vec![0u8; n];

    for i in 0..n {
        if i + 1 < n && protein.chain_id[i] == protein.chain_id[i + 1] {
            if let Some(omega) = dihedral(
                protein.ca_x[i], protein.ca_y[i], protein.ca_z[i],
                protein.c_x[i], protein.c_y[i], protein.c_z[i],
                protein.n_x[i + 1], protein.n_y[i + 1], protein.n_z[i + 1],
                protein.ca_x[i + 1], protein.ca_y[i + 1], protein.ca_z[i + 1],
            ) {
                omegas[i] = omega;
            }
        }
        if i == 0 || i + 1 >= n {
            continue;
        }
        let chain_i = protein.chain_id[i];
        if protein.chain_id[i - 1] != chain_i || protein.chain_id[i + 1] != chain_i {
            continue;
        }
        if let Some(phi) = dihedral(
            protein.c_x[i - 1], protein.c_y[i - 1], protein.c_z[i - 1],
            protein.n_x[i], protein.n_y[i], protein.n_z[i],
            protein.ca_x[i], protein.ca_y[i], protein.ca_z[i],
            protein.c_x[i], protein.c_y[i], protein.c_z[i],
        ) {
            phis[i] = phi;
        }
        if let Some(psi) = dihedral(
            protein.n_x[i], protein.n_y[i], protein.n_z[i],
            protein.ca_x[i], protein.ca_y[i], protein.ca_z[i],
            protein.c_x[i], protein.c_y[i], protein.c_z[i],
            protein.n_x[i + 1], protein.n_y[i + 1], protein.n_z[i + 1],
        ) {
            psis[i] = psi;
        }
        if phis[i].is_finite() && psis[i].is_finite() {
            let aa_i = protein.aa[i];
            let aa_next = protein.aa.get(i + 1).copied().unwrap_or(20);
            zones[i] = ramachandran::classify_zone_public(phis[i], psis[i], aa_i, aa_next);
        }
    }
    (phis, psis, omegas, zones)
}

fn compute_per_residue_sap(protein: &Protein) -> Vec<f32> {
    crate::pipeline::geometry::sap_score::compute_per_residue_sap(protein)
}

fn dihedral(
    ax: f32, ay: f32, az: f32,
    bx: f32, by: f32, bz: f32,
    cx: f32, cy: f32, cz: f32,
    dx: f32, dy: f32, dz: f32,
) -> Option<f32> {
    if ax.is_nan() || bx.is_nan() || cx.is_nan() || dx.is_nan() {
        return None;
    }
    let b1 = [bx - ax, by - ay, bz - az];
    let b2 = [cx - bx, cy - by, cz - bz];
    let b3 = [dx - cx, dy - cy, dz - cz];
    let n1 = cross(b1, b2);
    let n2 = cross(b2, b3);
    let n1_len = norm(n1);
    let n2_len = norm(n2);
    if n1_len == 0.0 || n2_len == 0.0 {
        return None;
    }
    let n1n = [n1[0] / n1_len, n1[1] / n1_len, n1[2] / n1_len];
    let n2n = [n2[0] / n2_len, n2[1] / n2_len, n2[2] / n2_len];
    let b2u = unit(b2);
    let m1 = cross(n1n, b2u);
    let x = dot(n1n, n2n);
    let y = dot(m1, n2n);
    Some(y.atan2(x).to_degrees())
}

#[inline]
fn dot(a: [f32; 3], b: [f32; 3]) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn cross(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
fn norm(v: [f32; 3]) -> f32 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

#[inline]
fn unit(v: [f32; 3]) -> [f32; 3] {
    let n = norm(v);
    if n == 0.0 {
        [0.0; 3]
    } else {
        [v[0] / n, v[1] / n, v[2] / n]
    }
}

#[cfg(test)]
mod tests;
