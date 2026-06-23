//! Chemistry-aware mutation risk classification.
//!
//! Encodes the rules derived from `docs/research/11_layered_core_and_boundary_locks.md`
//! and `docs/research/12_aromatic_anchors_and_two_axis_model.md`, validated on
//! 245 518 single mutations from Tsuboyama 2023.
//!
//! Two entry points:
//!
//!   * [`position_risk_tier`] — what is the **a-priori** risk class of this
//!     residue if a downstream consumer mutates *anything* here? Driven by
//!     `location_type` (the strongest single predictor we found, OR = 6.3× for
//!     deep_core, 2.9× for mid_core, 2.1× for boundary_lock in Tsuboyama).
//!
//!   * [`classify_mutation`] — given the WT residue features **and** a specific
//!     `(wt_aa, mut_aa)` pair, what mutation class is this and what severity
//!     should we expect? Honours the chemistry-modulated rules:
//!       - deep_core W → small/polar  → `Extreme` (~99 % strong-destab rate)
//!       - deep_core F/Y/W → anything non-aromatic → `VeryHigh` (~85 % rate)
//!       - deep_core or mid_core conservative hydrophobic swap → `High`
//!       - non-arom → F/Y/W at high betweenness → `High` (topology-modulated)
//!       - G → small at high-betw helical core → `ContextDependent` (sign reversal)
//!       - boundary_lock disruption → `High`
//!       - surface mutation → `Low`
//!
//! The numerical thresholds were calibrated against the
//! `step25_ddg_by_location_type` and `step33_within_wt_aa_deep_core` tables.
//!
//! Sign convention: ΔΔG ≤ −1.0 = strong destabilising (Tsuboyama mean-zero
//! per-position convention).

use serde::Serialize;

use crate::pipeline::per_residue::centrality::LocationType;

/// Discrete severity bands for mutation risk. Calibrated to Tsuboyama 2023
/// strong-destab (ΔΔG ≤ −1.0) rates.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum RiskTier {
    /// Expected strong-destab rate ≥ 0.85. Used for deep_core aromatic-anchor
    /// removal and deep_core W → small / W → polar.
    Extreme,
    /// Expected rate 0.55 – 0.85. Deep_core hydrophobic core swap, mid_core
    /// aromatic-anchor removal, deep_core charge introduction.
    VeryHigh,
    /// Expected rate 0.35 – 0.55. Mid_core disruption, boundary_lock
    /// disruption, deep_core conservative swap, high-betweenness aromatic
    /// insertion.
    High,
    /// Expected rate 0.20 – 0.35. Mild conservative substitutions in cores,
    /// most "other" location_type mutations.
    Moderate,
    /// Expected rate < 0.20. Surface and salvageable contexts.
    Low,
    /// Sign-uncertain case: high-betweenness Gly substitutions in helical
    /// dense cores can be *stabilising* (Tsuboyama median ΔΔG +0.28
    /// for G→A in this regime). Caller must consult the structural context.
    ContextDependent,
    /// **Honest non-prediction**: pLDDT < 50, the AlphaFold structure is
    /// not reliable enough for our structural priors. Defer to sequence-
    /// based predictors (AlphaMissense, EVE, ESM) or experimental data.
    /// This tier is *not* a risk estimate — it explicitly signals "we
    /// cannot decide from structure alone in this region".
    IdrUncertain,
}

impl RiskTier {
    pub fn as_str(self) -> &'static str {
        match self {
            RiskTier::Extreme => "extreme",
            RiskTier::VeryHigh => "very_high",
            RiskTier::High => "high",
            RiskTier::Moderate => "moderate",
            RiskTier::Low => "low",
            RiskTier::ContextDependent => "context_dependent",
            RiskTier::IdrUncertain => "idr_uncertain",
        }
    }
}

/// Categorical class describing *which* failure mode a mutation belongs to.
/// One mutation falls into exactly one class; ordering inside [`classify_mutation`]
/// reflects priority (the first matching rule wins).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum MutationRiskClass {
    /// W → small / W → polar in deep_core. 99 % strong-destab rate in
    /// Tsuboyama; the single most predictable failure class in the data.
    DeepCoreTrpAnchorRemoval,
    /// F/Y → small or polar in deep_core, or W → hydrophobic. ~85-90 %
    /// strong-destab rate.
    DeepCoreAromaticAnchorRemoval,
    /// F/Y/W → non-aromatic in mid_core or boundary_lock.
    AromaticAnchorRemoval,
    /// non-aromatic → F/Y/W at high betweenness (within-protein top 25 %).
    /// Topology-modulated: Cliff δ = −0.23 vs low-betw inserts.
    BulkyAromaticInsertionAtHighBetw,
    /// non-aromatic → F/Y/W in deep_core (regardless of betw).
    BulkyAromaticInsertionInDeepCore,
    /// Hydrophobic → small (e.g. L → A, V → A, I → A) in deep_core.
    /// Validated by step33 fixed-substitution table.
    DeepCoreCorePackingDisruption,
    /// Mutation at a boundary_lock position. Per step26, these are real
    /// risk positions with median ΔΔG = −1.03 / 51 % strong-destab.
    BoundaryLockDisruption,
    /// G → small (A, S, T, C) at high-betweenness helical core. Median
    /// ΔΔG in Tsuboyama is +0.28 (stabilising). Sign-reversed regime.
    GlycineHelicalPackingRestoration,
    /// G → anything elsewhere — typically destabilising in coil/strand,
    /// neutral on surfaces.
    GlycineSensitiveContext,
    /// Hydrophob → charged (D/E/K/R) in deep_core. Strong destabilisation.
    DeepCoreChargeIntroduction,
    /// Conservative hydrophobic swap in mid_core (e.g. L → V).
    MidCoreConservativeSwap,
    /// Any core/mid-core mutation not matching a more specific rule.
    GenericCoreDisruption,
    /// Surface / other location with no notable chemistry interaction.
    SurfaceOrPeripheral,
    /// Loss of a probable metal-coordination ligand (C / H / D / E that is
    /// part of a 3D cluster of ≥3 such residues). AlphaFold does not model
    /// Zn²⁺ / Fe²⁺ / Mg²⁺ etc., so without this flag the surrounding
    /// structure looks loose and the residue ends up in the wrong tier.
    /// Mutating away from C/H/D/E destroys the coordination sphere.
    MetalAnchorDisruption,
    /// Position lies in a low-pLDDT (likely disordered) region of the
    /// AlphaFold model.  Our structural priors do not apply; downstream
    /// consumers should rely on sequence-based predictors.
    DisorderedOrLowConfidence,
}

impl MutationRiskClass {
    pub fn as_str(self) -> &'static str {
        match self {
            MutationRiskClass::DeepCoreTrpAnchorRemoval => "deep_core_trp_anchor_removal",
            MutationRiskClass::DeepCoreAromaticAnchorRemoval => "deep_core_aromatic_anchor_removal",
            MutationRiskClass::AromaticAnchorRemoval => "aromatic_anchor_removal",
            MutationRiskClass::BulkyAromaticInsertionAtHighBetw => {
                "bulky_aromatic_insertion_at_high_betw"
            }
            MutationRiskClass::BulkyAromaticInsertionInDeepCore => {
                "bulky_aromatic_insertion_in_deep_core"
            }
            MutationRiskClass::DeepCoreCorePackingDisruption => {
                "deep_core_core_packing_disruption"
            }
            MutationRiskClass::BoundaryLockDisruption => "boundary_lock_disruption",
            MutationRiskClass::GlycineHelicalPackingRestoration => {
                "glycine_helical_packing_restoration"
            }
            MutationRiskClass::GlycineSensitiveContext => "glycine_sensitive_context",
            MutationRiskClass::DeepCoreChargeIntroduction => "deep_core_charge_introduction",
            MutationRiskClass::MidCoreConservativeSwap => "mid_core_conservative_swap",
            MutationRiskClass::GenericCoreDisruption => "generic_core_disruption",
            MutationRiskClass::SurfaceOrPeripheral => "surface_or_peripheral",
            MutationRiskClass::MetalAnchorDisruption => "metal_anchor_disruption",
            MutationRiskClass::DisorderedOrLowConfidence => "disordered_or_low_confidence",
        }
    }
}

/// Full annotation for a single mutation: failure mode + severity + reasons.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct MutationRisk {
    pub class: MutationRiskClass,
    pub tier: RiskTier,
    pub reasons: Vec<&'static str>,
}

/// Compact view of the residue features needed to classify a mutation. All
/// fields come from [`crate::pipeline::per_residue::ResidueRow`] except
/// `betw_pct`, which is the rank-normalised betweenness within the parent
/// protein (∈ [0, 1]). Use [`betweenness_percentile`] to compute it once per
/// protein.
#[derive(Debug, Clone, Copy)]
pub struct ResidueContext {
    pub location_type: LocationType,
    pub wt_aa: u8,
    /// SS label: 0 = coil, 1 = helix, 2 = strand.
    pub ss_label: u8,
    pub betw_pct: f32,
    pub is_core: bool,
    pub is_surface: bool,
    /// AlphaFold per-residue pLDDT (0–100). Used to flag low-confidence
    /// regions as `IdrUncertain`.  NaN-safe: NaN is treated as <unknown>
    /// and falls through to normal classification.
    pub plddt: f32,
    /// Set to true if `compute_metal_anchor_clusters` flagged this residue.
    pub is_metal_anchor: bool,
}

/// A-priori risk tier based on `location_type` alone. Used as the base
/// computation for [`position_risk_tier_full`]; mutation-specific calls go
/// through [`classify_mutation`].
pub fn position_risk_tier(loc: LocationType) -> RiskTier {
    match loc {
        LocationType::DeepCore => RiskTier::VeryHigh,
        LocationType::MidCore => RiskTier::High,
        LocationType::BoundaryLock => RiskTier::High,
        LocationType::Bridge => RiskTier::Moderate,
        LocationType::SurfaceBridge => RiskTier::Moderate,
        LocationType::Other => RiskTier::Low,
    }
}

/// A-priori risk tier including pLDDT and metal-anchor overrides.
///
/// Decision order:
///   1. If pLDDT is finite and < 50 → `IdrUncertain` (defer to sequence-based).
///   2. If `is_metal_anchor` and base tier is Low/Moderate → bumped to High.
///   3. Otherwise return the base `position_risk_tier(loc)`.
///
/// This is the function consumed by the per-residue TSV column
/// `position_risk_tier`. The simpler [`position_risk_tier`] is retained for
/// callers that only have the `LocationType`.
pub fn position_risk_tier_full(
    loc: LocationType,
    plddt: f32,
    is_metal_anchor: bool,
) -> RiskTier {
    if plddt.is_finite() && plddt < 50.0 {
        return RiskTier::IdrUncertain;
    }
    let base = position_risk_tier(loc);
    if is_metal_anchor {
        return match base {
            RiskTier::Low | RiskTier::Moderate => RiskTier::High,
            other => other,
        };
    }
    base
}

/// Classify a (wt → mut) pair given the residue's structural context.
/// Returns the failure mode and severity tier with a list of reasons.
pub fn classify_mutation(ctx: ResidueContext, mut_aa: u8) -> MutationRisk {
    let wt = ctx.wt_aa;
    let mt = mut_aa;
    let loc = ctx.location_type;


    if ctx.plddt.is_finite() && ctx.plddt < 50.0 {
        return MutationRisk {
            class: MutationRiskClass::DisorderedOrLowConfidence,
            tier: RiskTier::IdrUncertain,
            reasons: vec![
                "Position lies in low-pLDDT (likely disordered) region",
                "AlphaFold confidence too low for reliable structural prediction",
                "Defer to sequence-based methods (AlphaMissense, EVE, ESM)",
            ],
        };
    }

    if ctx.is_metal_anchor && matches!(wt, 1 | 6) && !matches!(mt, 1 | 6) {
        return MutationRisk {
            class: MutationRiskClass::MetalAnchorDisruption,
            tier: RiskTier::Extreme,
            reasons: vec![
                "Part of a probable metal-coordination cluster (≥3 C/H/D/E within 8 Å)",
                "C/H → non-(C/H) removes a metal-binding ligand",
                "AlphaFold does not model the metal ion; expect dramatic destabilisation in vivo",
            ],
        };
    }
    if ctx.is_metal_anchor && matches!(wt, 2 | 3) && !matches!(mt, 2 | 3) {
        return MutationRisk {
            class: MutationRiskClass::MetalAnchorDisruption,
            tier: RiskTier::VeryHigh,
            reasons: vec![
                "Part of a probable metal-coordination cluster",
                "D/E → non-acidic loses carboxyl ligand for the metal ion",
            ],
        };
    }

    if wt == AA_G && mt != AA_G {
        if ctx.betw_pct >= 0.75
            && ctx.ss_label == 1
            && (loc == LocationType::DeepCore || loc == LocationType::MidCore)
            && is_small(mt)
        {
            return MutationRisk {
                class: MutationRiskClass::GlycineHelicalPackingRestoration,
                tier: RiskTier::ContextDependent,
                reasons: vec![
                    "Gly at high-betw helical packed-core slot — usually a packing defect",
                    "G → small can restore packing (Tsuboyama median ΔΔG = +0.28 for G→A here)",
                    "Sign-reversed regime — verify with local geometry before flagging as risk",
                ],
            };
        }
        if loc == LocationType::DeepCore || loc == LocationType::MidCore {
            return MutationRisk {
                class: MutationRiskClass::GlycineSensitiveContext,
                tier: RiskTier::Moderate,
                reasons: vec![
                    "Gly substitution at packed location",
                    "Not in the high-betw helical sign-reversal regime",
                ],
            };
        }
        return MutationRisk {
            class: MutationRiskClass::GlycineSensitiveContext,
            tier: RiskTier::Low,
            reasons: vec!["Gly substitution outside the packed core"],
        };
    }

    if is_aromatic(wt) && !is_aromatic(mt) {
        if wt == AA_W && loc == LocationType::DeepCore && (is_small(mt) || is_polar(mt)) {
            return MutationRisk {
                class: MutationRiskClass::DeepCoreTrpAnchorRemoval,
                tier: RiskTier::Extreme,
                reasons: vec![
                    "deep_core position",
                    "Trp acts as a packing/aromatic anchor — removal collapses local packing",
                    "Tsuboyama: ~99 % of W→small/polar in deep_core are strongly destabilising",
                ],
            };
        }
        if loc == LocationType::DeepCore {
            return MutationRisk {
                class: MutationRiskClass::DeepCoreAromaticAnchorRemoval,
                tier: RiskTier::Extreme,
                reasons: vec![
                    "deep_core aromatic anchor (F/Y/W)",
                    "Aromatic → non-aromatic removes a packing anchor",
                    "Tsuboyama: median ΔΔG ≈ −2.5 kcal/mol, ~85-90 % strong-destab rate",
                ],
            };
        }
        if loc == LocationType::MidCore || loc == LocationType::BoundaryLock {
            return MutationRisk {
                class: MutationRiskClass::AromaticAnchorRemoval,
                tier: RiskTier::VeryHigh,
                reasons: vec![
                    "Buried aromatic (F/Y/W) — packing anchor",
                    "Aromatic → non-aromatic, location is mid_core / boundary_lock",
                    "Tsuboyama: removal Cliff δ = −0.45 vs insertion in this regime",
                ],
            };
        }
        return MutationRisk {
            class: MutationRiskClass::AromaticAnchorRemoval,
            tier: RiskTier::Moderate,
            reasons: vec!["Aromatic removal outside the core"],
        };
    }

    if !is_aromatic(wt) && is_aromatic(mt) {
        if loc == LocationType::DeepCore {
            return MutationRisk {
                class: MutationRiskClass::BulkyAromaticInsertionInDeepCore,
                tier: RiskTier::High,
                reasons: vec![
                    "deep_core insertion of a bulky aromatic",
                    "Slot is packed for a non-aromatic side chain — shape clash likely",
                    "Tsuboyama: hydrophob → Y/W in deep_core median ΔΔG ≈ −1.9",
                ],
            };
        }
        if ctx.betw_pct >= 0.75 && (ctx.is_core || loc == LocationType::BoundaryLock) {
            return MutationRisk {
                class: MutationRiskClass::BulkyAromaticInsertionAtHighBetw,
                tier: RiskTier::High,
                reasons: vec![
                    "Bulky aromatic insertion at high-betweenness core slot",
                    "Topology-modulated: Cliff δ = −0.23 vs low-betw inserts",
                ],
            };
        }
        return MutationRisk {
            class: MutationRiskClass::BulkyAromaticInsertionAtHighBetw,
            tier: if ctx.is_core {
                RiskTier::Moderate
            } else {
                RiskTier::Low
            },
            reasons: vec!["Aromatic insertion outside the high-risk regime"],
        };
    }

    if loc == LocationType::DeepCore && is_hydrophobic(wt) && is_charged(mt) {
        return MutationRisk {
            class: MutationRiskClass::DeepCoreChargeIntroduction,
            tier: RiskTier::VeryHigh,
            reasons: vec![
                "deep_core, hydrophobic → charged",
                "Buried charge has no compensating partner — strong destab",
            ],
        };
    }

    if (loc == LocationType::DeepCore || loc == LocationType::MidCore)
        && is_hydrophobic(wt)
        && (is_small(mt) && !is_aromatic(wt))
    {
        let tier = if loc == LocationType::DeepCore {
            RiskTier::VeryHigh
        } else {
            RiskTier::High
        };
        return MutationRisk {
            class: MutationRiskClass::DeepCoreCorePackingDisruption,
            tier,
            reasons: vec![
                "Hydrophobic → small at packed core slot",
                "Tsuboyama: L→A / V→A / I→A in deep_core: Cliff δ −0.40 to −0.54 nat vs des",
                "Removes side-chain volume that the packing depends on",
            ],
        };
    }

    if loc == LocationType::BoundaryLock {
        return MutationRisk {
            class: MutationRiskClass::BoundaryLockDisruption,
            tier: RiskTier::High,
            reasons: vec![
                "boundary_lock: high-betweenness core/surface bottleneck",
                "Tsuboyama: median ΔΔG = −1.03, strong-destab rate ≈ 0.51",
            ],
        };
    }

    if loc == LocationType::MidCore && is_hydrophobic(wt) && is_hydrophobic(mt) && wt != mt {
        return MutationRisk {
            class: MutationRiskClass::MidCoreConservativeSwap,
            tier: RiskTier::Moderate,
            reasons: vec![
                "mid_core hydrophobic-to-hydrophobic swap",
                "Conservative — penalty is typically moderate",
            ],
        };
    }

    if matches!(
        loc,
        LocationType::DeepCore | LocationType::MidCore | LocationType::Bridge
    ) || ctx.is_core
    {
        let tier = match loc {
            LocationType::DeepCore => RiskTier::VeryHigh,
            LocationType::MidCore => RiskTier::High,
            LocationType::Bridge => RiskTier::Moderate,
            _ => RiskTier::Moderate,
        };
        return MutationRisk {
            class: MutationRiskClass::GenericCoreDisruption,
            tier,
            reasons: vec!["Core mutation without a specific chemistry-aware match"],
        };
    }

    MutationRisk {
        class: MutationRiskClass::SurfaceOrPeripheral,
        tier: RiskTier::Low,
        reasons: vec!["Surface or non-core location — baseline risk"],
    }
}

/// Rank-normalise `betweenness` within a slice (one protein, one chain).
/// Returns a value ∈ [0, 1] for each input position, where 0 = lowest betw,
/// 1 = highest. Ties get average rank.
pub fn betweenness_percentile(betweenness: &[f32]) -> Vec<f32> {
    let n = betweenness.len();
    if n <= 1 {
        return vec![0.0; n];
    }
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&a, &b| {
        betweenness[a]
            .partial_cmp(&betweenness[b])
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let mut rank = vec![0.0f32; n];
    let mut i = 0;
    while i < n {
        let mut j = i + 1;
        while j < n && betweenness[idx[j]] == betweenness[idx[i]] {
            j += 1;
        }
        let avg = (i + j - 1) as f32 * 0.5;
        let norm = avg / (n as f32 - 1.0);
        for k in i..j {
            rank[idx[k]] = norm;
        }
        i = j;
    }
    rank
}


const AA_G: u8 = 5;
const AA_W: u8 = 18;

#[inline]
fn is_aromatic(aa: u8) -> bool {
    matches!(aa, 4 | 18 | 19)
}

/// Small / minimal-side-chain set: G, A, S, T, C.
#[inline]
fn is_small(aa: u8) -> bool {
    matches!(aa, 0 | 1 | 5 | 15 | 16)
}

/// Polar uncharged set: S, T, N, Q, Y, H.
#[inline]
fn is_polar(aa: u8) -> bool {
    matches!(aa, 11 | 13 | 15 | 16 | 19 | 6)
}

/// Hydrophobic set used here: A, V, I, L, M, F, W, Y.
#[inline]
fn is_hydrophobic(aa: u8) -> bool {
    matches!(aa, 0 | 4 | 7 | 9 | 10 | 17 | 18 | 19)
}

/// Charged at neutral pH: D, E, K, R.
#[inline]
fn is_charged(aa: u8) -> bool {
    matches!(aa, 2 | 3 | 8 | 14)
}

/// Convenience: convert a one-letter AA code to the canonical u8 index used
/// by `kira-protein-pruner`. Returns `None` for non-canonical letters.
pub fn aa_index(c: char) -> Option<u8> {
    let up = c.to_ascii_uppercase();
    match up {
        'A' => Some(0),
        'C' => Some(1),
        'D' => Some(2),
        'E' => Some(3),
        'F' => Some(4),
        'G' => Some(5),
        'H' => Some(6),
        'I' => Some(7),
        'K' => Some(8),
        'L' => Some(9),
        'M' => Some(10),
        'N' => Some(11),
        'P' => Some(12),
        'Q' => Some(13),
        'R' => Some(14),
        'S' => Some(15),
        'T' => Some(16),
        'V' => Some(17),
        'W' => Some(18),
        'Y' => Some(19),
        _ => None,
    }
}

#[cfg(test)]
#[path = "mutation_risk_tests.rs"]
mod tests;
