use super::*;

fn ctx(loc: LocationType, wt: char, ss: u8, betw_pct: f32, is_core: bool) -> ResidueContext {
    ResidueContext {
        location_type: loc,
        wt_aa: aa_index(wt).unwrap(),
        ss_label: ss,
        betw_pct,
        is_core,
        is_surface: !is_core && !matches!(loc, LocationType::DeepCore | LocationType::MidCore),
        plddt: 90.0,
        is_metal_anchor: false,
    }
}

fn ctx_with(
    loc: LocationType,
    wt: char,
    ss: u8,
    betw_pct: f32,
    is_core: bool,
    plddt: f32,
    is_metal_anchor: bool,
) -> ResidueContext {
    ResidueContext {
        location_type: loc,
        wt_aa: aa_index(wt).unwrap(),
        ss_label: ss,
        betw_pct,
        is_core,
        is_surface: !is_core && !matches!(loc, LocationType::DeepCore | LocationType::MidCore),
        plddt,
        is_metal_anchor,
    }
}

fn classify(loc: LocationType, wt: char, mt: char, ss: u8, betw_pct: f32) -> MutationRisk {
    let is_core = matches!(
        loc,
        LocationType::DeepCore | LocationType::MidCore | LocationType::BoundaryLock
    );
    let c = ctx(loc, wt, ss, betw_pct, is_core);
    classify_mutation(c, aa_index(mt).unwrap())
}

#[test]
fn position_risk_ladder() {
    assert_eq!(
        position_risk_tier(LocationType::DeepCore),
        RiskTier::VeryHigh
    );
    assert_eq!(position_risk_tier(LocationType::MidCore), RiskTier::High);
    assert_eq!(
        position_risk_tier(LocationType::BoundaryLock),
        RiskTier::High
    );
    assert_eq!(position_risk_tier(LocationType::Bridge), RiskTier::Moderate);
    assert_eq!(
        position_risk_tier(LocationType::SurfaceBridge),
        RiskTier::Moderate
    );
    assert_eq!(position_risk_tier(LocationType::Other), RiskTier::Low);
}

#[test]
fn deep_core_trp_to_small_is_extreme() {
    let r = classify(LocationType::DeepCore, 'W', 'A', 0, 0.5);
    assert_eq!(r.class, MutationRiskClass::DeepCoreTrpAnchorRemoval);
    assert_eq!(r.tier, RiskTier::Extreme);
    assert!(r.reasons.iter().any(|s| s.contains("99")));
}

#[test]
fn deep_core_trp_to_polar_is_extreme() {
    let r = classify(LocationType::DeepCore, 'W', 'S', 0, 0.4);
    assert_eq!(r.class, MutationRiskClass::DeepCoreTrpAnchorRemoval);
    assert_eq!(r.tier, RiskTier::Extreme);
}

#[test]
fn deep_core_phe_to_ala_is_extreme_aromatic_anchor() {
    let r = classify(LocationType::DeepCore, 'F', 'A', 0, 0.6);
    assert_eq!(r.class, MutationRiskClass::DeepCoreAromaticAnchorRemoval);
    assert_eq!(r.tier, RiskTier::Extreme);
}

#[test]
fn mid_core_tyr_to_ser_is_very_high() {
    let r = classify(LocationType::MidCore, 'Y', 'S', 0, 0.4);
    assert_eq!(r.class, MutationRiskClass::AromaticAnchorRemoval);
    assert_eq!(r.tier, RiskTier::VeryHigh);
}

#[test]
fn bulky_aromatic_insert_at_high_betw_is_high() {
    let r = classify(LocationType::BoundaryLock, 'V', 'W', 1, 0.92);
    assert_eq!(r.class, MutationRiskClass::BulkyAromaticInsertionAtHighBetw);
    assert_eq!(r.tier, RiskTier::High);
}

#[test]
fn bulky_aromatic_insert_in_deep_core_is_high() {
    let r = classify(LocationType::DeepCore, 'V', 'Y', 0, 0.3);
    assert_eq!(r.class, MutationRiskClass::BulkyAromaticInsertionInDeepCore);
    assert_eq!(r.tier, RiskTier::High);
}

#[test]
fn glycine_in_helical_high_betw_core_is_context_dependent() {
    let r = classify(LocationType::DeepCore, 'G', 'A', 1, 0.95);
    assert_eq!(r.class, MutationRiskClass::GlycineHelicalPackingRestoration);
    assert_eq!(r.tier, RiskTier::ContextDependent);
}

#[test]
fn glycine_in_coil_core_is_just_sensitive() {
    let r = classify(LocationType::DeepCore, 'G', 'A', 0, 0.5);
    assert_eq!(r.class, MutationRiskClass::GlycineSensitiveContext);
    assert_eq!(r.tier, RiskTier::Moderate);
}

#[test]
fn deep_core_leu_to_ala_is_packing_disruption() {
    let r = classify(LocationType::DeepCore, 'L', 'A', 0, 0.5);
    assert_eq!(r.class, MutationRiskClass::DeepCoreCorePackingDisruption);
    assert_eq!(r.tier, RiskTier::VeryHigh);
}

#[test]
fn deep_core_charge_introduction_is_very_high() {
    let r = classify(LocationType::DeepCore, 'L', 'D', 0, 0.3);
    assert_eq!(r.class, MutationRiskClass::DeepCoreChargeIntroduction);
    assert_eq!(r.tier, RiskTier::VeryHigh);
}

#[test]
fn boundary_lock_generic_is_high() {
    let r = classify(LocationType::BoundaryLock, 'L', 'V', 0, 0.5);
    assert_eq!(r.class, MutationRiskClass::BoundaryLockDisruption);
    assert_eq!(r.tier, RiskTier::High);
}

#[test]
fn mid_core_conservative_swap_is_moderate() {
    let r = classify(LocationType::MidCore, 'L', 'V', 0, 0.4);
    assert_eq!(r.class, MutationRiskClass::MidCoreConservativeSwap);
    assert_eq!(r.tier, RiskTier::Moderate);
}

#[test]
fn surface_mutation_is_low() {
    let r = classify(LocationType::Other, 'L', 'A', 0, 0.3);
    assert_eq!(r.class, MutationRiskClass::SurfaceOrPeripheral);
    assert_eq!(r.tier, RiskTier::Low);
}

#[test]
fn betweenness_percentile_monotone() {
    let bw = vec![0.0, 0.5, 0.1, 0.9, 0.3];
    let p = betweenness_percentile(&bw);
    assert!((p[0] - 0.0).abs() < 1e-6);
    assert!((p[3] - 1.0).abs() < 1e-6);
    assert!((p[1] - 0.75).abs() < 1e-6);
    assert!((p[2] - 0.25).abs() < 1e-6);
    assert!((p[4] - 0.5).abs() < 1e-6);
}

#[test]
fn betweenness_percentile_ties_get_average() {
    let bw = vec![0.5, 0.5, 0.5, 0.5];
    let p = betweenness_percentile(&bw);
    for v in p {
        assert!((v - 0.5).abs() < 1e-6, "{}", v);
    }
}

#[test]
fn deep_core_h_to_h_swap_no_volume_change_is_default_disruption() {
    let r = classify(LocationType::DeepCore, 'L', 'M', 0, 0.4);
    assert_eq!(r.class, MutationRiskClass::GenericCoreDisruption);
    assert_eq!(r.tier, RiskTier::VeryHigh);
}

#[test]
fn low_plddt_returns_idr_uncertain() {
    let c = ctx_with(LocationType::DeepCore, 'L', 0, 0.5, true, 35.0, false);
    let r = classify_mutation(c, aa_index('A').unwrap());
    assert_eq!(r.class, MutationRiskClass::DisorderedOrLowConfidence);
    assert_eq!(r.tier, RiskTier::IdrUncertain);
}

#[test]
fn nan_plddt_does_not_trigger_idr() {
    let c = ctx_with(LocationType::DeepCore, 'L', 0, 0.5, true, f32::NAN, false);
    let r = classify_mutation(c, aa_index('A').unwrap());
    assert_eq!(r.class, MutationRiskClass::DeepCoreCorePackingDisruption);
}

#[test]
fn metal_anchor_cys_to_ala_is_extreme() {
    let c = ctx_with(LocationType::Other, 'C', 0, 0.3, false, 90.0, true);
    let r = classify_mutation(c, aa_index('A').unwrap());
    assert_eq!(r.class, MutationRiskClass::MetalAnchorDisruption);
    assert_eq!(r.tier, RiskTier::Extreme);
}

#[test]
fn metal_anchor_his_to_pro_is_extreme() {
    let c = ctx_with(LocationType::Other, 'H', 0, 0.4, false, 95.0, true);
    let r = classify_mutation(c, aa_index('P').unwrap());
    assert_eq!(r.class, MutationRiskClass::MetalAnchorDisruption);
    assert_eq!(r.tier, RiskTier::Extreme);
}

#[test]
fn metal_anchor_asp_to_ala_is_very_high() {
    let c = ctx_with(LocationType::Other, 'D', 0, 0.3, false, 90.0, true);
    let r = classify_mutation(c, aa_index('A').unwrap());
    assert_eq!(r.class, MutationRiskClass::MetalAnchorDisruption);
    assert_eq!(r.tier, RiskTier::VeryHigh);
}

#[test]
fn metal_anchor_conservative_cys_to_his_passes_through() {
    let c = ctx_with(LocationType::Other, 'C', 0, 0.3, false, 90.0, true);
    let r = classify_mutation(c, aa_index('H').unwrap());
    assert_ne!(r.class, MutationRiskClass::MetalAnchorDisruption);
}

#[test]
fn position_tier_full_low_plddt_overrides() {
    assert_eq!(
        position_risk_tier_full(LocationType::DeepCore, 30.0, false),
        RiskTier::IdrUncertain
    );
}

#[test]
fn position_tier_full_metal_anchor_bumps_low_to_high() {
    assert_eq!(
        position_risk_tier_full(LocationType::Other, 90.0, true),
        RiskTier::High
    );
    assert_eq!(
        position_risk_tier_full(LocationType::Bridge, 90.0, true),
        RiskTier::High
    );
    assert_eq!(
        position_risk_tier_full(LocationType::DeepCore, 90.0, true),
        RiskTier::VeryHigh
    );
}

#[test]
fn position_tier_full_passthrough() {
    assert_eq!(
        position_risk_tier_full(LocationType::Other, 90.0, false),
        RiskTier::Low
    );
}

#[test]
fn aa_index_round_trip() {
    for (c, idx) in [('A', 0), ('C', 1), ('G', 5), ('L', 9), ('W', 18), ('Y', 19)] {
        assert_eq!(aa_index(c), Some(idx));
    }
    assert_eq!(aa_index('X'), None);
    assert_eq!(aa_index('1'), None);
}
