pub mod approx_hbonds;
pub mod backbone_geometry;
pub mod bad_regions;
pub mod binder_filters;
pub mod binder_risk_axes;
pub mod ca_geometry;
pub mod cb_clashes;
pub mod graph_invariants;
pub mod knot_detection;
pub mod net_charge;
pub mod packing_density;
pub mod rama_tables;
pub mod ramachandran;
pub mod sap_score;
pub mod stage_filters;
pub mod steric_clashes;
pub mod topo_fragility;
pub mod unsatisfied_polar;

use serde::Serialize;

use crate::core::Protein;

#[derive(Debug, Clone, Serialize, serde::Deserialize)]
#[serde(default)]
pub struct GeometryConfig {
    pub enable_steric_clashes: bool,
    pub enable_backbone_geometry: bool,
    pub enable_packing_density: bool,
    pub enable_unsatisfied_polar: bool,
    pub enable_approx_hbonds: bool,
    /// CB-CB clash detection — backbone-only proxy for side-chain clashes,
    /// based on the virtual Cβ pseudo-atom (see `Protein::populate_cb`).
    pub enable_cb_clashes: bool,
    /// If `Some(threshold)`, residues with `pLDDT < threshold` are masked out
    /// of geometry checks. This prevents disordered tails / low-confidence
    /// loops from triggering false-positive rejects (a known AF behaviour:
    /// disordered regions look broken under any rigid geometric test).
    ///
    /// Recommended values: `Some(50.0)` (AF "unconfident" cutoff) to skip
    /// junk regions, or `None` to disable.
    pub mask_low_plddt_below: Option<f32>,
    /// Sequence-level net-charge and pI proxy filter.
    pub net_charge: net_charge::NetChargeConfig,
    /// CA-trace knot detection via the Koniaris–Muthukumar algorithm.
    /// AlphaFold/RFdiffusion occasionally generate non-trivial entanglements.
    pub knot: knot_detection::KnotConfig,
    /// Spatial Aggregation Propensity (SAP) — Lauer 2012.
    /// Catches large exposed hydrophobic surfaces that drive aggregation.
    pub sap: sap_score::SapConfig,
    /// Binder-design specific filters: Cys, terminal tails, buried charges,
    /// aggregation-prone stretches, terminal SS.
    pub binder: binder_filters::BinderFiltersConfig,
    /// Binder-design risk axes: loose core, per-domain compactness, local
    /// strain composite, pLDDT/REU conflict.
    pub binder_risk: binder_risk_axes::BinderRiskAxesConfig,
    /// Topological fragility under Gaussian coordinate noise.
    /// Opt-in (slow): expensive analogue of persistent-homology fragility.
    pub topo_fragility: topo_fragility::TopoFragilityConfig,
    /// Whole-protein graph invariants (cycle rank, k-core, algebraic
    /// connectivity, redundancy index).
    pub graph_invariants: graph_invariants::GraphInvariantsConfig,
    pub ramachandran: ramachandran::RamachandranConfig,
    pub vdw_scale: f32,
    pub clash_tolerance: f32,
    pub severe_clash_tolerance: f32,
    pub max_clashes: usize,
    pub max_severe_clashes: usize,
    /// Maximum allowed inter-chain (cross-chain) clashes.
    /// Inter-chain clashes are scored separately because for multimer assemblies
    /// (AlphaFold-Multimer, RFdiffusion oligomers, Rosetta docking) they are
    /// the dominant artefact mode and need a tighter threshold than intra-chain.
    pub max_inter_chain_clashes: usize,
    pub backbone_outlier_fraction_max: f32,
    pub packing_void_fraction_max: f32,
    /// Optional absolute cap on unsatisfied buried backbone polar atoms.
    /// `None` by default: the count grows with protein size, so a fixed cap
    /// is a length filter in disguise. The old default of 30 sat just above
    /// lysozyme's 27 and far below the spike trimer's 805.
    pub unsatisfied_polar_max: Option<usize>,
    /// Cap on `unsatisfied / buried polar atoms`. The absolute count scales
    /// with protein size; the fraction does not, so this is the gate that
    /// carries over from a 129-residue monomer to a 2 900-residue trimer.
    pub unsatisfied_polar_fraction_max: f32,
    pub min_hbonds: usize,
}

impl Default for GeometryConfig {
    fn default() -> Self {
        Self {
            enable_steric_clashes: true,
            enable_backbone_geometry: true,
            enable_packing_density: true,
            enable_unsatisfied_polar: true,
            enable_approx_hbonds: true,
            enable_cb_clashes: true,
            mask_low_plddt_below: None,
            net_charge: net_charge::NetChargeConfig::default(),
            knot: knot_detection::KnotConfig::default(),
            sap: sap_score::SapConfig::default(),
            binder: binder_filters::BinderFiltersConfig::default(),
            binder_risk: binder_risk_axes::BinderRiskAxesConfig::default(),
            topo_fragility: topo_fragility::TopoFragilityConfig::default(),
            graph_invariants: graph_invariants::GraphInvariantsConfig::default(),
            ramachandran: ramachandran::RamachandranConfig::default(),
            vdw_scale: 1.0,
            clash_tolerance: 0.4,
            severe_clash_tolerance: 0.7,
            max_clashes: 25,
            max_severe_clashes: 5,
            max_inter_chain_clashes: 0,
            backbone_outlier_fraction_max: 0.05,
            packing_void_fraction_max: 0.30,
            unsatisfied_polar_max: None,
            // Calibration on this repository's structures (backbone-only
            // network, so side-chain and water partners are invisible):
            //   1AKI lysozyme, X-ray 1.5 Å ........ 0.218
            //   6VSB spike trimer, cryo-EM 3.5 Å ... 0.293
            //   1AKI with 0.3 Å Gaussian noise ..... 0.419
            // 0.35 sits between the natives and the perturbed model. Two
            // native points is a thin base; redo this on a larger native set.
            unsatisfied_polar_fraction_max: 0.35,
            min_hbonds: 5,
        }
    }
}

#[derive(Debug, Serialize, Clone, Default)]
pub struct GeometryReport {
    pub steric_clashes: Option<steric_clashes::StericClashReport>,
    pub backbone_geometry: Option<backbone_geometry::BackboneGeometryReport>,
    pub packing_density: Option<packing_density::PackingDensityReport>,
    pub unsatisfied_polar: Option<unsatisfied_polar::UnsatisfiedPolarReport>,
    pub approx_hbonds: Option<approx_hbonds::ApproxHbondReport>,
    /// CB-CB clash report (virtual Cβ proxy for side-chain clashes).
    pub cb_clashes: Option<cb_clashes::CbClashReport>,
    /// Net-charge / pI proxy report.
    pub net_charge: Option<net_charge::NetChargeReport>,
    /// Knot-detection report (KMT). When `knot_detected` is true, the
    /// CA-trace failed to simplify to a trivial polyline — almost always
    /// a model artefact for design pipelines.
    pub knot: Option<knot_detection::KnotReport>,
    /// Spatial Aggregation Propensity (SAP, Lauer 2012).
    pub sap: Option<sap_score::SapScoreReport>,
    /// Binder-design specific filters (Cys liability, terminal tails,
    /// buried charges, aggregation stretches, terminal SS).
    pub binder: Option<binder_filters::BinderFiltersReport>,
    /// Binder-design risk axes (loose core, per-domain compactness, local
    /// strain composite, pLDDT/REU conflict).
    pub binder_risk: Option<binder_risk_axes::BinderRiskAxesReport>,
    /// Topological fragility under Gaussian noise (per-σ Jaccard distances).
    pub topo_fragility: Option<topo_fragility::TopoFragilityReport>,
    /// Whole-protein graph invariants for discovery-level analyses.
    pub graph_invariants: Option<graph_invariants::GraphInvariantsReport>,
    /// Ramachandran φ/ψ + ω peptide-planarity analysis.
    /// Highest-signal post-AlphaFold/Rosetta filter; see `ramachandran` module.
    pub ramachandran: Option<ramachandran::RamachandranReport>,
    /// Number of residues additionally masked out by the pLDDT filter (i.e.
    /// pLDDT below `mask_low_plddt_below`). 0 when the filter is disabled.
    pub plddt_masked_residues: usize,
    pub passes_thresholds: bool,
    pub reject_reasons: Vec<String>,
}

/// Builds an effective per-residue mask that combines the supplied `mask`
/// (typically the bad-regions mask from stage 1.5) with optional pLDDT-based
/// masking. Residues with pLDDT below `cfg.mask_low_plddt_below` are added to
/// the mask. Returns `(effective_mask, plddt_masked_count)`.
pub(crate) fn build_effective_mask(
    protein: &Protein,
    mask: &[u8],
    cfg: &GeometryConfig,
) -> (Vec<u8>, usize) {
    let n = protein.n_res;
    let mut out = if mask.len() == n {
        mask.to_vec()
    } else {
        vec![0u8; n]
    };
    let mut added = 0usize;
    if let Some(threshold) = cfg.mask_low_plddt_below {
        // Only a genuine pLDDT may mask residues; a crystallographic
        // B-factor must never silence geometry checks.
        if let Some(plddt) = protein.plddt_slice() {
            for i in 0..n {
                if out[i] != 0 {
                    continue;
                }
                let v = plddt[i];
                if v.is_finite() && v < threshold {
                    out[i] = 1;
                    added += 1;
                }
            }
        }
    }
    (out, added)
}

/// Runs every enabled geometry filter on one structure.
pub fn run_geometry_stage(protein: &Protein, mask: &[u8], cfg: &GeometryConfig) -> GeometryReport {
    run_geometry_stage_inner(protein, mask, cfg, false)
}

/// As [`run_geometry_stage`], printing a per-filter timing line to stderr
/// when `KIRA_PROTEIN_PRUNER_STATS` is set. Only the top-level stage asks
/// for this; salvage runs the same filters on every candidate and would
/// otherwise print one line per filter per candidate.
pub fn run_geometry_stage_timed(
    protein: &Protein,
    mask: &[u8],
    cfg: &GeometryConfig,
) -> GeometryReport {
    run_geometry_stage_inner(protein, mask, cfg, stats_enabled())
}

fn run_geometry_stage_inner(
    protein: &Protein,
    mask: &[u8],
    cfg: &GeometryConfig,
    timed: bool,
) -> GeometryReport {
    let mut report = GeometryReport::default();
    let mut passes = true;
    let mut reject_reasons = Vec::new();

    let (effective_mask_owned, plddt_masked) = build_effective_mask(protein, mask, cfg);
    let mask: &[u8] = &effective_mask_owned;
    report.plddt_masked_residues = plddt_masked;

    // One H-bond network serves both the bond-count filter and the
    // unsatisfied-polar filter.
    let hbond_network = if cfg.enable_approx_hbonds || cfg.enable_unsatisfied_polar {
        let _t = FilterTimer::new(timed, "hbonds");
        let (bonds, hbond_report) = approx_hbonds::compute_hbond_network(protein, mask, cfg);
        if cfg.enable_approx_hbonds {
            if let Some(reason) = &hbond_report.reject_reason {
                passes = false;
                reject_reasons.push(reason.clone());
            }
            report.approx_hbonds = Some(hbond_report);
        }
        Some(bonds)
    } else {
        None
    };

    if cfg.enable_steric_clashes {
        let _t = FilterTimer::new(timed, "steric_clashes");
        let clashes = steric_clashes::compute_steric_clashes(protein, mask, cfg);
        if let Some(reason) = &clashes.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.steric_clashes = Some(clashes);
    }

    if cfg.enable_backbone_geometry {
        let _t = FilterTimer::new(timed, "backbone_geometry");
        let backbone = backbone_geometry::compute_backbone_geometry(protein, mask, cfg);
        if let Some(reason) = &backbone.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.backbone_geometry = Some(backbone);
    }

    if cfg.enable_packing_density {
        let _t = FilterTimer::new(timed, "packing_density");
        let packing = packing_density::compute_packing_density(protein, mask, cfg);
        if let Some(reason) = &packing.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.packing_density = Some(packing);
    }

    if cfg.enable_unsatisfied_polar {
        let _t = FilterTimer::new(timed, "unsatisfied_polar");
        let unsat = unsatisfied_polar::compute_unsatisfied_polar(
            protein,
            mask,
            cfg,
            hbond_network.as_ref(),
        );
        if let Some(reason) = &unsat.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.unsatisfied_polar = Some(unsat);
    }

    if cfg.enable_cb_clashes {
        let _t = FilterTimer::new(timed, "cb_clashes");
        let cb = cb_clashes::compute_cb_clashes(protein, mask, cfg);
        if let Some(reason) = &cb.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.cb_clashes = Some(cb);
    }

    if cfg.net_charge.enable {
        let _t = FilterTimer::new(timed, "net_charge");
        let nc = net_charge::compute_net_charge(protein, mask, &cfg.net_charge);
        if let Some(reason) = &nc.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.net_charge = Some(nc);
    }

    if cfg.knot.enable {
        let _t = FilterTimer::new(timed, "knot");
        let k = knot_detection::compute_knot(protein, mask, &cfg.knot);
        if let Some(reason) = &k.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.knot = Some(k);
    }

    if cfg.sap.enable {
        let _t = FilterTimer::new(timed, "sap");
        let s = sap_score::compute_sap_score(protein, mask, &cfg.sap);
        if let Some(reason) = &s.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.sap = Some(s);
    }

    if cfg.binder.enable {
        let _t = FilterTimer::new(timed, "binder");
        let binder_report = binder_filters::run_binder_filters(protein, mask, None, &cfg.binder);
        if !binder_report.passes_thresholds {
            passes = false;
            reject_reasons.extend(binder_report.reject_reasons.iter().cloned());
        }
        report.binder = Some(binder_report);
    }

    if cfg.topo_fragility.enable {
        let _t = FilterTimer::new(timed, "topo_fragility");
        let tf = topo_fragility::compute_topo_fragility(protein, &cfg.topo_fragility);
        if let Some(reason) = &tf.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.topo_fragility = Some(tf);
    }

    if cfg.graph_invariants.enable {
        let _t = FilterTimer::new(timed, "graph_invariants");
        let gi = graph_invariants::compute(protein, &cfg.graph_invariants);
        report.graph_invariants = Some(gi);
    }

    if cfg.binder_risk.enable {
        let _t = FilterTimer::new(timed, "binder_risk");
        let risk_report = binder_risk_axes::run_binder_risk_axes(
            protein,
            mask,
            None,
            None,
            None,
            None,
            &cfg.binder_risk,
        );
        if !risk_report.passes_thresholds {
            passes = false;
            reject_reasons.extend(risk_report.reject_reasons.iter().cloned());
        }
        report.binder_risk = Some(risk_report);
    }

    if cfg.ramachandran.enable {
        let _t = FilterTimer::new(timed, "ramachandran");
        let rama = ramachandran::compute_ramachandran(protein, mask, &cfg.ramachandran);
        if let Some(reason) = &rama.reject_reason {
            passes = false;
            reject_reasons.push(reason.clone());
        }
        report.ramachandran = Some(rama);
    }

    report.passes_thresholds = passes;
    report.reject_reasons = reject_reasons;
    report
}

fn stats_enabled() -> bool {
    crate::core::stats::enabled()
}

/// Prints `  geometry/<name>: <ms>` to stderr when dropped, if armed.
struct FilterTimer {
    name: &'static str,
    start: Option<std::time::Instant>,
}

impl FilterTimer {
    fn new(armed: bool, name: &'static str) -> Self {
        Self {
            name,
            start: armed.then(std::time::Instant::now),
        }
    }
}

impl Drop for FilterTimer {
    fn drop(&mut self) {
        if let Some(start) = self.start {
            eprintln!(
                "  geometry/{}: {:.3} ms",
                self.name,
                start.elapsed().as_secs_f64() * 1000.0
            );
        }
    }
}

#[cfg(test)]
mod tests;
