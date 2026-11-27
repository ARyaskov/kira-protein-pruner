use std::path::PathBuf;

use crate::core::load_pdb;
use crate::pipeline::flexible::compute_flexible_stats;
use crate::pipeline::secondary::compute_secondary_stats;
use crate::pipeline::stability::compute_stability_stats;
use crate::pipeline::topology_basic::compute_topology_stats;

fn load_1aki() -> (crate::core::Protein, Vec<u8>) {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("1AKI.pdb");
    let (protein, _stats) = load_pdb(path).expect("load 1AKI");
    let mask = vec![0u8; protein.n_res];
    (protein, mask)
}

#[test]
fn test_flexible_regions_counts() {
    let (protein, mask) = load_1aki();
    let stats = compute_flexible_stats(&protein, mask.as_slice(), 4, 3).expect("flexible");
    assert!(stats.flexible_regions.len() <= protein.n_res);
    let total = stats.linker_like + stats.hinge + stats.disordered_like;
    assert_eq!(stats.flexible_regions.len(), total);
}

#[test]
fn test_stability_score_range() {
    let (protein, mask) = load_1aki();
    let (stage2, _reject) =
        compute_topology_stats(&protein, mask.as_slice(), 1.5, 3.0, 3.0, 3, None).expect("stage2");
    let (stage2_5, _reject) =
        compute_secondary_stats(&protein, mask.as_slice(), 4, 3, 0.6, 1, 6).expect("stage2_5");
    let stability =
        compute_stability_stats(&protein, mask.as_slice(), &stage2, &stage2_5).expect("stability");
    assert!((0.0..=1.0).contains(&stability.stability_score));
}

/// A crystal structure's B column must never be read as pLDDT, and the
/// confidence stage must therefore have nothing to gate on. Lysozyme 1AKI
/// (X-ray, 1.5 Å) used to be rejected with "mean pLDDT 17.6", because the
/// parser copied the displacement parameter straight into `Protein::plddt`.
#[test]
fn crystal_structure_b_factors_never_become_plddt() {
    use crate::core::{BColumnKind, ConfidenceSource, load_structure_with};

    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("1AKI.pdb");
    let (protein, stats) = crate::core::load_structure(&path).expect("load 1AKI");

    assert_eq!(stats.confidence.b_column, BColumnKind::BFactor);
    assert!(
        stats.confidence.experimental_metadata,
        "1AKI states EXPDTA X-RAY DIFFRACTION"
    );
    assert_eq!(stats.confidence.reason, "experimental_metadata");
    assert!(
        protein.plddt.is_none(),
        "an experimental structure has no pLDDT"
    );
    assert!(protein.plddt_slice().is_none());

    // The raw column is still available, and still looks like a B-factor.
    assert_eq!(protein.b_factor.len(), protein.n_res);
    let mean_b: f32 = protein
        .b_factor
        .iter()
        .copied()
        .filter(|v| v.is_finite())
        .sum::<f32>()
        / protein.n_res as f32;
    assert!(
        (5.0..40.0).contains(&mean_b),
        "mean B was {mean_b}, expected a crystallographic range"
    );

    // Forcing the old interpretation reproduces the historical number, so the
    // escape hatch works and the regression is pinned to one flag.
    let (forced, forced_stats) =
        load_structure_with(&path, ConfidenceSource::Plddt).expect("load 1AKI forced");
    assert_eq!(forced_stats.confidence.b_column, BColumnKind::Plddt);
    let plddt = forced.plddt_slice().expect("forced pLDDT");
    let mean: f32 = plddt.iter().copied().sum::<f32>() / plddt.len() as f32;
    assert!((mean - 17.58).abs() < 0.2, "forced mean was {mean}");
}

/// The confidence stage must skip, not reject, when the structure carries no
/// confidence at all. Previously an all-NaN vector divided a zero sum by
/// `max(1)` and produced "mean pLDDT 0.0" -> `confidence:mean_low`.
#[test]
fn absent_confidence_skips_the_stage_instead_of_rejecting() {
    use crate::pipeline::structure_confidence::{
        StructureConfidenceConfig, StructureConfidenceInputs, run_structure_confidence_stage,
    };

    let (protein, mask) = load_1aki();
    assert!(protein.plddt.is_none());
    let cfg = StructureConfidenceConfig {
        enable_stage: true,
        ..StructureConfidenceConfig::default()
    };
    let inputs = StructureConfidenceInputs {
        plddt: None,
        pae: None,
    };
    let report = run_structure_confidence_stage(&protein, &mask, None, None, &inputs, &cfg);

    assert!(report.plddt.is_none(), "no pLDDT report without pLDDT data");
    assert!(report.passes_thresholds);
    assert!(
        report.reject_reasons.is_empty(),
        "{:?}",
        report.reject_reasons
    );
}

/// Author numbering must survive parsing: it is the only key that joins a
/// result back to the input file, to a PyMOL selection or to an annotation
/// table.
#[test]
fn author_numbering_is_preserved() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("1AKI.pdb");
    let (protein, _) = load_pdb(path).expect("load 1AKI");

    assert_eq!(protein.res_seq.len(), protein.n_res);
    assert_eq!(protein.ins_code.len(), protein.n_res);
    // 1AKI is lysozyme, chain A, numbered 1..129 with no gaps.
    assert_eq!(protein.auth_chain(0), "A");
    assert_eq!(protein.auth_seq(0), 1);
    assert_eq!(protein.auth_seq(protein.n_res - 1), 129);
    assert_eq!(protein.residue_label(0), "A:1");
    assert!(protein.ins_code_of(0).is_none());
    for i in 0..protein.n_res - 1 {
        assert!(protein.is_sequential(i), "gap reported at index {i}");
    }
}

/// A numbering gap means the deposition does not model the residues in
/// between. The long CA-CA distance across such a gap must be reported as an
/// unmodelled gap, not as a broken bond, and must not mask the residues on
/// either side. 6VSB (spike trimer) has thirteen such gaps in chain A alone
/// and used to be rejected for "broken bonds" because of them.
#[test]
fn unmodelled_gaps_are_not_broken_bonds() {
    use crate::core::{Backend, Pipeline, Stage0Parse, Stage1BadRegions, Stage1Geometry};
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("6VSB.pdb");
    let inputs = vec![path];
    let pipeline = Pipeline::new(vec![
        Box::new(Stage0Parse::new()),
        Box::new(Stage1Geometry::new(0, Backend::Scalar)),
        Box::new(Stage1BadRegions::new(2, None)),
    ]);
    let (batch, report) = pipeline.run(&inputs).expect("run stages");

    let protein = &batch.items[0].protein;
    let stage1 = report.entries[0].stage1.as_ref().expect("stage1 stats");

    assert!(
        stage1.unmodelled_gaps >= 13,
        "expected the deposition's unmodelled loops to be counted, got {}",
        stage1.unmodelled_gaps
    );
    assert_eq!(
        stage1.long_steps_total,
        stage1.broken_bonds + stage1.unmodelled_gaps
    );
    // With gaps excluded, max_dev must describe real bonds only: no peptide
    // bond deviates from 3.8 A by more than a couple of angstroms.
    assert!(
        stage1.max_dev < 2.0,
        "max_dev {} still includes gap distances",
        stage1.max_dev
    );
    assert!(
        (3.5..4.1).contains(&stage1.mean_dist),
        "mean {}",
        stage1.mean_dist
    );

    // The residues flanking a gap are themselves fine, so they must not be
    // masked. Find one gap and check both sides.
    let gap = (0..protein.n_res - 1)
        .find(|&i| !protein.is_sequential(i) && protein.chain_id[i] == protein.chain_id[i + 1])
        .expect("6VSB has numbering gaps");
    let mask = batch.items[0].mask();
    assert_eq!(
        mask[gap],
        0,
        "residue {} masked by a gap",
        protein.residue_label(gap)
    );
    assert_eq!(mask[gap + 1], 0);
}

/// Chain labels in the report must be the author labels from the file.
/// They used to be the raw internal index cast to `char`, which serialised
/// chain 0 as a NUL byte.
#[test]
fn report_chain_labels_are_author_labels() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("6VSB.pdb");
    let (protein, _) = load_pdb(path).expect("load 6VSB");

    let labels: Vec<String> = (0..protein.n_res)
        .map(|i| protein.auth_chain(i))
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .collect();
    assert_eq!(labels, vec!["A", "B", "C"]);
    for label in &labels {
        assert!(
            label.chars().all(|c| c.is_ascii_graphic()),
            "chain label {label:?} is not printable"
        );
    }
}

/// The Rg gate must judge an assembly by its chains, not by its overall
/// size. The spike trimer 6VSB used to be rejected with `rg:too_large`
/// because the three protomers arranged around a threefold axis give the
/// assembly a larger radius than any single chain has.
#[test]
fn rg_gate_is_per_chain_for_assemblies() {
    use crate::pipeline::structure_topology::{
        StructureTopologyConfig, radius_of_gyration::compute_radius_of_gyration,
    };

    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("6VSB.pdb");
    let (protein, _) = load_pdb(path).expect("load 6VSB");
    let mask = vec![0u8; protein.n_res];
    let cfg = StructureTopologyConfig::default();
    let report = compute_radius_of_gyration(&protein, &mask, &cfg);

    assert_eq!(report.gyration.chains.len(), 3, "spike is a trimer");
    // The assembly is larger than any protomer, and that is reported but not
    // gated.
    for chain in &report.gyration.chains {
        assert!(
            chain.rg < report.gyration.assembly_rg,
            "chain {} Rg {} vs assembly {}",
            chain.chain,
            chain.rg,
            report.gyration.assembly_rg
        );
    }
    assert!((report.ratio - report.gyration.max_chain_ratio).abs() < 1e-6);
    assert!(report.ratio < cfg.rg_max_ratio, "ratio {}", report.ratio);
    assert!(report.passes_thresholds, "{:?}", report.reject_reason);
    // A fusion spike is genuinely elongated, and asphericity says so.
    assert!(
        report.gyration.assembly_asphericity > 0.05,
        "asphericity {}",
        report.gyration.assembly_asphericity
    );
}

/// The scaling law must put a textbook-compact monomer at ratio 1.0. Under
/// the old law (2.0·N^0.333) lysozyme sat at 1.36, two thirds of the way to
/// the reject threshold with nothing wrong with it.
#[test]
fn compact_monomer_sits_at_ratio_one() {
    use crate::pipeline::structure_topology::{
        StructureTopologyConfig, radius_of_gyration::compute_radius_of_gyration,
    };

    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("1AKI.pdb");
    let (protein, _) = load_pdb(path).expect("load 1AKI");
    let mask = vec![0u8; protein.n_res];
    let report = compute_radius_of_gyration(&protein, &mask, &StructureTopologyConfig::default());

    assert!((report.rg - 13.8).abs() < 0.3, "Rg {}", report.rg);
    assert!(
        (report.ratio - 1.0).abs() < 0.10,
        "lysozyme ratio {} should be ~1.0",
        report.ratio
    );
    // A globular protein is close to spherical.
    assert!(
        report.gyration.assembly_asphericity < 0.15,
        "asphericity {}",
        report.gyration.assembly_asphericity
    );
    assert!(report.passes_thresholds);
}

/// Fragment and fold-integrity gates must be per chain. A clean trimer has
/// three runs and three components by construction; that is not
/// fragmentation. 6VSB used to fail both gates for exactly this reason.
#[test]
fn assembly_is_not_fragmented_for_having_chains() {
    use crate::pipeline::structure_topology::{
        StructureTopologyConfig, fold_integrity_graph::compute_fold_integrity,
    };
    use crate::pipeline::topology_basic::compute_topology_stats;

    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("6VSB.pdb");
    let (protein, _) = load_pdb(path).expect("load 6VSB");
    let mask = vec![0u8; protein.n_res];

    let (stats, reason) =
        compute_topology_stats(&protein, &mask, 0.7, 1.8, 3.0, 3, None).expect("topology stats");
    assert_eq!(stats.chain_count, 3);
    assert_eq!(stats.fragment_count, 3, "one run per chain");
    assert_eq!(stats.max_fragments_per_chain, 1);
    assert!((stats.min_chain_intact_fraction - 1.0).abs() < 1e-6);
    // The assembly-wide fraction is still reported and is ~1/3, which is
    // exactly why it must not be gated.
    assert!(stats.largest_fragment_fraction < 0.4);
    assert_ne!(reason.as_deref(), Some("too_many_fragments"));
    assert_ne!(reason.as_deref(), Some("fragment_too_small"));
    assert_ne!(reason.as_deref(), Some("rg_out_of_range"));

    let fold = compute_fold_integrity(&protein, &mask, &StructureTopologyConfig::default());
    assert_eq!(fold.chain_count, 3);
    assert!(
        fold.largest_component_fraction > 0.9,
        "worst chain largest component {}",
        fold.largest_component_fraction
    );
    assert!(fold.passes_thresholds, "{:?}", fold.reject_reason);
}

/// Buried backbone polar atoms of a native structure are mostly satisfied
/// by secondary structure; what is left unsatisfied in a backbone-only
/// analysis is the share capped by side chains and water. Lysozyme used to
/// score 45 "unsatisfied residues" under a distance-and-angle approximation
/// and was rejected; under the Kabsch–Sander network it scores 27 atoms of
/// 124, a fraction of 0.22, and passes.
#[test]
fn native_unsatisfied_polar_fraction_is_moderate() {
    use crate::pipeline::geometry::{GeometryConfig, unsatisfied_polar::compute_unsatisfied_polar};

    let (protein, mask) = load_1aki();
    let cfg = GeometryConfig::default();
    let report = compute_unsatisfied_polar(&protein, &mask, &cfg, None);

    assert!(
        report.buried_polar_atoms > 100,
        "buried atoms {}",
        report.buried_polar_atoms
    );
    assert!(
        (0.10..0.30).contains(&report.unsatisfied_fraction),
        "lysozyme unsatisfied fraction {:.3}",
        report.unsatisfied_fraction
    );
    assert_eq!(
        report.unsatisfied_buried_polar_count,
        report.unsatisfied_nh + report.unsatisfied_co
    );
    assert!(report.passes_thresholds, "{:?}", report.reject_reason);
}

/// The same structure with 0.3 Å of Gaussian noise on every atom loses half
/// its hydrogen bonds; the fraction must rise above the gate.
#[test]
fn perturbed_structure_fails_unsatisfied_polar() {
    use crate::pipeline::geometry::{GeometryConfig, unsatisfied_polar::compute_unsatisfied_polar};

    let (mut protein, mask) = load_1aki();
    // Deterministic LCG noise so the test does not depend on a crate.
    let mut state = 0x9E37_79B9u32;
    let mut noise = || {
        state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        ((state >> 8) as f32 / (1u32 << 24) as f32 - 0.5) * 2.0 * 0.5
    };
    for v in protein
        .ca_x
        .iter_mut()
        .chain(protein.ca_y.iter_mut())
        .chain(protein.ca_z.iter_mut())
        .chain(protein.n_x.iter_mut())
        .chain(protein.n_y.iter_mut())
        .chain(protein.n_z.iter_mut())
        .chain(protein.c_x.iter_mut())
        .chain(protein.c_y.iter_mut())
        .chain(protein.c_z.iter_mut())
        .chain(protein.o_x.iter_mut())
        .chain(protein.o_y.iter_mut())
        .chain(protein.o_z.iter_mut())
    {
        *v += noise();
    }
    let cfg = GeometryConfig::default();
    let report = compute_unsatisfied_polar(&protein, &mask, &cfg, None);
    assert!(
        report.unsatisfied_fraction > cfg.unsatisfied_polar_fraction_max,
        "perturbed fraction {:.3} should exceed {:.2}",
        report.unsatisfied_fraction,
        cfg.unsatisfied_polar_fraction_max
    );
    assert!(!report.passes_thresholds);
}

/// `Protein::slice` must carry every per-residue field, so a stage run on
/// the slice sees exactly what it would see on the masked parent.
#[test]
fn protein_slice_preserves_every_field() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("6VSB.pdb");
    let (protein, _) = load_pdb(path).expect("load 6VSB");
    let (start, len) = (1000usize, 250usize);
    let sub = protein.slice(start, len);

    assert_eq!(sub.n_res, len);
    for k in 0..len {
        let i = start + k;
        assert_eq!(sub.ca_x[k], protein.ca_x[i]);
        assert_eq!(sub.o_z[k], protein.o_z[i]);
        assert_eq!(sub.cb_y[k].to_bits(), protein.cb_y[i].to_bits());
        assert_eq!(sub.aa[k], protein.aa[i]);
        assert_eq!(sub.chain_id[k], protein.chain_id[i]);
        assert_eq!(sub.res_seq[k], protein.res_seq[i]);
        assert_eq!(sub.ins_code[k], protein.ins_code[i]);
        assert_eq!(sub.b_factor[k].to_bits(), protein.b_factor[i].to_bits());
        assert_eq!(sub.auth_chain(k), protein.auth_chain(i));
        assert_eq!(sub.residue_label(k), protein.residue_label(i));
    }
    assert_eq!(sub.plddt.is_some(), protein.plddt.is_some());
    // Out-of-range requests clamp rather than panic.
    assert_eq!(protein.slice(protein.n_res - 3, 100).n_res, 3);
    assert_eq!(protein.slice(protein.n_res + 5, 10).n_res, 0);
}

/// Salvage on a slice must give the same topology numbers as the old
/// full-protein-with-mask path: the contact graph and Rg of a segment do
/// not depend on how the other residues were hidden.
#[test]
fn slice_and_mask_agree_on_segment_topology() {
    use crate::pipeline::topology_basic::compute_topology_stats;

    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("6VSB.pdb");
    let (protein, _) = load_pdb(path).expect("load 6VSB");
    let (start, len) = (400usize, 300usize);

    let mut masked = vec![1u8; protein.n_res];
    for m in &mut masked[start..start + len] {
        *m = 0;
    }
    let (via_mask, _) = compute_topology_stats(&protein, &masked, 0.7, 1.8, 3.0, 3, None).unwrap();

    let sub = protein.slice(start, len);
    let sub_mask = vec![0u8; len];
    let graph = crate::core::contact_graph::build_contact_graph(&sub, &sub_mask, 8.0);
    let (via_slice, _) =
        compute_topology_stats(&sub, &sub_mask, 0.7, 1.8, 3.0, 3, Some(&graph)).unwrap();

    assert!((via_mask.radius_of_gyration - via_slice.radius_of_gyration).abs() < 1e-3);
    assert!((via_mask.contacts_per_residue - via_slice.contacts_per_residue).abs() < 1e-3);
    assert_eq!(via_mask.fragment_count, via_slice.fragment_count);
}

/// The length invariant is checked where proteins are made: a reader's
/// output and every slice satisfy it, and a vector of the wrong length is
/// reported as an error rather than left to panic in a later stage.
#[test]
fn protein_invariant_holds_for_readers_and_slices_and_catches_mismatch() {
    let (protein, _) = load_1aki();
    protein.check_invariants().expect("reader output");
    protein.slice(10, 50).check_invariants().expect("slice");

    let mut broken = protein.clone();
    broken.o_z.pop();
    let err = broken.check_invariants().expect_err("short o_z must fail");
    assert!(err.to_string().contains("o_z"), "{err}");

    let mut bad_chain = protein.clone();
    bad_chain.chain_id[3] = 200;
    assert!(bad_chain.check_invariants().is_err());
}
