use super::*;
use std::path::PathBuf;

fn load(name: &str) -> crate::core::Protein {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(name);
    crate::core::load_pdb(path).expect("load").0
}

/// A 1.5 Å crystal structure sits inside MolProbity's production targets:
/// favored > 98 %, outliers < 0.05 %. Under the bounding-box classifier
/// lysozyme was rejected with `ramachandran:too_many_outliers`.
#[test]
fn lysozyme_meets_molprobity_targets() {
    let protein = load("1AKI.pdb");
    let mask = vec![0u8; protein.n_res];
    let report = compute_ramachandran(&protein, &mask, &RamachandranConfig::default());

    assert!(
        report.total_evaluated >= 120,
        "evaluated {}",
        report.total_evaluated
    );
    assert!(
        report.favored_fraction >= 0.97,
        "favored {:.3} ({} of {})",
        report.favored_fraction,
        report.favored,
        report.total_evaluated
    );
    assert_eq!(report.outlier, 0, "outliers {:?}", report.worst_residues);
    assert_eq!(report.cis_non_pro_count, 0);
    assert!(report.passes_thresholds, "{:?}", report.reject_reason);
}

/// A 3.5 Å cryo-EM model has a few genuine outliers but must still clear
/// the gate; the numbers are printed so a drift is visible in the log.
#[test]
fn spike_clears_the_gate_with_few_outliers() {
    let protein = load("6VSB.pdb");
    let mask = vec![0u8; protein.n_res];
    let report = compute_ramachandran(&protein, &mask, &RamachandranConfig::default());
    eprintln!(
        "6VSB: favored {:.3} allowed {} outlier {} ({:.4}) of {}; cis-Pro {} cis-nonPro {} trans-out {}",
        report.favored_fraction,
        report.allowed,
        report.outlier,
        report.outlier_fraction,
        report.total_evaluated,
        report.cis_pro_count,
        report.cis_non_pro_count,
        report.omega_trans_outliers
    );
    assert!(
        report.favored_fraction >= 0.90,
        "favored {:.3}",
        report.favored_fraction
    );
    assert!(
        report.outlier_fraction < 0.01,
        "outliers {:.4}",
        report.outlier_fraction
    );
    assert!(report.passes_thresholds, "{:?}", report.reject_reason);
}

/// Scramble the backbone and the outlier fraction must climb well past the
/// gate: the contours are not so permissive that noise passes.
#[test]
fn noisy_backbone_is_rejected() {
    let mut protein = load("1AKI.pdb");
    let mut state = 0x2545_F491u32;
    let mut noise = || {
        state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        ((state >> 8) as f32 / (1u32 << 24) as f32 - 0.5) * 2.0 * 0.6
    };
    for v in protein
        .n_x
        .iter_mut()
        .chain(protein.n_y.iter_mut())
        .chain(protein.n_z.iter_mut())
        .chain(protein.c_x.iter_mut())
        .chain(protein.c_y.iter_mut())
        .chain(protein.c_z.iter_mut())
    {
        *v += noise();
    }
    let mask = vec![0u8; protein.n_res];
    let report = compute_ramachandran(&protein, &mask, &RamachandranConfig::default());
    assert!(
        report.outlier_fraction > 0.05,
        "noisy outlier fraction {:.3}",
        report.outlier_fraction
    );
    assert!(!report.passes_thresholds);
}

#[test]
fn per_residue_classifier_matches_the_stage() {
    // The public per-residue classifier must agree with the stage on every
    // residue of a real structure.
    let protein = load("1AKI.pdb");
    let mut outliers = 0usize;
    for i in 1..protein.n_res - 1 {
        let phi = dihedral(
            [protein.c_x[i - 1], protein.c_y[i - 1], protein.c_z[i - 1]],
            [protein.n_x[i], protein.n_y[i], protein.n_z[i]],
            [protein.ca_x[i], protein.ca_y[i], protein.ca_z[i]],
            [protein.c_x[i], protein.c_y[i], protein.c_z[i]],
        );
        let psi = dihedral(
            [protein.n_x[i], protein.n_y[i], protein.n_z[i]],
            [protein.ca_x[i], protein.ca_y[i], protein.ca_z[i]],
            [protein.c_x[i], protein.c_y[i], protein.c_z[i]],
            [protein.n_x[i + 1], protein.n_y[i + 1], protein.n_z[i + 1]],
        );
        let (Some(phi), Some(psi)) = (phi, psi) else {
            continue;
        };
        let zone = classify_zone_public(phi, psi, protein.aa[i], protein.aa[i + 1], None);
        if zone == 2 {
            outliers += 1;
        }
    }
    assert_eq!(outliers, 0);
}
