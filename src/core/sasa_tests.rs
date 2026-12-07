use super::*;
use crate::core::Protein;

/// Builds a protein with only CA atoms at the given positions (everything
/// else NaN), so a test can place "atoms" exactly.
fn ca_only(points: &[[f32; 3]]) -> Protein {
    let n = points.len();
    let mut p = Protein::new();
    p.n_res = n;
    p.aa = vec![0; n];
    p.chain_id = vec![0; n];
    p.ca_x = points.iter().map(|q| q[0]).collect();
    p.ca_y = points.iter().map(|q| q[1]).collect();
    p.ca_z = points.iter().map(|q| q[2]).collect();
    for v in [
        &mut p.n_x,
        &mut p.n_y,
        &mut p.n_z,
        &mut p.c_x,
        &mut p.c_y,
        &mut p.c_z,
        &mut p.o_x,
        &mut p.o_y,
        &mut p.o_z,
        &mut p.cb_x,
        &mut p.cb_y,
        &mut p.cb_z,
    ] {
        *v = vec![f32::NAN; n];
    }
    p
}

#[test]
fn isolated_atom_has_full_sphere_area() {
    let p = ca_only(&[[0.0, 0.0, 0.0]]);
    let r = compute(&p, &[0]);
    let expected = 4.0 * std::f32::consts::PI * (1.70 + PROBE_RADIUS).powi(2);
    assert!((r.residue_sasa[0] - expected).abs() < 1e-3);
    assert!((r.relative_sasa[0] - 1.0).abs() < 1e-6);
    assert!((r.total - expected).abs() < 1e-3);
}

/// Two identical spheres at separation d: the buried cap on each has height
/// h = R - d/2, area 2πRh. Check the analytic answer within sampling error.
#[test]
fn two_overlapping_atoms_match_the_spherical_cap_formula() {
    let big_r = 1.70 + PROBE_RADIUS;
    let d = 3.0f32;
    let p = ca_only(&[[0.0, 0.0, 0.0], [d, 0.0, 0.0]]);
    let r = compute(&p, &[0, 0]);
    let full = 4.0 * std::f32::consts::PI * big_r * big_r;
    let cap = 2.0 * std::f32::consts::PI * big_r * (big_r - d / 2.0);
    let expected = full - cap;
    for (i, &sasa) in r.residue_sasa[..2].iter().enumerate() {
        let err = (sasa - expected).abs() / expected;
        assert!(err < 0.03, "atom {i}: {sasa} vs {expected} ({err:.3})");
    }
}

#[test]
fn an_enclosed_atom_has_no_area() {
    // Centre atom surrounded by a dense shell of atoms at every sphere
    // direction, closer than one expanded radius: nothing reaches it.
    let big_r = 1.70 + PROBE_RADIUS;
    let mut pts = vec![[0.0f32; 3]];
    for p in sphere_points() {
        pts.push([p[0] * big_r * 0.9, p[1] * big_r * 0.9, p[2] * big_r * 0.9]);
    }
    let p = ca_only(&pts);
    let mask = vec![0u8; pts.len()];
    let r = compute(&p, &mask);
    assert!(
        r.residue_sasa[0] < 1e-3,
        "enclosed area {}",
        r.residue_sasa[0]
    );
    assert!(r.relative_sasa[0] < 1e-3);
}

#[test]
fn masked_residues_neither_count_nor_shield() {
    let p = ca_only(&[[0.0, 0.0, 0.0], [3.0, 0.0, 0.0]]);
    let r = compute(&p, &[0, 1]);
    let expected = 4.0 * std::f32::consts::PI * (1.70 + PROBE_RADIUS).powi(2);
    assert!((r.residue_sasa[0] - expected).abs() < 1e-3);
    assert_eq!(r.residue_sasa[1], 0.0);
    assert!(r.relative_sasa[1].is_nan());
}

/// On a real protein the relative exposure must track burial: residues
/// with many CA neighbours are less exposed than residues with few.
#[test]
fn relative_exposure_anticorrelates_with_burial_on_lysozyme() {
    let path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("1AKI.pdb");
    let (protein, _) = crate::core::load_pdb(path).expect("load");
    let mask = vec![0u8; protein.n_res];
    let r = compute(&protein, &mask);
    let n10 = crate::core::neighbors::ca_neighbor_counts(&protein, &mask, 10.0, false);

    let (mut core_sum, mut core_n) = (0.0f32, 0usize);
    let (mut surf_sum, mut surf_n) = (0.0f32, 0usize);
    for i in 0..protein.n_res {
        if n10[i] >= 18 {
            core_sum += r.relative_sasa[i];
            core_n += 1;
        } else if n10[i] <= 10 {
            surf_sum += r.relative_sasa[i];
            surf_n += 1;
        }
    }
    assert!(core_n > 5 && surf_n > 5);
    let core = core_sum / core_n as f32;
    let surf = surf_sum / surf_n as f32;
    assert!(
        surf > 2.0 * core,
        "surface residues should be far more exposed: surface {surf:.3} core {core:.3}"
    );
    // Sanity on the absolute scale: a 129-residue globule with backbone+CB
    // atoms only has a few thousand Å² of exposed surface.
    assert!((3000.0..12000.0).contains(&r.total), "total {}", r.total);
}
