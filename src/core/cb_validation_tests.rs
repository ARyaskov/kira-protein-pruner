//! Validation of the virtual CB against deposited CB atoms.
//!
//! The pipeline's parser keeps only N/CA/C/O, so these tests read the real
//! CB and CA atoms of 1AKI themselves and compare CB − CA displacement
//! vectors, which are independent of the parser's recentring.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use crate::core::protein::{CB_COEF_B, CB_COEF_C, CB_COEF_CROSS, virtual_cb};

type Key = (u8, i32, u8);

/// Real atoms named `name` (four-column PDB spelling), keyed by
/// (chain, resSeq, iCode). Alternate locations other than blank/A are
/// skipped.
fn real_atoms(path: &Path, name: &str) -> HashMap<Key, [f32; 3]> {
    let text = std::fs::read_to_string(path).expect("read PDB");
    let mut out = HashMap::new();
    for line in text.lines() {
        if !line.starts_with("ATOM  ") || line.len() < 54 || &line[12..16] != name {
            continue;
        }
        let alt = line.as_bytes()[16];
        if alt != b' ' && alt != b'A' {
            continue;
        }
        let key = (
            line.as_bytes()[21],
            line[22..26].trim().parse::<i32>().expect("resSeq"),
            line.as_bytes()[26],
        );
        let xyz = [
            line[30..38].trim().parse().expect("x"),
            line[38..46].trim().parse().expect("y"),
            line[46..54].trim().parse().expect("z"),
        ];
        out.insert(key, xyz);
    }
    out
}

fn sub(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn norm(v: [f32; 3]) -> f32 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

/// Per-residue comparison data for 1AKI: (parser index, real CB − CA).
fn lysozyme_pairs() -> (crate::core::Protein, Vec<(usize, [f32; 3])>) {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("1AKI.pdb");
    let (protein, _) = crate::core::load_pdb(&path).expect("load 1AKI");
    let cb = real_atoms(&path, " CB ");
    let ca = real_atoms(&path, " CA ");
    let mut pairs = Vec::new();
    for i in 0..protein.n_res {
        if protein.aa[i] == 5 {
            continue;
        }
        let key: Key = (
            protein.auth_chain(i).as_bytes()[0],
            protein.auth_seq(i),
            protein.ins_code.get(i).copied().unwrap_or(b' '),
        );
        if let (Some(&cb), Some(&ca)) = (cb.get(&key), ca.get(&key)) {
            pairs.push((i, sub(cb, ca)));
        }
    }
    (protein, pairs)
}

/// The virtual CB must land on the deposited CB. 0.25 Å leaves room for the
/// natural spread of real side-chain geometry but not for a wrong angle (the
/// previous constants gave 0.59 Å) and not for the wrong enantiomer (well
/// over 1 Å).
#[test]
fn virtual_cb_matches_deposited_cb_atoms() {
    let (protein, pairs) = lysozyme_pairs();
    assert!(pairs.len() >= 110, "matched only {} residues", pairs.len());

    let mut sum_sq = 0.0f64;
    let mut worst = 0.0f32;
    let mut angle_sum = 0.0f64;
    for &(i, d_real) in &pairs {
        let ca = [protein.ca_x[i], protein.ca_y[i], protein.ca_z[i]];
        let cb = [protein.cb_x[i], protein.cb_y[i], protein.cb_z[i]];
        assert!(
            cb[0].is_finite(),
            "virtual CB missing at {}",
            protein.residue_label(i)
        );
        let d_virtual = sub(cb, ca);
        let err = norm(sub(d_virtual, d_real));
        worst = worst.max(err);
        sum_sq += (err * err) as f64;

        let dn = sub([protein.n_x[i], protein.n_y[i], protein.n_z[i]], ca);
        let cos = (dn[0] * d_virtual[0] + dn[1] * d_virtual[1] + dn[2] * d_virtual[2])
            / (norm(dn) * norm(d_virtual));
        angle_sum += cos.clamp(-1.0, 1.0).acos().to_degrees() as f64;
    }
    let n = pairs.len() as f64;
    let rmsd = (sum_sq / n).sqrt();
    let mean_angle = angle_sum / n;
    assert!(
        rmsd < 0.25,
        "virtual CB RMSD {rmsd:.3} Å (worst {worst:.3})"
    );
    assert!(
        (108.0..113.0).contains(&mean_angle),
        "mean N–CA–CB {mean_angle:.1}°, expected ≈ 110.5°"
    );
}

/// The sign of the cross-product term selects the enantiomer. This pins it:
/// the mirrored construction must be far from the deposited CB, so a future
/// "simplification" that flips the handedness fails loudly.
#[test]
fn virtual_cb_has_l_chirality() {
    let (protein, pairs) = lysozyme_pairs();
    let mut l_sq = 0.0f64;
    let mut d_sq = 0.0f64;
    for &(i, d_real) in &pairs {
        let n = [protein.n_x[i], protein.n_y[i], protein.n_z[i]];
        let ca = [protein.ca_x[i], protein.ca_y[i], protein.ca_z[i]];
        let c = [protein.c_x[i], protein.c_y[i], protein.c_z[i]];

        let l = sub(virtual_cb(n, ca, c), ca);

        // D-enantiomer: identical construction with the cross term negated.
        let b = sub(ca, n);
        let cc = sub(c, ca);
        let a = [
            b[1] * cc[2] - b[2] * cc[1],
            b[2] * cc[0] - b[0] * cc[2],
            b[0] * cc[1] - b[1] * cc[0],
        ];
        let d = [
            -CB_COEF_CROSS * a[0] + CB_COEF_B * b[0] + CB_COEF_C * cc[0],
            -CB_COEF_CROSS * a[1] + CB_COEF_B * b[1] + CB_COEF_C * cc[1],
            -CB_COEF_CROSS * a[2] + CB_COEF_B * b[2] + CB_COEF_C * cc[2],
        ];

        let el = norm(sub(l, d_real));
        let ed = norm(sub(d, d_real));
        l_sq += (el * el) as f64;
        d_sq += (ed * ed) as f64;
    }
    let n = pairs.len() as f64;
    let l_rmsd = (l_sq / n).sqrt();
    let d_rmsd = (d_sq / n).sqrt();
    assert!(l_rmsd < 0.25, "L construction RMSD {l_rmsd:.3}");
    assert!(
        d_rmsd > 1.5,
        "D construction RMSD {d_rmsd:.3} should be far off"
    );
}
