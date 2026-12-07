//! Small geometric primitives shared by the pipeline.
//!
//! The dihedral angle used to live in three copies with three slightly
//! different vector set-ups, and the two that computed φ/ψ returned the
//! angle with the wrong sign: every helix residue of lysozyme came out at
//! (+65°, +45°) instead of (−65°, −45°). The bounding-box Ramachandran
//! classifier of the time hid part of the damage — a right-handed helix read
//! as left-handed still fell in an "allowed" box — and the per-residue TSV
//! carried sign-flipped φ, ψ and ω throughout. There is now one
//! implementation, validated against an independent computation on a real
//! structure.

/// Dihedral angle a–b–c–d in degrees, in the IUPAC convention: looking along
/// b→c, the angle is positive when a→d is rotated clockwise. This is the
/// convention of φ, ψ and ω in the PDB, of MolProbity, and of every
/// Ramachandran plot.
///
/// Returns `None` if any input is NaN or three points are collinear.
#[inline]
pub fn dihedral(a: [f32; 3], b: [f32; 3], c: [f32; 3], d: [f32; 3]) -> Option<f32> {
    if a.iter().chain(&b).chain(&c).chain(&d).any(|v| v.is_nan()) {
        return None;
    }
    // "Praxeolitic" form: project the outer bonds onto the plane normal to
    // the central bond and measure the angle between the projections.
    let b0 = sub(a, b);
    let b1 = sub(c, b);
    let b2 = sub(d, c);
    let len = norm(b1);
    if len < 1e-6 {
        return None;
    }
    let b1 = [b1[0] / len, b1[1] / len, b1[2] / len];
    let v = sub(b0, scale(b1, dot(b0, b1)));
    let w = sub(b2, scale(b1, dot(b2, b1)));
    let x = dot(v, w);
    let y = dot(cross(b1, v), w);
    if x.abs() < 1e-9 && y.abs() < 1e-9 {
        return None;
    }
    Some(y.atan2(x).to_degrees())
}

/// Angle a–b–c in degrees. `None` if any input is NaN or a side is
/// degenerate.
#[inline]
pub fn angle(a: [f32; 3], b: [f32; 3], c: [f32; 3]) -> Option<f32> {
    if a.iter().chain(&b).chain(&c).any(|v| v.is_nan()) {
        return None;
    }
    let u = sub(a, b);
    let v = sub(c, b);
    let nu = norm(u);
    let nv = norm(v);
    if nu < 1e-6 || nv < 1e-6 {
        return None;
    }
    Some((dot(u, v) / (nu * nv)).clamp(-1.0, 1.0).acos().to_degrees())
}

#[inline]
pub fn sub(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
pub fn scale(a: [f32; 3], s: f32) -> [f32; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

#[inline]
pub fn dot(a: [f32; 3], b: [f32; 3]) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
pub fn cross(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
pub fn norm(v: [f32; 3]) -> f32 {
    dot(v, v).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Reference values computed independently (Python, same IUPAC
    /// formula) from the deposited coordinates of 1AKI: residues 6–13 lie
    /// in the first α-helix, 44 and 52 in the β-hairpin.
    #[test]
    fn phi_psi_match_an_independent_computation() {
        let path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("1AKI.pdb");
        let (p, _) = crate::core::load_pdb(path).expect("load");
        let expected: &[(i32, f32, f32)] = &[
            (6, -70.05, -31.16),
            (7, -65.31, -45.49),
            (8, -62.26, -51.97),
            (9, -45.79, -48.91),
            (10, -65.54, -41.48),
            (11, -61.59, -46.55),
            (12, -61.85, -37.87),
            (13, -61.83, -51.09),
            (44, -140.99, 128.35),
            (52, -94.48, 132.90),
        ];
        for &(auth, phi_ref, psi_ref) in expected {
            let i = (0..p.n_res)
                .find(|&i| p.auth_seq(i) == auth)
                .expect("residue");
            let at = |x: &[f32], y: &[f32], z: &[f32], k: usize| [x[k], y[k], z[k]];
            let c_prev = at(&p.c_x, &p.c_y, &p.c_z, i - 1);
            let n = at(&p.n_x, &p.n_y, &p.n_z, i);
            let ca = at(&p.ca_x, &p.ca_y, &p.ca_z, i);
            let c = at(&p.c_x, &p.c_y, &p.c_z, i);
            let n_next = at(&p.n_x, &p.n_y, &p.n_z, i + 1);
            let phi = dihedral(c_prev, n, ca, c).expect("phi");
            let psi = dihedral(n, ca, c, n_next).expect("psi");
            assert!(
                (phi - phi_ref).abs() < 0.05,
                "A{auth}: phi {phi:.2} vs {phi_ref:.2}"
            );
            assert!(
                (psi - psi_ref).abs() < 0.05,
                "A{auth}: psi {psi:.2} vs {psi_ref:.2}"
            );
        }
    }

    #[test]
    fn dihedral_sign_convention() {
        // Right-handed twist: looking down b→c, a→d rotates clockwise.
        let a = [1.0, 0.0, 0.0];
        let b = [0.0, 0.0, 0.0];
        let c = [0.0, 0.0, 1.0];
        let d = [0.0, 1.0, 1.0];
        let t = dihedral(a, b, c, d).unwrap();
        assert!((t.abs() - 90.0).abs() < 1e-3);
        // Mirror the last point and the sign flips.
        let d2 = [0.0, -1.0, 1.0];
        let t2 = dihedral(a, b, c, d2).unwrap();
        assert!((t + t2).abs() < 1e-3);
        // Trans (anti) configuration is 180°.
        let d3 = [-1.0, 0.0, 1.0];
        assert!((dihedral(a, b, c, d3).unwrap().abs() - 180.0).abs() < 1e-3);
        // Degenerate inputs.
        assert!(dihedral(a, b, b, d).is_none());
        assert!(dihedral([f32::NAN; 3], b, c, d).is_none());
    }

    #[test]
    fn angle_basics() {
        assert!((angle([1.0, 0.0, 0.0], [0.0; 3], [0.0, 1.0, 0.0]).unwrap() - 90.0).abs() < 1e-4);
        assert!((angle([1.0, 0.0, 0.0], [0.0; 3], [-1.0, 0.0, 0.0]).unwrap() - 180.0).abs() < 1e-4);
        assert!(angle([0.0; 3], [0.0; 3], [1.0, 0.0, 0.0]).is_none());
    }
}
