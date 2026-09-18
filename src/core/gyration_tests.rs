use super::*;

/// A uniformly filled sphere of radius R has Rg = sqrt(3/5)·R and
/// asphericity 0. Build one on a lattice and check both.
fn sphere(radius: f32, step: f32) -> (Vec<f32>, Vec<f32>, Vec<f32>) {
    let (mut xs, mut ys, mut zs) = (Vec::new(), Vec::new(), Vec::new());
    let k = (radius / step).ceil() as i32;
    for i in -k..=k {
        for j in -k..=k {
            for l in -k..=k {
                let (x, y, z) = (i as f32 * step, j as f32 * step, l as f32 * step);
                if x * x + y * y + z * z <= radius * radius {
                    xs.push(x);
                    ys.push(y);
                    zs.push(z);
                }
            }
        }
    }
    (xs, ys, zs)
}

#[test]
fn radius_of_gyration_matches_the_analytic_sphere() {
    let (xs, ys, zs) = sphere(10.0, 0.5);
    let idx: Vec<usize> = (0..xs.len()).collect();
    let rg = radius_of_gyration(&xs, &ys, &zs, &idx);
    let expected = (3.0f32 / 5.0).sqrt() * 10.0;
    assert!(
        (rg - expected).abs() < 0.2,
        "Rg {rg} vs analytic {expected}"
    );
}

#[test]
fn asphericity_is_zero_for_a_sphere_and_one_for_a_line() {
    let (xs, ys, zs) = sphere(10.0, 0.5);
    let idx: Vec<usize> = (0..xs.len()).collect();
    assert!(
        asphericity(&xs, &ys, &zs, &idx) < 0.01,
        "sphere asphericity {}",
        asphericity(&xs, &ys, &zs, &idx)
    );

    let n = 200;
    let lx: Vec<f32> = (0..n).map(|i| i as f32 * 3.8).collect();
    let zero = vec![0.0f32; n];
    let idx: Vec<usize> = (0..n).collect();
    let a = asphericity(&lx, &zero, &zero, &idx);
    assert!(a > 0.99, "line asphericity {a}");
}

#[test]
fn asphericity_separates_a_rod_from_a_globule() {
    // A 2:1 prolate ellipsoid sits between the two extremes.
    let (xs, ys, zs) = sphere(10.0, 0.5);
    let stretched: Vec<f32> = xs.iter().map(|v| v * 2.0).collect();
    let idx: Vec<usize> = (0..xs.len()).collect();
    let a = asphericity(&stretched, &ys, &zs, &idx);
    assert!((0.1..0.6).contains(&a), "prolate asphericity {a}");
}

#[test]
fn expected_rg_reproduces_the_documented_law() {
    // Lysozyme: 129 residues, measured Rg 13.8 A.
    let e = expected_rg(129);
    assert!((e - 13.9).abs() < 0.2, "expected_rg(129) = {e}");
    assert_eq!(expected_rg(0), 0.0);
    // Monotone in length.
    assert!(expected_rg(100) < expected_rg(200));
}

#[test]
fn degenerate_inputs_do_not_panic() {
    let empty: Vec<usize> = Vec::new();
    assert_eq!(radius_of_gyration(&[], &[], &[], &empty), 0.0);
    assert_eq!(asphericity(&[], &[], &[], &empty), 0.0);
    // Fewer than three points has no meaningful shape.
    let xs = vec![0.0, 1.0];
    let idx = vec![0usize, 1];
    assert_eq!(asphericity(&xs, &xs, &xs, &idx), 0.0);
    // All points coincident: zero trace.
    let xs = vec![1.0f32; 10];
    let idx: Vec<usize> = (0..10).collect();
    assert_eq!(radius_of_gyration(&xs, &xs, &xs, &idx), 0.0);
    assert_eq!(asphericity(&xs, &xs, &xs, &idx), 0.0);
}
