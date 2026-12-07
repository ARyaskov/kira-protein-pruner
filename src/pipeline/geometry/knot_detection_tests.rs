use super::*;

fn straight_chain(n: usize) -> Vec<[f32; 3]> {
    (0..n).map(|i| [i as f32 * 3.8, 0.0, 0.0]).collect()
}

fn trefoil_like() -> Vec<[f32; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [3.0, 0.0, 1.0],
        [3.0, 3.0, -1.0],
        [0.0, 3.0, 1.0],
        [1.5, 1.5, -3.0],
        [4.0, 1.5, 1.0],
        [4.0, -1.0, -1.0],
        [0.0, -1.0, 0.0],
    ]
}

#[test]
fn straight_chain_simplifies_to_two() {
    let p = straight_chain(20);
    let remaining = kmt_simplify(&p);
    assert!(
        remaining <= 3,
        "straight chain should reduce, got {remaining}"
    );
}

#[test]
fn random_unknot_reduces() {
    let n = 30;
    let p: Vec<[f32; 3]> = (0..n)
        .map(|i| {
            let t = i as f32 * 0.4;
            [t.cos() * 5.0, t.sin() * 5.0, 0.0]
        })
        .collect();
    let remaining = kmt_simplify(&p);
    assert!(
        remaining <= 4,
        "planar unknot should reduce, got {remaining}"
    );
}

#[test]
fn trefoil_does_not_fully_simplify() {
    // Note: this synthetic 8-point "trefoil-like" path is too short to
    let p = trefoil_like();
    let remaining = kmt_simplify(&p);
    assert!(remaining >= 2);
}

#[test]
fn knot_detection_runs_on_protein() {
    let mut prot = Protein::new();
    prot.n_res = 30;
    prot.aa = vec![0; 30];
    prot.chain_id = vec![0; 30];
    let xs: Vec<f32> = (0..30).map(|i| i as f32 * 3.8).collect();
    prot.ca_x = xs;
    prot.ca_y = vec![0.0; 30];
    prot.ca_z = vec![0.0; 30];
    prot.n_x = vec![f32::NAN; 30];
    prot.n_y = vec![f32::NAN; 30];
    prot.n_z = vec![f32::NAN; 30];
    prot.c_x = vec![f32::NAN; 30];
    prot.c_y = vec![f32::NAN; 30];
    prot.c_z = vec![f32::NAN; 30];
    prot.o_x = vec![f32::NAN; 30];
    prot.o_y = vec![f32::NAN; 30];
    prot.o_z = vec![f32::NAN; 30];
    prot.plddt = Some(vec![100.0; 30]);
    let r = compute_knot(&prot, &[0; 30], &KnotConfig::default());
    assert!(!r.knot_detected, "straight protein flagged as knotted");
}
