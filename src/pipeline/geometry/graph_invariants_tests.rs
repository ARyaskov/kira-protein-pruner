use super::*;
use crate::core::Protein;

fn helix(n: usize) -> Protein {
    let mut p = Protein::new();
    p.n_res = n;
    p.aa = vec![0; n];
    p.chain_id = vec![0; n];
    let r = 2.3f32;
    let twist = 100.0_f32.to_radians();
    let rise = 1.5_f32;
    for i in 0..n {
        let th = i as f32 * twist;
        p.ca_x.push(r * th.cos());
        p.ca_y.push(r * th.sin());
        p.ca_z.push(i as f32 * rise);
    }
    p.n_x = p.ca_x.iter().map(|v| v - 0.5).collect();
    p.n_y = p.ca_y.clone();
    p.n_z = p.ca_z.iter().map(|v| v - 0.5).collect();
    p.c_x = p.ca_x.iter().map(|v| v + 0.5).collect();
    p.c_y = p.ca_y.clone();
    p.c_z = p.ca_z.iter().map(|v| v + 0.5).collect();
    p.o_x = p.c_x.clone();
    p.o_y = p.c_y.iter().map(|v| v + 0.5).collect();
    p.o_z = p.c_z.clone();
    p.plddt = Some(vec![90.0; n]);
    p.populate_cb();
    p
}

#[test]
fn helix_invariants_are_sane() {
    let p = helix(30);
    let r = compute(&p, &GraphInvariantsConfig::default());
    assert_eq!(r.node_count, 30);
    assert!(r.edge_count > 0, "helix has 0 edges?");
    assert!(r.cycle_rank >= 0);
    assert!(r.algebraic_connectivity >= 0.0);
    assert!(r.algebraic_connectivity <= 2.0);
    assert!(r.redundancy_index >= 0.0);
    assert!(r.redundancy_index <= 1.0);
}

#[test]
fn disconnected_has_zero_alg_conn() {
    let mut p = helix(15);
    for x in &mut p.ca_x[7..15] {
        *x += 100.0;
    }
    p.populate_cb();
    let r = compute(&p, &GraphInvariantsConfig::default());
    assert!(r.component_count >= 2);
    assert_eq!(r.algebraic_connectivity, 0.0);
}
