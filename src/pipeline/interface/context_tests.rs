use super::*;

fn small_dimer() -> Protein {
    let mut p = Protein::new();
    p.n_res = 6;
    p.aa = vec![0; 6];
    p.chain_id = vec![0, 0, 0, 1, 1, 1];
    p.ca_x = vec![0.0, 3.0, 6.0, 0.0, 3.0, 6.0];
    p.ca_y = vec![0.0, 0.0, 0.0, 4.0, 4.0, 4.0];
    p.ca_z = vec![0.0; 6];
    p.n_x = p.ca_x.clone();
    p.n_y = p.ca_y.clone();
    p.n_z = p.ca_z.clone();
    p.c_x = p.ca_x.clone();
    p.c_y = p.ca_y.clone();
    p.c_z = p.ca_z.clone();
    p.o_x = p.ca_x.clone();
    p.o_y = p.ca_y.clone();
    p.o_z = p.ca_z.clone();
    p.plddt = Some(vec![100.0; 6]);
    p.populate_cb();
    p
}

#[test]
fn single_chain_yields_empty_context() {
    let mut p = small_dimer();
    p.chain_id = vec![0; 6];
    let ctx = InterfaceContext::build(&p, &vec![0; 6], 5.0);
    assert_eq!(ctx.pairs.len(), 0);
    assert_eq!(ctx.n_interface_residues(), 0);
}

#[test]
fn dimer_within_cutoff_yields_pairs() {
    let p = small_dimer();
    let ctx = InterfaceContext::build(&p, &vec![0; 6], 5.0);
    assert!(ctx.pairs.len() >= 3, "expected ≥3 pairs, got {}", ctx.pairs.len());
    assert!(ctx.n_interface_residues() >= 6);
    for &count in &ctx.per_residue_contacts {
        assert!(count >= 1);
    }
}

#[test]
fn dimer_beyond_cutoff_yields_no_pairs() {
    let mut p = small_dimer();
    for k in 3..6 {
        p.ca_y[k] = 100.0;
    }
    let ctx = InterfaceContext::build(&p, &vec![0; 6], 5.0);
    assert_eq!(ctx.pairs.len(), 0);
}

#[test]
fn masked_residue_excluded() {
    let p = small_dimer();
    let mut mask = vec![0u8; 6];
    mask[0] = 1;
    let ctx = InterfaceContext::build(&p, &mask, 5.0);
    for pair in &ctx.pairs {
        assert!(pair.i != 0 && pair.j != 0);
    }
}
