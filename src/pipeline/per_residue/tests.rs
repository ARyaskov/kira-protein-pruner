use super::*;

fn alanine(n: usize) -> Protein {
    let mut p = Protein::new();
    p.n_res = n;
    p.aa = vec![0; n];
    p.chain_id = vec![0; n];
    p.ca_x = (0..n).map(|i| i as f32 * 3.8).collect();
    p.ca_y = vec![0.0; n];
    p.ca_z = vec![0.0; n];
    p.n_x = p.ca_x.iter().map(|x| x - 1.0).collect();
    p.n_y = vec![1.0; n];
    p.n_z = vec![0.0; n];
    p.c_x = p.ca_x.iter().map(|x| x + 1.0).collect();
    p.c_y = vec![1.0; n];
    p.c_z = vec![0.0; n];
    p.o_x = p.c_x.clone();
    p.o_y = vec![2.0; n];
    p.o_z = vec![0.0; n];
    p.plddt = Some(vec![90.0; n]);
    p.populate_cb();
    p
}

#[test]
fn rows_match_residue_count() {
    let p = alanine(20);
    let rows = compute("test", &p);
    assert_eq!(rows.len(), 20);
}

#[test]
fn extended_chain_has_zero_long_range_degree() {
    let p = alanine(20);
    let rows = compute("test", &p);
    for r in &rows {
        assert_eq!(
            r.degree_8a, 0,
            "residue {} degree={}",
            r.residue_index, r.degree_8a
        );
    }
}

#[test]
fn alanine_marked_hydrophobic() {
    let p = alanine(10);
    let rows = compute("test", &p);
    for r in &rows {
        assert!(r.is_hydrophobic);
        assert!(!r.is_charged);
    }
}
