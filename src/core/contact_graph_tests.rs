use super::*;

#[test]
fn roundtrip_vec_vec() {
    let adj: Vec<Vec<usize>> = vec![vec![1, 2], vec![0, 3], vec![0], vec![1]];
    let csr = ContactGraph::from_vec_vec(&adj);
    assert_eq!(csr.n_res(), 4);
    assert_eq!(csr.edge_count(), 6);
    assert_eq!(csr.neighbors(0).collect::<Vec<_>>(), vec![1, 2]);
    assert_eq!(csr.neighbors(1).collect::<Vec<_>>(), vec![0, 3]);
    assert_eq!(csr.neighbors(2).collect::<Vec<_>>(), vec![0]);
    assert_eq!(csr.neighbors(3).collect::<Vec<_>>(), vec![1]);
    let back = csr.to_vec_vec();
    assert_eq!(back, adj);
}

#[test]
fn empty_graph() {
    let csr = ContactGraph::from_vec_vec(&[]);
    assert_eq!(csr.n_res(), 0);
    assert_eq!(csr.edge_count(), 0);
    assert!(csr.neighbors(0).next().is_none());
}

/// The half-shell builder must produce exactly the brute-force graph, rows
/// sorted, for both chain modes and with masked residues.
#[test]
fn builder_matches_brute_force_on_spike() {
    let path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("6VSB.pdb");
    let (protein, _) = crate::core::load_pdb(&path).expect("load 6VSB");
    let mut mask = vec![0u8; protein.n_res];
    for i in (0..protein.n_res).step_by(89) {
        mask[i] = 1;
    }
    for same_chain in [true, false] {
        let graph = build_contact_graph_with_chains(&protein, &mask, 8.0, same_chain);
        assert_eq!(graph.n_res(), protein.n_res);
        for i in 0..protein.n_res {
            let expected: Vec<usize> = (0..protein.n_res)
                .filter(|&j| j != i && mask[i] == 0 && mask[j] == 0)
                .filter(|&j| !same_chain || protein.chain_id[j] == protein.chain_id[i])
                .filter(|&j| {
                    let dx = protein.ca_x[j] - protein.ca_x[i];
                    let dy = protein.ca_y[j] - protein.ca_y[i];
                    let dz = protein.ca_z[j] - protein.ca_z[i];
                    dx * dx + dy * dy + dz * dz < 64.0
                })
                .collect();
            let got: Vec<usize> = graph.neighbors(i).collect();
            assert_eq!(got, expected, "residue {i} same_chain={same_chain}");
        }
    }
}

#[test]
fn from_edges_sorts_rows_and_keeps_both_directions() {
    let g = ContactGraph::from_edges(5, &[[3, 1], [0, 4], [1, 0], [4, 1]]);
    assert_eq!(g.neighbors(0).collect::<Vec<_>>(), vec![1, 4]);
    assert_eq!(g.neighbors(1).collect::<Vec<_>>(), vec![0, 3, 4]);
    assert_eq!(g.neighbors(2).count(), 0);
    assert_eq!(g.degree(4), 2);
    assert_eq!(g.edge_count(), 8);
    assert_eq!(g, ContactGraph::from_vec_vec(&g.to_vec_vec()));
}
