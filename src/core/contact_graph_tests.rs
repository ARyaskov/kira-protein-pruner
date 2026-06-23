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
