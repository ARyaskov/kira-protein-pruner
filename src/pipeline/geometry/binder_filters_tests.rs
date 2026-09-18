use super::*;

fn protein_from_aa(aa: Vec<u8>) -> Protein {
    let mut p = Protein::new();
    p.n_res = aa.len();
    p.chain_id = vec![0; aa.len()];
    p.ca_x = (0..aa.len()).map(|i| i as f32 * 5.0).collect();
    p.ca_y = vec![0.0; aa.len()];
    p.ca_z = vec![0.0; aa.len()];
    p.n_x = p.ca_x.iter().map(|v| v - 1.0).collect();
    p.n_y = vec![1.0; aa.len()];
    p.n_z = vec![0.0; aa.len()];
    p.c_x = p.ca_x.iter().map(|v| v + 1.0).collect();
    p.c_y = vec![1.0; aa.len()];
    p.c_z = vec![0.0; aa.len()];
    p.o_x = p.c_x.clone();
    p.o_y = vec![2.0; aa.len()];
    p.o_z = vec![0.0; aa.len()];
    p.plddt = Some(vec![100.0; aa.len()]);
    p.aa = aa;
    p.populate_cb();
    p
}

#[test]
fn paired_cys_passes() {
    let mut p = protein_from_aa(vec![0; 5]);
    p.aa[1] = 1;
    p.aa[2] = 1;
    let cfg = CysteineConfig::default();
    let r = compute_cysteine_liability(&p, &vec![0; p.n_res], &cfg);
    assert_eq!(r.total_cys, 2);
    assert_eq!(r.free_cys, 0);
    assert!(r.passes_thresholds);
}

#[test]
fn lone_cys_rejected() {
    let mut p = protein_from_aa(vec![0; 5]);
    p.aa[2] = 1;
    let cfg = CysteineConfig::default();
    let r = compute_cysteine_liability(&p, &vec![0; p.n_res], &cfg);
    assert_eq!(r.total_cys, 1);
    assert_eq!(r.free_cys, 1);
    assert!(r.odd_count);
    assert!(!r.passes_thresholds);
}

#[test]
fn no_cys_passes() {
    let p = protein_from_aa(vec![0; 10]);
    let cfg = CysteineConfig::default();
    let r = compute_cysteine_liability(&p, &vec![0; p.n_res], &cfg);
    assert!(r.passes_thresholds);
}

#[test]
fn long_n_terminal_coil_rejects() {
    let p = protein_from_aa(vec![0; 30]);
    let labels = vec![0u8; 30];
    let cfg = TerminalTailConfig {
        max_terminal_tail_length: 10,
        ..Default::default()
    };
    let r = compute_terminal_tails(&p, &vec![0; p.n_res], Some(&labels), &cfg);
    assert!(r.n_term_tail_length >= 10);
    assert!(!r.passes_thresholds);
}

#[test]
fn structured_terminus_passes() {
    let p = protein_from_aa(vec![0; 20]);
    let mut labels = vec![0u8; 20];
    for k in 0..5 {
        labels[k] = 1;
    }
    for k in 15..20 {
        labels[k] = 1;
    }
    let cfg = TerminalTailConfig::default();
    let r = compute_terminal_tails(&p, &vec![0; p.n_res], Some(&labels), &cfg);
    assert_eq!(r.n_term_tail_length, 0);
    assert_eq!(r.c_term_tail_length, 0);
    assert!(r.passes_thresholds);
}

#[test]
fn polyq_low_complexity_window() {
    let p = protein_from_aa(vec![13; 12]);
    let r = compute_aggregation_stretches(
        &p,
        &vec![0; p.n_res],
        &AggregationStretchConfig::default(),
    );
    assert!(r.low_complexity_window_count > 0);
}

#[test]
fn hydrophobic_stretch_detected() {
    let mut aa = vec![0u8; 12];
    for k in 3..9 {
        aa[k] = 9;
    }
    let p = protein_from_aa(aa);
    let r = compute_aggregation_stretches(
        &p,
        &vec![0; p.n_res],
        &AggregationStretchConfig::default(),
    );
    assert!(r.agg_window_count >= 1);
}
