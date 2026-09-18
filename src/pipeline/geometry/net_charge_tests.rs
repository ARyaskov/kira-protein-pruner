use super::*;

fn protein_from_aa(aa: Vec<u8>) -> Protein {
    let mut p = Protein::new();
    p.n_res = aa.len();
    p.aa = aa;
    p.chain_id = vec![0; p.n_res];
    let nans = vec![f32::NAN; p.n_res];
    p.ca_x = nans.clone();
    p.ca_y = nans.clone();
    p.ca_z = nans.clone();
    p.n_x = nans.clone();
    p.n_y = nans.clone();
    p.n_z = nans.clone();
    p.c_x = nans.clone();
    p.c_y = nans.clone();
    p.c_z = nans.clone();
    p.o_x = nans.clone();
    p.o_y = nans.clone();
    p.o_z = nans;
    p.plddt = Some(vec![100.0; p.n_res]);
    p
}

#[test]
fn balanced_passes() {
    let mut aa = vec![8; 10];
    aa.extend(vec![2; 10]);
    aa.extend(vec![0; 80]);
    let p = protein_from_aa(aa);
    let r = compute_net_charge(&p, &vec![0; p.n_res], &NetChargeConfig::default());
    assert_eq!(r.net_charge, 0);
    assert!(r.passes_thresholds);
}

#[test]
fn extreme_positive_rejected() {
    let aa = vec![14; 60];
    let p = protein_from_aa(aa);
    let r = compute_net_charge(&p, &vec![0; p.n_res], &NetChargeConfig::default());
    assert_eq!(r.net_charge, 60);
    assert!(!r.passes_thresholds);
    assert!(r.reject_reason.is_some());
}

#[test]
fn mild_charge_passes() {
    let mut aa = vec![14; 5];
    aa.extend(vec![0; 95]);
    let p = protein_from_aa(aa);
    let r = compute_net_charge(&p, &vec![0; p.n_res], &NetChargeConfig::default());
    assert_eq!(r.net_charge, 5);
    assert!(r.passes_thresholds);
}

/// Six histidines are a His-tag: 0.6 of a charge, as the module
/// documents, not zero.
#[test]
fn histidine_carries_a_tenth_of_a_charge() {
    let mut aa = vec![6; 6];
    aa.extend(vec![0; 94]);
    let p = protein_from_aa(aa);
    let r = compute_net_charge(&p, &vec![0; p.n_res], &NetChargeConfig::default());
    assert_eq!(r.histidine_count, 6);
    assert!((r.net_charge_ph7 - 0.6).abs() < 1e-6);
    assert_eq!(r.net_charge, 1);
    assert!(r.passes_thresholds);
}
