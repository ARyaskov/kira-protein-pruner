use crate::core::Protein;
use crate::pipeline::generative_output_sanity::{
    DesignConstraints, GenerativeSanityConfig, run_generative_output_sanity,
};

fn simple_protein(n: usize) -> Protein {
    let mut protein = Protein::new();
    protein.n_res = n;
    for i in 0..n {
        protein.ca_x.push(i as f32 * 3.8);
        protein.ca_y.push(0.0);
        protein.ca_z.push(0.0);
        protein.n_x.push(i as f32 * 3.8);
        protein.n_y.push(0.0);
        protein.n_z.push(0.0);
        protein.c_x.push(i as f32 * 3.8);
        protein.c_y.push(0.0);
        protein.c_z.push(0.0);
        protein.o_x.push(i as f32 * 3.8);
        protein.o_y.push(0.0);
        protein.o_z.push(0.0);
        protein.aa.push(0);
        protein.chain_id.push(b'A');
        protein.b_factor.push(90.0);
    }
    protein.plddt = Some(protein.b_factor.clone());
    protein
}

#[test]
fn generative_sanity_passes_clean() {
    let protein = simple_protein(30);
    let mask = vec![1u8; 30];
    let cfg = GenerativeSanityConfig {
        enable_stage: true,
        max_clashes: 1_000_000,
        max_severe_clashes: 100_000,
        max_hydrophobic_patch: 1000,
        max_hydrophobic_fraction: 1.0,
        ..GenerativeSanityConfig::default()
    };
    let report = run_generative_output_sanity(&protein, &mask, None, None, &cfg);
    assert!(report.passes_thresholds);
}

#[test]
fn generative_sanity_length_mismatch() {
    let protein = simple_protein(10);
    let mask = vec![0u8; 10];
    let constraints = DesignConstraints {
        expected_min_len: Some(20),
        ..DesignConstraints::default()
    };
    let cfg = GenerativeSanityConfig {
        enable_stage: true,
        ..GenerativeSanityConfig::default()
    };
    let report = run_generative_output_sanity(&protein, &mask, Some(&constraints), None, &cfg);
    assert!(!report.passes_thresholds);
    assert!(
        report
            .reject_reasons
            .iter()
            .any(|r| r.contains("gen_sanity:length_mismatch"))
    );
}
