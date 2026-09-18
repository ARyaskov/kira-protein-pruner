use crate::core::Protein;
use crate::pipeline::structure_confidence::{
    PAE, StructureConfidenceConfig, StructureConfidenceInputs, run_structure_confidence_stage,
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
fn plddt_passes_high_confidence() {
    let protein = simple_protein(50);
    let mask = vec![0u8; 50];
    let inputs = StructureConfidenceInputs {
        plddt: Some(vec![90.0; 50]),
        pae: None,
    };
    let cfg = StructureConfidenceConfig {
        enable_stage: true,
        core_mean_min: 0.0,
        core_low_fraction_max: 1.0,
        ..StructureConfidenceConfig::default()
    };
    let report = run_structure_confidence_stage(&protein, &mask, None, None, &inputs, &cfg);
    assert!(report.passes_thresholds);
}

#[test]
fn plddt_rejects_low_mean() {
    let protein = simple_protein(30);
    let mask = vec![0u8; 30];
    let inputs = StructureConfidenceInputs {
        plddt: Some(vec![40.0; 30]),
        pae: None,
    };
    let cfg = StructureConfidenceConfig::default();
    let report = run_structure_confidence_stage(&protein, &mask, None, None, &inputs, &cfg);
    assert!(!report.passes_thresholds);
    assert!(
        report
            .reject_reasons
            .iter()
            .any(|r| r.contains("confidence:mean_low"))
    );
}

#[test]
fn pae_rejects_interface() {
    let protein = simple_protein(4);
    let mut chain_id = protein.chain_id.clone();
    chain_id[2] = b'B';
    chain_id[3] = b'B';
    let mut protein = protein;
    protein.chain_id = chain_id;
    let mask = vec![0u8; 4];

    let mut values = vec![0.0f32; 16];
    for i in 0..4 {
        for j in 0..4 {
            if protein.chain_id[i] != protein.chain_id[j] {
                values[i * 4 + j] = 20.0;
            }
        }
    }
    let inputs = StructureConfidenceInputs {
        plddt: Some(vec![90.0; 4]),
        pae: Some(PAE { n: 4, values }),
    };
    let cfg = StructureConfidenceConfig::default();
    let report = run_structure_confidence_stage(&protein, &mask, None, None, &inputs, &cfg);
    assert!(!report.passes_thresholds);
    assert!(
        report
            .reject_reasons
            .iter()
            .any(|r| r.contains("pae:interface_uncertain"))
    );
}
