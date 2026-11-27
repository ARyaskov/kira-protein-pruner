#![cfg(feature = "cli")]

use std::path::Path;
use std::process::{Command, Output};

use serde_json::Value;

const STRUCTURE: &str = concat!(
    "data_test\nloop_\n",
    "_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n",
    "_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n",
    "_atom_site.label_entity_id\n_atom_site.label_seq_id\n_atom_site.auth_asym_id\n",
    "_atom_site.auth_seq_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n",
    "_atom_site.B_iso_or_equiv\n_atom_site.pdbx_PDB_model_num\n",
    "ATOM 1 C CA ALA A 1 1 A 1 10 0 0 70 1\n",
    "ATOM 2 C CA GLY B 2 1 B 1 20 0 0 80 1\n",
    "#\n",
);

fn run(input: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-protein-pruner"))
        .args(["run", "--confidence-source", "b-factor", "-i"])
        .arg(input)
        .args(args)
        .env_remove("KIRA_PROTEIN_PRUNER_STATS")
        .output()
        .unwrap()
}

fn confidence(output: Output) -> Value {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let json: Value = serde_json::from_slice(&output.stdout).unwrap();
    json["entries"][0]["stage2_confidence"]["confidence"].clone()
}

#[test]
fn alpha_fold_db_wrapper_is_read_and_invalid_sidecars_fail() {
    let tmp = tempfile::tempdir().unwrap();
    let structure = tmp.path().join("test.cif");
    let pae = tmp.path().join("pae.json");
    std::fs::write(&structure, STRUCTURE).unwrap();
    std::fs::write(
        &pae,
        r#"[{"predicted_aligned_error":[[0,3],[5,0]],"max_predicted_aligned_error":31.75}]"#,
    )
    .unwrap();
    let args = ["--pae-json", pae.to_str().unwrap()];
    let report = confidence(run(&structure, &args));
    assert_eq!(report["pae"]["mean_pae_interface"], 4.0);

    std::fs::write(&pae, r#"{"unexpected":[[0,3],[5,0]]}"#).unwrap();
    let failed = run(&structure, &args);
    assert!(!failed.status.success());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("unsupported PAE JSON"));
}

#[test]
fn alpha_fold_three_uses_atom_order_and_projects_token_pae() {
    let tmp = tempfile::tempdir().unwrap();
    let structure = tmp.path().join("test.cif");
    let sidecar = tmp.path().join("confidences.json");
    let tsv = tmp.path().join("residues.tsv");
    std::fs::write(&structure, STRUCTURE).unwrap();
    std::fs::write(
        &sidecar,
        r#"{
        "atom_chain_ids":["A","B"],"atom_plddts":[70,80],
        "token_chain_ids":["X","B","A"],"token_res_ids":[1,1,1],
        "pae":[[0,29,28],[25,0,5],[26,3,0]]
    }"#,
    )
    .unwrap();
    let report = confidence(run(
        &structure,
        &[
            "--confidence-json",
            sidecar.to_str().unwrap(),
            "--pae-json",
            sidecar.to_str().unwrap(),
            "--per-residue-tsv",
            tsv.to_str().unwrap(),
        ],
    ));
    assert_eq!(report["pae"]["mean_pae_interface"], 4.0);
    assert_eq!(report["plddt"]["mean_plddt"], 75.0);
    let tsv = std::fs::read_to_string(tsv).unwrap();
    let mut rows = tsv.lines();
    let column = rows
        .next()
        .unwrap()
        .split('\t')
        .position(|label| label == "plddt")
        .unwrap();
    let plddt: Vec<f32> = rows
        .map(|row| row.split('\t').nth(column).unwrap().parse().unwrap())
        .collect();
    assert_eq!(plddt, [70.0, 80.0]);
}

#[test]
fn modelcif_metrics_are_mapped_by_label_and_model() {
    let tmp = tempfile::tempdir().unwrap();
    let structure = tmp.path().join("test.cif");
    let metrics = tmp.path().join("metrics.cif");
    std::fs::write(&structure, STRUCTURE).unwrap();
    std::fs::write(&metrics, concat!(
        "data_metrics\nloop_\n_ma_qa_metric.id\n_ma_qa_metric.mode\n_ma_qa_metric.type\n",
        "1 local 'pLDDT to polymer'\n2 local-pairwise PAE\n#\n",
        "loop_\n_ma_qa_metric_local.model_id\n_ma_qa_metric_local.metric_id\n",
        "_ma_qa_metric_local.label_asym_id\n_ma_qa_metric_local.label_seq_id\n_ma_qa_metric_local.metric_value\n",
        "2 1 A 1 5\n1 1 B 1 90\n1 1 A 1 80\n#\n",
        "loop_\n_ma_qa_metric_local_pairwise.model_id\n_ma_qa_metric_local_pairwise.metric_id\n",
        "_ma_qa_metric_local_pairwise.label_asym_id_1\n_ma_qa_metric_local_pairwise.label_seq_id_1\n",
        "_ma_qa_metric_local_pairwise.label_asym_id_2\n_ma_qa_metric_local_pairwise.label_seq_id_2\n",
        "_ma_qa_metric_local_pairwise.metric_value\n",
        "1 2 B 1 B 1 0\n1 2 B 1 A 1 7\n1 2 A 1 A 1 0\n1 2 A 1 B 1 3\n#\n"
    )).unwrap();
    let report = confidence(run(
        &structure,
        &["--modelcif-metrics", metrics.to_str().unwrap()],
    ));
    assert_eq!(report["plddt"]["mean_plddt"], 85.0);
    assert_eq!(report["pae"]["mean_pae_interface"], 5.0);
    let mixed_case = std::fs::read_to_string(&metrics)
        .unwrap()
        .lines()
        .map(|line| {
            if line.starts_with('_') || line == "loop_" {
                line.to_ascii_uppercase()
            } else {
                line.to_owned()
            }
        })
        .collect::<Vec<_>>()
        .join("\n");
    std::fs::write(&metrics, mixed_case).unwrap();
    let changed = confidence(run(
        &structure,
        &["--modelcif-metrics", metrics.to_str().unwrap()],
    ));
    assert_eq!(changed, report);
}
