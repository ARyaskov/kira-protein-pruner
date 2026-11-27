#![cfg(feature = "cli")]

use kira_protein_pruner::core::{
    Backend, Pipeline, Stage0Parse, Stage1BadRegions, Stage1Geometry, Stage2Secondary,
};
use kira_protein_pruner::pipeline::secondary::SsMethod;
use serde_json::Value;
use std::path::PathBuf;
use std::process::Command;

fn run(args: &[&str]) -> (bool, String) {
    let output = Command::new(env!("CARGO_BIN_EXE_kira-protein-pruner"))
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .arg("run")
        .args(args)
        .env_remove("KIRA_PROTEIN_PRUNER_STATS")
        .output()
        .expect("spawn kira-protein-pruner");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    (
        output.status.success(),
        String::from_utf8(output.stdout).unwrap(),
    )
}

#[test]
fn secondary_method_is_local_to_the_pipeline() {
    let input = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("1AKI.pdb");
    for method in [SsMethod::CaHeuristic, SsMethod::Dssp, SsMethod::CaHeuristic] {
        let pipeline = Pipeline::new(vec![
            Box::new(Stage0Parse::new()),
            Box::new(Stage1Geometry::new(4, Backend::Scalar)),
            Box::new(Stage1BadRegions::new(2, Some(10))),
            Box::new(Stage2Secondary::new(3, 2, 1.0, 0, 10)),
        ])
        .with_ss_method(method);
        let (batch, report) = pipeline.run(std::slice::from_ref(&input)).unwrap();
        assert_eq!(batch.items[0].secondary().unwrap().method, method);
        assert_eq!(
            report.entries[0].stage2_5.as_ref().unwrap().ss_method,
            method.as_str()
        );
    }
}

#[test]
fn geometry_toml_values_survive_unset_flags() {
    let inputs = tempfile::tempdir().unwrap();
    let config = inputs.path().join("run.toml");
    std::fs::write(
        &config,
        "[geometry]\nvdw_scale = 0.8\nmax_clashes = 7\nenable_steric_clashes = false\n",
    )
    .unwrap();

    let (ok, stdout) = run(&[
        "-i",
        "1AKI.pdb",
        "--config",
        config.to_str().unwrap(),
        "--geom-max-clashes",
        "25",
    ]);
    assert!(ok);
    let report: Value = serde_json::from_str(&stdout).unwrap();
    let geometry = &report["provenance"]["geometry"];
    assert!((geometry["vdw_scale"].as_f64().unwrap() - 0.8).abs() < 1e-6);
    assert_eq!(geometry["max_clashes"], 25);
    assert_eq!(geometry["enable_steric_clashes"], false);
}

#[test]
fn repeated_cli_runs_apply_their_own_worker_count() {
    use clap::Parser;
    use kira_protein_pruner::cli::{RunArgs, cmd_run};

    let tmp = tempfile::tempdir().unwrap();
    let report = tmp.path().join("report.json");
    let input = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("1AKI.pdb");
    for count in ["1", "2", "1"] {
        let args = RunArgs::try_parse_from([
            "run",
            "-i",
            input.to_str().unwrap(),
            "--report",
            report.to_str().unwrap(),
            "--threads",
            count,
        ])
        .unwrap();
        cmd_run(args).unwrap();
        let document: Value = serde_json::from_slice(&std::fs::read(&report).unwrap()).unwrap();
        assert_eq!(
            document["provenance"]["threads"],
            count.parse::<usize>().unwrap()
        );
    }
}
