#![cfg(feature = "cli")]

//! End-to-end tests through the built binary.
//!
//! * Golden reports: the full and short JSON reports of the three
//!   structures in the repository must match `tests/golden/*.json`. Floats
//!   are compared with a small tolerance because the two vector
//!   reductions (gyration sums, pLDDT sum) round differently from the
//!   scalar code; everything else must match exactly. Set
//!   `KIRA_UPDATE_GOLDEN=1` to rewrite the golden files after an
//!   intentional change, then review the diff.
//! * Schema: the short report's `schema_version` 1 contract.
//! * Native guard: high-resolution crystal structures must pass. When a
//!   gate starts rejecting them it is the gate that is wrong.
//! * Batch: a batch of inputs reports each one exactly as a single run
//!   would, and a file that cannot be parsed is reported, not fatal.

use serde_json::Value;
use std::path::{Path, PathBuf};
use std::process::Command;

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn bin() -> PathBuf {
    PathBuf::from(env!("CARGO_BIN_EXE_kira-protein-pruner"))
}

/// Runs `run` with the given arguments from the repository root and
/// returns (exit success, stdout).
fn run(args: &[&str]) -> (bool, String) {
    let output = Command::new(bin())
        .current_dir(root())
        .arg("run")
        .args(args)
        .env_remove("KIRA_PROTEIN_PRUNER_STATS")
        .output()
        .expect("spawn kira-protein-pruner");
    (
        output.status.success(),
        String::from_utf8_lossy(&output.stdout).to_string(),
    )
}

fn full_report(input: &str) -> Value {
    let out = root()
        .join("target")
        .join(format!("golden_{}.json", input.replace('.', "_")));
    let (ok, _) = run(&["-i", input, "--report", out.to_str().unwrap()]);
    assert!(ok, "run failed for {input}");
    let text = std::fs::read_to_string(&out).expect("report file");
    serde_json::from_str(&text).expect("report JSON")
}

fn short_report(input: &str) -> Value {
    let (ok, stdout) = run(&["-i", input, "--short"]);
    assert!(ok, "run --short failed for {input}");
    serde_json::from_str(&stdout).expect("short report JSON")
}

/// Fields that legitimately differ between machines and runs.
fn strip_volatile(v: &mut Value) {
    if let Value::Object(map) = v {
        map.remove("provenance");
        map.remove("crate_version");
        map.remove("input_sha256");
    }
}

fn approx_equal(a: &Value, b: &Value, path: &str, diffs: &mut Vec<String>) {
    match (a, b) {
        (Value::Object(x), Value::Object(y)) => {
            for key in x.keys().chain(y.keys()) {
                match (x.get(key), y.get(key)) {
                    (Some(p), Some(q)) => approx_equal(p, q, &format!("{path}/{key}"), diffs),
                    _ => {
                        if !diffs
                            .iter()
                            .any(|d| d.starts_with(&format!("{path}/{key} ")))
                        {
                            diffs.push(format!("{path}/{key} present on one side only"));
                        }
                    }
                }
            }
        }
        (Value::Array(x), Value::Array(y)) => {
            if x.len() != y.len() {
                diffs.push(format!("{path} length {} vs {}", x.len(), y.len()));
                return;
            }
            for (i, (p, q)) in x.iter().zip(y).enumerate() {
                approx_equal(p, q, &format!("{path}[{i}]"), diffs);
            }
        }
        (Value::Number(x), Value::Number(y)) => {
            if x.is_f64() || y.is_f64() {
                let (p, q) = (x.as_f64().unwrap(), y.as_f64().unwrap());
                if (p - q).abs() > 1e-5 + 1e-4 * q.abs() {
                    diffs.push(format!("{path} {p} vs {q}"));
                }
            } else if x != y {
                diffs.push(format!("{path} {x} vs {y}"));
            }
        }
        _ => {
            if a != b {
                diffs.push(format!("{path} {a} vs {b}"));
            }
        }
    }
}

fn check_golden(name: &str, mut actual: Value) {
    strip_volatile(&mut actual);
    if let Value::Object(map) = &mut actual
        && let Some(Value::Array(entries)) = map.get_mut("entries")
    {
        for e in entries {
            strip_volatile(e);
        }
    }
    let path = root().join("tests").join("golden").join(name);
    if std::env::var_os("KIRA_UPDATE_GOLDEN").is_some() {
        std::fs::write(&path, serde_json::to_string_pretty(&actual).unwrap())
            .expect("write golden");
        return;
    }
    let expected: Value = serde_json::from_str(
        &std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("read {}: {e}", path.display())),
    )
    .expect("golden JSON");
    let mut diffs = Vec::new();
    approx_equal(&actual, &expected, "", &mut diffs);
    assert!(
        diffs.is_empty(),
        "{name}: {} difference(s) from the golden file; first ten:\n{}",
        diffs.len(),
        diffs
            .iter()
            .take(10)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
}

#[test]
fn golden_full_reports() {
    for input in ["1AKI.pdb", "6VSB.pdb", "4V6X.cif"] {
        check_golden(&format!("{input}.full.json"), full_report(input));
    }
}

#[test]
fn golden_short_reports() {
    for input in ["1AKI.pdb", "6VSB.pdb", "4V6X.cif"] {
        check_golden(&format!("{input}.short.json"), short_report(input));
    }
}

/// The published contract of the short report at `schema_version` 1.
#[test]
fn short_report_schema_v1() {
    let short = short_report("1AKI.pdb");
    assert_eq!(short["schema_version"], 1);
    let string_fields = ["input", "verdict", "recommended_action", "crate_version"];
    for f in string_fields {
        assert!(short[f].is_string(), "{f} must be a string");
    }
    assert!(short["reject_reasons"].is_array());
    for f in [
        "length",
        "chains",
        "fragment_count",
        "severe_clashes",
        "unsatisfied_polar",
    ] {
        assert!(short[f].is_u64(), "{f} must be an unsigned integer");
    }
    for f in ["rg_ratio", "largest_component_fraction"] {
        assert!(short[f].is_number(), "{f} must be a number");
    }
    for f in ["alpha", "beta", "coil"] {
        assert!(short["ss"][f].is_number(), "ss.{f} must be a number");
    }
    assert!(
        matches!(
            short["verdict"].as_str(),
            Some("PASS" | "REJECT" | "STABILIZABLE")
        ),
        "unexpected verdict {}",
        short["verdict"]
    );
}

/// High-resolution crystal structures of natural proteins must pass the
/// default gates. Each of these was a false reject at some point: a
/// beta-rich fold without a helix-loop-helix, two Ramachandran outliers in
/// 63 residues, a "hydrophobic surface" of four residues.
#[test]
fn native_high_resolution_structures_pass() {
    let natives: [(&str, &str); 5] = [
        ("1AKI.pdb", "hen lysozyme, 1.5 A"),
        ("tests/data/natives/1UBQ.pdb", "ubiquitin, 1.8 A"),
        ("tests/data/natives/1CRN.pdb", "crambin, 1.5 A"),
        (
            "tests/data/natives/2CI2.pdb",
            "chymotrypsin inhibitor 2, 2.0 A",
        ),
        ("tests/data/natives/1AHO.pdb", "scorpion toxin II, 0.96 A"),
    ];
    let mut failures = Vec::new();
    for (path, what) in natives {
        let short = short_report(path);
        if short["verdict"] != "PASS" || !short["reject_reasons"].as_array().unwrap().is_empty() {
            failures.push(format!(
                "{what} ({path}): {} {}",
                short["verdict"], short["reject_reasons"]
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "natives rejected:\n{}",
        failures.join("\n")
    );
}

#[test]
fn batch_entries_equal_single_runs() {
    let inputs = ["1AKI.pdb", "6VSB.pdb"];
    let out = root().join("target").join("golden_batch.json");
    let (ok, _) = run(&[
        "-i",
        inputs[0],
        "-i",
        inputs[1],
        "--report",
        out.to_str().unwrap(),
    ]);
    assert!(ok);
    let batch: Value = serde_json::from_str(&std::fs::read_to_string(&out).unwrap()).unwrap();
    let entries = batch["entries"].as_array().unwrap();
    assert_eq!(entries.len(), 2);
    for (i, input) in inputs.iter().enumerate() {
        let single = full_report(input);
        assert_eq!(
            entries[i], single["entries"][0],
            "batch entry for {input} differs from its single run"
        );
    }
}

#[test]
fn unreadable_input_is_reported_in_a_batch_and_fatal_alone() {
    let out = root().join("target").join("golden_failed.json");
    let (ok, _) = run(&[
        "-i",
        "1AKI.pdb",
        "-i",
        "does_not_exist.pdb",
        "--report",
        out.to_str().unwrap(),
    ]);
    assert!(ok, "a batch with one bad file still succeeds");
    let report: Value = serde_json::from_str(&std::fs::read_to_string(&out).unwrap()).unwrap();
    assert_eq!(report["entries"].as_array().unwrap().len(), 1);
    assert_eq!(report["failed"][0]["input"], "does_not_exist.pdb");
    assert!(
        report["failed"][0]["error"]
            .as_str()
            .unwrap()
            .contains("does_not_exist.pdb")
    );

    let (ok, _) = run(&["-i", "does_not_exist.pdb", "--short"]);
    assert!(!ok, "a single bad file is an error");
}

/// The provenance block names the run well enough to repeat it.
#[test]
fn provenance_block_is_complete() {
    let report = full_report("1AKI.pdb");
    let p = &report["provenance"];
    assert_eq!(p["crate_name"], "kira-protein-pruner");
    assert!(p["crate_version"].is_string());
    assert!(p["command_line"].as_array().unwrap().len() >= 3);
    assert_eq!(p["inputs"][0]["path"], "1AKI.pdb");
    assert_eq!(p["inputs"][0]["sha256"].as_str().unwrap().len(), 64);
    assert!(p["args"].is_object());
    assert!(p["geometry"]["vdw_scale"].is_number());
    assert!(
        Path::new(p["inputs"][0]["path"].as_str().unwrap())
            .file_name()
            .is_some()
    );
}
