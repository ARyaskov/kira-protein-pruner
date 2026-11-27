#![cfg(feature = "cli")]

use std::io::Write;
use std::path::Path;
use std::process::{Command, Output};

use flate2::{Compression, write::GzEncoder};
use serde_json::Value;

const ATOM_SITE: &str = concat!(
    "data_test\nloop_\n",
    "_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n",
    "_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n",
    "_atom_site.label_entity_id\n_atom_site.label_seq_id\n",
    "_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n",
    "ATOM 1 C CA ALA A 1 1 10 0 0\n",
    "ATOM 2 C CA GLY B 2 1 20 0 0\n",
    "#\n",
);

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-protein-pruner"))
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .args(args)
        .env_remove("KIRA_PROTEIN_PRUNER_STATS")
        .output()
        .unwrap()
}

fn assert_success(output: &Output) {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

fn gzip(path: &Path, contents: &[u8]) {
    let mut encoder = GzEncoder::new(std::fs::File::create(path).unwrap(), Compression::fast());
    encoder.write_all(contents).unwrap();
    encoder.finish().unwrap();
}

#[test]
fn jsonl_records_failures_in_order_and_joins_tsv_by_manifest_id() {
    let tmp = tempfile::tempdir().unwrap();
    let manifest = tmp.path().join("inputs.jsonl");
    let tsv = tmp.path().join("residues.tsv");
    for (name, score) in [("first", 80), ("last", 92)] {
        gzip(
            &tmp.path().join(format!("{name}.cif.gz")),
            ATOM_SITE.as_bytes(),
        );
        std::fs::write(
            tmp.path().join(format!("{name}.json")),
            format!("[{score},{score}]"),
        )
        .unwrap();
    }
    std::fs::write(&manifest, concat!(
        "{\"id\":\"first\",\"path\":\"first.cif.gz\",\"confidence\":{\"plddt_json\":\"first.json\"}}\n",
        "{\"id\":\"broken\",\"path\":\"absent.cif.gz\"}\n",
        "{\"id\":\"last\",\"path\":\"last.cif.gz\",\"assembly_id\":\"1\",\"confidence\":{\"plddt_json\":\"last.json\"}}\n"
    )).unwrap();
    let output = run(&[
        "run",
        "--input-manifest",
        manifest.to_str().unwrap(),
        "--jsonl",
        "--per-residue-tsv",
        tsv.to_str().unwrap(),
    ]);
    assert_success(&output);
    let stdout = String::from_utf8(output.stdout).unwrap();
    let records: Vec<Value> = stdout
        .lines()
        .map(|line| serde_json::from_str(line).unwrap())
        .collect();
    assert_eq!(records.len(), 3);
    assert_eq!(records[0]["schema_version"], 1);
    assert_eq!(records[0]["input_id"], "first");
    assert_eq!(
        records[0]["report"]["stage2_confidence"]["confidence"]["plddt"]["mean_plddt"],
        80.0
    );
    assert_eq!(records[1]["input_id"], "broken");
    assert_eq!(records[1]["status"], "error");
    assert!(
        records[1]["error"]
            .as_str()
            .unwrap()
            .contains("absent.cif.gz")
    );
    assert_eq!(records[2]["input_id"], "last");
    assert_eq!(
        records[0]["report"]["parse"]["coordinate_scope"]["kind"],
        "as_provided"
    );
    assert_eq!(
        records[2]["report"]["parse"]["coordinate_scope"]["kind"],
        "biological_assembly"
    );
    assert_eq!(records[2]["report"]["parse"]["coordinate_scope"]["id"], "1");
    assert_eq!(
        records[2]["report"]["stage2_confidence"]["confidence"]["plddt"]["mean_plddt"],
        92.0
    );

    let tsv = std::fs::read_to_string(tsv).unwrap();
    let ids: Vec<_> = tsv
        .lines()
        .map(|row| row.rsplit('\t').next().unwrap())
        .collect();
    assert_eq!(ids, ["input_id", "first", "first", "last", "last"]);
}

#[test]
fn jsonl_emits_an_error_when_the_only_input_fails() {
    let tmp = tempfile::tempdir().unwrap();
    let absent = tmp.path().join("absent.pdb");
    let output = run(&[
        "run",
        "--input",
        absent.to_str().unwrap(),
        "--jsonl",
        "--short",
    ]);
    assert_success(&output);
    let record: Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(record["status"], "error");
    assert!(record.get("report").is_none());
}

#[test]
fn short_report_honors_destination_and_reads_pdb_gzip() {
    let tmp = tempfile::tempdir().unwrap();
    let structure = tmp.path().join("one.pdb.gz");
    let report = tmp.path().join("result.json");
    gzip(
        &structure,
        b"ATOM      1  CA  ALA A   1      10.000   0.000   0.000  1.00 20.00           C\n",
    );
    let output = run(&[
        "run",
        "-i",
        structure.to_str().unwrap(),
        "--short",
        "--report",
        report.to_str().unwrap(),
    ]);
    assert_success(&output);
    assert!(output.stdout.is_empty());
    let report: Value = serde_json::from_slice(&std::fs::read(report).unwrap()).unwrap();
    assert_eq!(report["length"], 1);
}

#[test]
fn per_residue_batch_reads_cif_gzip_and_emits_the_same_input_id() {
    let tmp = tempfile::tempdir().unwrap();
    let structure = tmp.path().join("test.cif.gz");
    let list = tmp.path().join("inputs.txt");
    let tsv = tmp.path().join("residues.tsv");
    gzip(&structure, ATOM_SITE.as_bytes());
    std::fs::write(&list, format!("{}\n", structure.display())).unwrap();
    let output = run(&[
        "per-residue-batch",
        "--input-list",
        list.to_str().unwrap(),
        "--output-tsv",
        tsv.to_str().unwrap(),
    ]);
    assert_success(&output);
    let tsv = std::fs::read_to_string(tsv).unwrap();
    let mut rows = tsv.lines();
    let num_cols = rows.next().unwrap().split('\t').count();
    let rows: Vec<_> = rows.collect();
    assert_eq!(rows.len(), 2);
    for row in rows {
        assert_eq!(row.split('\t').count(), num_cols);
        assert!(row.starts_with("test\t"));
        assert_eq!(
            row.rsplit('\t').next().unwrap(),
            structure.to_str().unwrap()
        );
    }
}

#[test]
fn output_collisions_preserve_original_files() {
    let tmp = tempfile::tempdir().unwrap();
    let structure = tmp.path().join("input.cif");
    let alias = tmp.path().join("alias.tsv");
    let list = tmp.path().join("inputs.txt");
    let common = tmp.path().join("common.out");
    std::fs::write(&structure, ATOM_SITE).unwrap();
    std::fs::hard_link(&structure, &alias).unwrap();
    std::fs::write(&list, format!("{}\n", structure.display())).unwrap();
    std::fs::write(&common, "existing").unwrap();
    let output = run(&[
        "per-residue-batch",
        "--input-list",
        list.to_str().unwrap(),
        "--output-tsv",
        alias.to_str().unwrap(),
    ]);
    assert!(!output.status.success());
    assert_eq!(std::fs::read_to_string(&structure).unwrap(), ATOM_SITE);
    let output = run(&[
        "run",
        "-i",
        structure.to_str().unwrap(),
        "--report",
        common.to_str().unwrap(),
        "--per-residue-tsv",
        common.to_str().unwrap(),
    ]);
    assert!(!output.status.success());
    assert_eq!(std::fs::read_to_string(&common).unwrap(), "existing");
}

#[test]
fn failed_batch_preserves_existing_output() {
    let tmp = tempfile::tempdir().unwrap();
    let list = tmp.path().join("inputs.txt");
    let tsv = tmp.path().join("existing.tsv");
    std::fs::write(
        &list,
        format!("{}\n", tmp.path().join("absent.pdb").display()),
    )
    .unwrap();
    std::fs::write(&tsv, "existing").unwrap();
    let output = run(&[
        "per-residue-batch",
        "--input-list",
        list.to_str().unwrap(),
        "--output-tsv",
        tsv.to_str().unwrap(),
    ]);
    assert!(!output.status.success());
    assert_eq!(std::fs::read_to_string(&tsv).unwrap(), "existing");
}

#[test]
fn repeated_inputs_share_occurrence_ids_across_commands() {
    let tmp = tempfile::tempdir().unwrap();
    let structure = tmp.path().join("input.cif");
    let list = tmp.path().join("inputs.txt");
    let batch_tsv = tmp.path().join("batch.tsv");
    std::fs::write(&structure, ATOM_SITE).unwrap();
    std::fs::write(&list, format!("{0}\n{0}\n", structure.display())).unwrap();
    let list = list.to_str().unwrap();
    let output = run(&["run", "--jsonl", "--input-list", list]);
    assert_success(&output);
    let ids: Vec<String> = String::from_utf8(output.stdout)
        .unwrap()
        .lines()
        .map(|row| {
            serde_json::from_str::<Value>(row).unwrap()["input_id"]
                .as_str()
                .unwrap()
                .to_owned()
        })
        .collect();
    assert_ne!(ids[0], ids[1]);
    let output = run(&[
        "per-residue-batch",
        "--input-list",
        list,
        "--output-tsv",
        batch_tsv.to_str().unwrap(),
    ]);
    assert_success(&output);
    let tsv = std::fs::read_to_string(batch_tsv).unwrap();
    let actual: Vec<_> = tsv
        .lines()
        .skip(1)
        .map(|line| line.rsplit('\t').next().unwrap())
        .collect();
    assert_eq!(actual, [&ids[0], &ids[0], &ids[1], &ids[1]]);
}
