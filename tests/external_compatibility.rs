use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use kira_protein_pruner::core::{load_structure, structure_output::write_mmcif_fragment};
use kira_protein_pruner::pipeline::secondary::dssp::compute_dssp_labels;
use serde_json::Value;

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn success(output: Output) -> Output {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

fn gemmi_sites(path: &Path) -> Vec<Value> {
    let output = success(
        Command::new("python3")
            .arg(root().join("tests/oracles/gemmi_sites.py"))
            .arg(path)
            .output()
            .expect("run Python 3 with Gemmi 0.7.4"),
    );
    serde_json::from_slice(&output.stdout).unwrap()
}

#[test]
#[ignore = "requires Python 3 with Gemmi 0.7.4"]
fn gemmi_confirms_mmcif_fragment_identifiers_and_coordinates() {
    let input = root().join("tests/data/interoperability/polymer.cif");
    let input_sites = gemmi_sites(&input);
    assert_eq!(input_sites.len(), 3);

    let (protein, parsed) = load_structure(&input).unwrap();
    assert_eq!(parsed.model, Some(7));
    assert_eq!(protein.n_res, 2);
    let files = tempfile::tempdir().unwrap();
    let fragment = files.path().join("fragment.cif");
    let mut out = std::fs::File::create(&fragment).unwrap();
    write_mmcif_fragment(&mut out, &protein, 0..1).unwrap();
    drop(out);

    let fragment_sites = gemmi_sites(&fragment);
    assert_eq!(fragment_sites, input_sites[..2]);
}

#[test]
#[ignore = "requires mkdssp 4.5.7 and its chemical component dictionary"]
fn mkdssp_agrees_on_residue_aligned_three_state_assignments() {
    let executable = std::env::var_os("KIRA_MKDSSP").unwrap_or_else(|| "mkdssp".into());
    let version = success(Command::new(&executable).arg("--version").output().unwrap());
    assert_eq!(
        String::from_utf8_lossy(&version.stdout).trim(),
        "mkdssp version 4.5.7"
    );

    let files = tempfile::tempdir().unwrap();
    for path in ["1AKI.pdb", "tests/data/natives/1UBQ.pdb"] {
        let input = root().join(path);
        let output_path = files.path().join("reference.dssp");
        let mut cmd = Command::new(&executable);
        cmd.args(["--output-format", "dssp"]);
        if let Some(dictionary) = std::env::var_os("KIRA_MKDSSP_DICTIONARY") {
            cmd.arg("--mmcif-dictionary").arg(dictionary);
        }
        let output = success(cmd.arg(&input).arg(&output_path).output().unwrap());
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            !stderr.contains("Unknown compound") && !stderr.contains("Configuration error"),
            "{stderr}"
        );

        let reference = reference_labels(&std::fs::read_to_string(&output_path).unwrap());
        let (protein, _) = load_structure(&input).unwrap();
        let assignments = compute_dssp_labels(&protein, &vec![0; protein.n_res]);
        let mut observed = 0;
        let mut matches = 0;
        let mut classes = [0usize; 3];
        for (i, label) in assignments.into_iter().enumerate() {
            let key = (
                protein.auth_chain(i),
                protein.auth_seq(i),
                protein.ins_code_of(i),
            );
            if let Some(&expected) = reference.get(&key) {
                observed += 1;
                classes[usize::from(expected)] += 1;
                matches += usize::from(label == expected);
            }
        }

        assert_eq!(observed, protein.n_res, "reference does not cover {path}");
        assert!(
            classes.into_iter().all(|count| count > 0),
            "missing classes in {path}"
        );
        let q3 = matches as f64 / observed as f64;
        eprintln!("{path}: {matches}/{observed} residue assignments agree (Q3 {q3:.3})");
        assert!(q3 >= 0.85, "Q3 {q3:.3} for {path}");
    }
}

fn reference_labels(source: &str) -> HashMap<(String, i32, Option<char>), u8> {
    let mut labels = HashMap::new();
    for row in source
        .lines()
        .skip_while(|line| !line.starts_with("  #  RESIDUE"))
        .skip(1)
    {
        let bytes = row.as_bytes();
        if bytes.len() < 17 || bytes[13] == b'!' {
            continue;
        }
        let residue: i32 = row[5..10].trim().parse().unwrap();
        let insertion = (bytes[10] != b' ').then(|| char::from(bytes[10]));
        let chain = char::from(bytes[11]).to_string();
        let class = match bytes[16] {
            b'H' | b'G' | b'I' => 1,
            b'E' | b'B' => 2,
            _ => 0,
        };
        assert!(labels.insert((chain, residue, insertion), class).is_none());
    }
    labels
}
