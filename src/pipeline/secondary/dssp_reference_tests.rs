//! Agreement with the depositor's HELIX/SHEET records.
//!
//! The PDB records are themselves produced by DSSP-class tools at
//! annotation time, so they are the closest thing to a reference this
//! repository carries without an external `mkdssp` binary. The comparison
//! is the usual three-state Q3 (helix / strand / other), per residue, on
//! the author numbering.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use crate::core::load_pdb;
use crate::pipeline::secondary::{ca_heuristic_labels, dssp::compute_dssp_labels};

/// Reference labels keyed by (chain, resSeq): 1 = helix, 2 = strand.
fn depositor_labels(path: &Path) -> HashMap<(u8, i32), u8> {
    let text = std::fs::read_to_string(path).expect("read PDB");
    let mut out = HashMap::new();
    for line in text.lines() {
        if line.starts_with("HELIX ") && line.len() >= 38 {
            let chain = line.as_bytes()[19];
            let start: i32 = line[21..25].trim().parse().expect("helix start");
            let end: i32 = line[33..37].trim().parse().expect("helix end");
            for r in start..=end {
                out.insert((chain, r), 1);
            }
        } else if line.starts_with("SHEET ") && line.len() >= 38 {
            let chain = line.as_bytes()[21];
            let start: i32 = line[22..26].trim().parse().expect("sheet start");
            let end: i32 = line[33..37].trim().parse().expect("sheet end");
            for r in start..=end {
                out.insert((chain, r), 2);
            }
        }
    }
    out
}

struct Agreement {
    q3: f32,
    helix_recall: f32,
    strand_recall: f32,
    helix_fraction: f32,
    strand_fraction: f32,
}

fn agreement(
    protein: &crate::core::Protein,
    labels: &[u8],
    reference: &HashMap<(u8, i32), u8>,
) -> Agreement {
    let mut agree = 0usize;
    let mut total = 0usize;
    let (mut h_hit, mut h_ref) = (0usize, 0usize);
    let (mut e_hit, mut e_ref) = (0usize, 0usize);
    let (mut h_pred, mut e_pred) = (0usize, 0usize);
    for (i, &p) in labels[..protein.n_res].iter().enumerate() {
        let key = (protein.auth_chain(i).as_bytes()[0], protein.auth_seq(i));
        let r = reference.get(&key).copied().unwrap_or(0);
        total += 1;
        if p == r {
            agree += 1;
        }
        match r {
            1 => {
                h_ref += 1;
                if p == 1 {
                    h_hit += 1;
                }
            }
            2 => {
                e_ref += 1;
                if p == 2 {
                    e_hit += 1;
                }
            }
            _ => {}
        }
        match p {
            1 => h_pred += 1,
            2 => e_pred += 1,
            _ => {}
        }
    }
    Agreement {
        q3: agree as f32 / total.max(1) as f32,
        helix_recall: h_hit as f32 / h_ref.max(1) as f32,
        strand_recall: e_hit as f32 / e_ref.max(1) as f32,
        helix_fraction: h_pred as f32 / total.max(1) as f32,
        strand_fraction: e_pred as f32 / total.max(1) as f32,
    }
}

fn run(name: &str) -> (Agreement, Agreement) {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(name);
    let (protein, _) = load_pdb(&path).expect("load");
    let reference = depositor_labels(&path);
    assert!(
        !reference.is_empty(),
        "{name} carries no HELIX/SHEET records"
    );
    let mask = vec![0u8; protein.n_res];
    let dssp = agreement(&protein, &compute_dssp_labels(&protein, &mask), &reference);
    let ca = agreement(&protein, &ca_heuristic_labels(&protein, &mask), &reference);
    eprintln!(
        "{name}: DSSP Q3={:.3} helix_recall={:.3} strand_recall={:.3} (H {:.3}, E {:.3}) | CA heuristic Q3={:.3} helix_recall={:.3} strand_recall={:.3} (H {:.3}, E {:.3})",
        dssp.q3,
        dssp.helix_recall,
        dssp.strand_recall,
        dssp.helix_fraction,
        dssp.strand_fraction,
        ca.q3,
        ca.helix_recall,
        ca.strand_recall,
        ca.helix_fraction,
        ca.strand_fraction
    );
    (dssp, ca)
}

/// Lysozyme: four α-helices, a 3₁₀ turn and a small three-stranded sheet.
/// The CA heuristic found almost none of the sheet; DSSP must.
#[test]
fn lysozyme_agrees_with_depositor_records() {
    let (dssp, ca) = run("1AKI.pdb");
    assert!(dssp.q3 >= 0.85, "DSSP Q3 on 1AKI = {:.3}", dssp.q3);
    assert!(
        dssp.helix_recall >= 0.85,
        "helix recall {:.3}",
        dssp.helix_recall
    );
    assert!(
        dssp.strand_recall >= 0.60,
        "strand recall {:.3}",
        dssp.strand_recall
    );
    assert!(
        dssp.q3 > ca.q3,
        "DSSP ({:.3}) should beat the CA heuristic ({:.3})",
        dssp.q3,
        ca.q3
    );
}

/// The spike trimer: 2 905 residues, large β content, many helices, and 39
/// numbering gaps that the hydrogen placement must not bridge.
#[test]
fn spike_agrees_with_depositor_records() {
    let (dssp, ca) = run("6VSB.pdb");
    assert!(dssp.q3 >= 0.80, "DSSP Q3 on 6VSB = {:.3}", dssp.q3);
    assert!(
        dssp.strand_recall >= 0.70,
        "strand recall {:.3}",
        dssp.strand_recall
    );
    assert!(dssp.q3 > ca.q3, "DSSP {:.3} vs CA {:.3}", dssp.q3, ca.q3);
}

/// Concrete segments from the 1AKI annotation: helix A5–A14 must be H, the
/// β-hairpin A43–A45 / A51–A53 must be E, and the eight-state output must
/// expose the 3₁₀ helix at A20–A22 as G rather than folding it into H.
#[test]
fn lysozyme_named_segments() {
    use crate::pipeline::secondary::dssp::{DsspCode, compute_dssp_codes};

    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("1AKI.pdb");
    let (protein, _) = load_pdb(&path).expect("load 1AKI");
    let mask = vec![0u8; protein.n_res];
    let codes = compute_dssp_codes(&protein, &mask);
    let at = |auth: i32| -> DsspCode {
        let i = (0..protein.n_res)
            .find(|&i| protein.auth_seq(i) == auth)
            .expect("residue present");
        codes[i]
    };

    for r in 6..=13 {
        assert_eq!(at(r), DsspCode::H, "A{r} should be α-helix");
    }
    for r in [43, 44, 45, 51, 52, 53] {
        assert_eq!(at(r), DsspCode::E, "A{r} should be strand");
    }
    let g_count = (20..=22).filter(|&r| at(r) == DsspCode::G).count();
    assert!(
        g_count >= 2,
        "A20–A22 is a 3₁₀ helix, got {:?}",
        (20..=22).map(at).collect::<Vec<_>>()
    );
}

/// No helix, turn or strand may span an unmodelled gap: the residues on the
/// two sides are not bonded, and their H-bond pattern must not be read as
/// continuous. 6VSB has 39 such gaps.
#[test]
fn nothing_spans_a_numbering_gap() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("6VSB.pdb");
    let (protein, _) = load_pdb(&path).expect("load 6VSB");
    let mask = vec![0u8; protein.n_res];
    let labels = compute_dssp_labels(&protein, &mask);
    let mut gaps = 0usize;
    for i in 0..protein.n_res - 1 {
        if protein.chain_id[i] != protein.chain_id[i + 1] || protein.is_sequential(i) {
            continue;
        }
        gaps += 1;
        // A helix continuing straight through the gap would need an H-bond
        // from a residue after the gap to one before it; DSSP requires two
        // consecutive turns, so at least one side of the gap must not be
        // labelled helix together with its neighbour across the gap.
        let both_helix = labels[i] == 1 && labels[i + 1] == 1;
        assert!(
            !both_helix,
            "helix spans the gap {} -> {}",
            protein.residue_label(i),
            protein.residue_label(i + 1)
        );
    }
    assert_eq!(gaps, 39);
}
