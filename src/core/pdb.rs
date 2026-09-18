use anyhow::{Context, Result};
use std::collections::HashMap;
use std::fs::File;
use std::hash::{Hash, Hasher};
use std::io::{BufRead, BufReader};
use std::path::Path;

use crate::core::Protein;
use crate::core::confidence::{
    BColumnKind, BColumnProbe, ConfidenceProvenance, ConfidenceSource, ProbeAccumulator,
    is_pdb_header_record, line_names_experiment, line_names_predictor,
};

#[derive(Debug, Clone, Default, serde::Serialize)]
pub struct ParseStats {
    pub residues_total: usize,
    pub residues_kept: usize,
    pub residues_dropped_missing_ca: usize,
    pub missing_n: usize,
    pub missing_c: usize,
    pub missing_o: usize,
    pub unknown_residue: usize,
    /// Residues read from HETATM records because their component is an
    /// amino acid (selenomethionine, phosphoserine, force-field spellings
    /// of protonation states, ...). Waters, ions and ligands are not.
    pub hetatm_residues: usize,
    /// How the temperature-factor column was interpreted and why.
    pub confidence: ConfidenceProvenance,
}

#[derive(Debug, Clone, Copy, Eq)]
struct ResidueKey {
    chain_id: u8,
    res_seq: i32,
    ins_code: u8,
}

impl PartialEq for ResidueKey {
    fn eq(&self, other: &Self) -> bool {
        self.chain_id == other.chain_id
            && self.res_seq == other.res_seq
            && self.ins_code == other.ins_code
    }
}

impl Hash for ResidueKey {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.chain_id.hash(state);
        self.res_seq.hash(state);
        self.ins_code.hash(state);
    }
}

#[derive(Debug, Clone, Copy)]
struct AtomSel {
    alt_loc: u8,
    x: f32,
    y: f32,
    z: f32,
    b: f32,
}

#[derive(Debug, Default)]
struct ResidueAccum {
    res_name: String,
    /// Any atom of the residue came from a HETATM record.
    hetatm: bool,
    n: Option<AtomSel>,
    ca: Option<AtomSel>,
    c: Option<AtomSel>,
    o: Option<AtomSel>,
}

pub fn load_pdb<P: AsRef<Path>>(path: P) -> Result<(Protein, ParseStats)> {
    load_pdb_with(path, ConfidenceSource::Auto)
}

/// Like [`load_pdb`], with an explicit rule for the temperature-factor
/// column (see `core::confidence`).
pub fn load_pdb_with<P: AsRef<Path>>(
    path: P,
    source: ConfidenceSource,
) -> Result<(Protein, ParseStats)> {
    let file =
        File::open(&path).with_context(|| format!("open PDB {}", path.as_ref().display()))?;
    let reader = BufReader::new(file);

    let mut order: Vec<ResidueKey> = Vec::new();
    let mut residues: Vec<ResidueAccum> = Vec::new();
    let mut index: HashMap<ResidueKey, usize> = HashMap::new();

    let mut chain_label_to_id: HashMap<u8, u8> = HashMap::new();
    let mut chain_labels: Vec<String> = Vec::new();
    let mut predictor_metadata = false;
    let mut experimental_metadata = false;

    for line in reader.lines() {
        let line = line?;
        let is_atom = line.starts_with("ATOM  ");
        let is_hetatm = line.starts_with("HETATM");
        if !is_atom && !is_hetatm {
            if is_pdb_header_record(&line) {
                if !predictor_metadata && line_names_predictor(&line) {
                    predictor_metadata = true;
                }
                if !experimental_metadata && line_names_experiment(&line) {
                    experimental_metadata = true;
                }
            }
            continue;
        }

        let atom_name = slice_trim(&line, 12, 16);
        let atom_name = atom_name.trim();
        if atom_name != "N" && atom_name != "CA" && atom_name != "C" && atom_name != "O" {
            continue;
        }

        let res_name = slice_trim(&line, 17, 20);
        let res_name = res_name.trim().to_ascii_uppercase();
        // The record type says how the depositor classed the component,
        // not what it is: modified residues come as HETATM inside the
        // chain. Keep a HETATM only when its component is an amino acid.
        if is_hetatm && !crate::core::residues::is_amino_acid(&res_name) {
            continue;
        }
        let raw_chain = line.as_bytes().get(21).copied().unwrap_or(b' ');
        let chain_id = if let Some(&id) = chain_label_to_id.get(&raw_chain) {
            id
        } else {
            let count = chain_label_to_id.len();
            if count >= 256 {
                anyhow::bail!("PDB has more than 256 distinct chains; raise Protein::chain_id width to u16");
            }
            let id = count as u8;
            chain_label_to_id.insert(raw_chain, id);
            chain_labels.push(if raw_chain == b' ' {
                String::new()
            } else {
                (raw_chain as char).to_string()
            });
            id
        };
        let ins_code = line.as_bytes().get(26).copied().unwrap_or(b' ');
        let res_seq = slice_trim(&line, 22, 26).parse::<i32>().ok();
        let (x, y, z) = match (
            slice_trim(&line, 30, 38).parse::<f32>(),
            slice_trim(&line, 38, 46).parse::<f32>(),
            slice_trim(&line, 46, 54).parse::<f32>(),
        ) {
            (Ok(x), Ok(y), Ok(z)) => (x, y, z),
            _ => continue,
        };
        let b = slice_trim(&line, 60, 66).parse::<f32>().unwrap_or(f32::NAN);
        let res_seq = match res_seq {
            Some(value) => value,
            None => continue,
        };

        let key = ResidueKey {
            chain_id,
            res_seq,
            ins_code,
        };
        let idx = if let Some(&idx) = index.get(&key) {
            idx
        } else {
            let idx = residues.len();
            index.insert(key, idx);
            order.push(key);
            residues.push(ResidueAccum::default());
            idx
        };

        let alt_loc = line.as_bytes().get(16).copied().unwrap_or(b' ');
        let atom = AtomSel {
            alt_loc,
            x,
            y,
            z,
            b,
        };
        let res = &mut residues[idx];
        if is_hetatm {
            res.hetatm = true;
        }
        if res.res_name.is_empty() {
            res.res_name = res_name;
        }

        match atom_name {
            "N" => pick_atom(&mut res.n, atom),
            "CA" => pick_atom(&mut res.ca, atom),
            "C" => pick_atom(&mut res.c, atom),
            "O" => pick_atom(&mut res.o, atom),
            _ => {}
        }
    }

    let mut protein = Protein::new();
    let mut stats = ParseStats::default();
    stats.residues_total = order.len();
    let mut probe = BColumnProbe {
        predictor_metadata,
        experimental_metadata,
        ..Default::default()
    };
    let mut acc = ProbeAccumulator::new();

    for key in order {
        let res = match index.get(&key).and_then(|&idx| residues.get(idx)) {
            Some(res) => res,
            None => continue,
        };
        let ca = match res.ca {
            Some(ca) => ca,
            None => {
                stats.residues_dropped_missing_ca += 1;
                continue;
            }
        };

        protein.ca_x.push(ca.x);
        protein.ca_y.push(ca.y);
        protein.ca_z.push(ca.z);
        protein.b_factor.push(ca.b);
        let backbone_b = [
            res.n.map(|a| a.b).unwrap_or(f32::NAN),
            ca.b,
            res.c.map(|a| a.b).unwrap_or(f32::NAN),
            res.o.map(|a| a.b).unwrap_or(f32::NAN),
        ];
        probe.record_residue(&backbone_b, &mut acc, ca.b);

        push_atom_or_nan(
            &mut protein.n_x,
            &mut protein.n_y,
            &mut protein.n_z,
            res.n.is_some(),
            res.n,
        );
        if res.n.is_none() {
            stats.missing_n += 1;
        }

        push_atom_or_nan(
            &mut protein.c_x,
            &mut protein.c_y,
            &mut protein.c_z,
            res.c.is_some(),
            res.c,
        );
        if res.c.is_none() {
            stats.missing_c += 1;
        }

        push_atom_or_nan(
            &mut protein.o_x,
            &mut protein.o_y,
            &mut protein.o_z,
            res.o.is_some(),
            res.o,
        );
        if res.o.is_none() {
            stats.missing_o += 1;
        }

        let aa = crate::core::residues::aa_index(&res.res_name).unwrap_or(20);
        if aa == 20 {
            stats.unknown_residue += 1;
        }
        if res.hetatm {
            stats.hetatm_residues += 1;
        }
        protein.aa.push(aa);
        protein.chain_id.push(key.chain_id);
        protein.res_seq.push(key.res_seq);
        protein.ins_code.push(key.ins_code);
    }

    protein.chain_labels = chain_labels;
    protein.n_res = protein.aa.len();
    stats.residues_kept = protein.n_res;

    probe.finish(&acc);
    stats.confidence = apply_b_column_verdict(&mut protein, source, &probe);

    normalize_by_ca(&mut protein);
    protein.populate_cb();

    protein.check_invariants()?;
    Ok((protein, stats))
}

/// Decides what `protein.b_factor` holds and, if it is pLDDT, copies it
/// (rescaled to 0–100) into `protein.plddt`. Shared by the PDB and mmCIF
/// loaders so both formats follow one rule.
pub(crate) fn apply_b_column_verdict(
    protein: &mut Protein,
    source: ConfidenceSource,
    probe: &BColumnProbe,
) -> ConfidenceProvenance {
    let verdict = probe.classify(source);
    protein.plddt = match verdict.kind {
        BColumnKind::Plddt => Some(
            protein
                .b_factor
                .iter()
                .map(|b| if b.is_finite() { b * verdict.scale } else { f32::NAN })
                .collect(),
        ),
        BColumnKind::BFactor | BColumnKind::Absent => None,
    };
    ConfidenceProvenance::from_probe(source, probe, verdict)
}

fn slice_trim<'a>(line: &'a str, start: usize, end: usize) -> &'a str {
    if line.len() < end {
        ""
    } else {
        line[start..end].trim()
    }
}

fn pick_atom(slot: &mut Option<AtomSel>, new_atom: AtomSel) {
    match slot {
        None => *slot = Some(new_atom),
        Some(existing) => {
            if existing.alt_loc != b'A' && new_atom.alt_loc == b'A' {
                *slot = Some(new_atom);
            }
        }
    }
}

fn push_atom_or_nan(
    xs: &mut Vec<f32>,
    ys: &mut Vec<f32>,
    zs: &mut Vec<f32>,
    present: bool,
    atom: Option<AtomSel>,
) {
    if present {
        if let Some(atom) = atom {
            xs.push(atom.x);
            ys.push(atom.y);
            zs.push(atom.z);
            return;
        }
    }
    xs.push(f32::NAN);
    ys.push(f32::NAN);
    zs.push(f32::NAN);
}

pub(crate) fn normalize_by_ca(protein: &mut Protein) {
    if protein.n_res == 0 {
        return;
    }
    let mut sum_x = 0.0f32;
    let mut sum_y = 0.0f32;
    let mut sum_z = 0.0f32;
    for i in 0..protein.n_res {
        sum_x += protein.ca_x[i];
        sum_y += protein.ca_y[i];
        sum_z += protein.ca_z[i];
    }
    let inv = 1.0f32 / protein.n_res as f32;
    let mean_x = sum_x * inv;
    let mean_y = sum_y * inv;
    let mean_z = sum_z * inv;

    center_coords(&mut protein.ca_x, mean_x);
    center_coords(&mut protein.ca_y, mean_y);
    center_coords(&mut protein.ca_z, mean_z);
    center_coords(&mut protein.n_x, mean_x);
    center_coords(&mut protein.n_y, mean_y);
    center_coords(&mut protein.n_z, mean_z);
    center_coords(&mut protein.c_x, mean_x);
    center_coords(&mut protein.c_y, mean_y);
    center_coords(&mut protein.c_z, mean_z);
    center_coords(&mut protein.o_x, mean_x);
    center_coords(&mut protein.o_y, mean_y);
    center_coords(&mut protein.o_z, mean_z);
}

fn center_coords(coords: &mut Vec<f32>, mean: f32) {
    for value in coords.iter_mut() {
        *value -= mean;
    }
}
