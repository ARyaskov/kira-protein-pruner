use anyhow::{Context, Result};
use std::collections::HashMap;
use std::hash::{Hash, Hasher};
use std::io::BufRead;

use std::path::Path;

use crate::core::Protein;
use crate::core::atom_selection::{Atom, BackboneAtom, Conformers};
use crate::core::confidence::{
    BColumnKind, BColumnProbe, ConfidenceProvenance, ConfidenceSource, ProbeAccumulator,
    is_pdb_header_record, line_names_experiment, line_names_predictor,
};

#[derive(Debug, Clone, Default, serde::Serialize)]
pub struct ParseStats {
    pub residues_total: usize,
    pub reader: Option<crate::core::input::StructureReader>,
    pub model: Option<i32>,
    pub coordinate_scope: crate::core::input::CoordinateScope,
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
    #[serde(skip_serializing_if = "Option::is_none")]
    pub plddt_file: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pae_file: Option<String>,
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

#[derive(Debug, Default)]
struct ResidueAccum {
    res_name: String,
    /// Any atom of the residue came from a HETATM record.
    hetatm: bool,
    atoms: Conformers,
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
    let reader = crate::core::input::open_source(path.as_ref())?;

    let mut order: Vec<ResidueKey> = Vec::new();
    let mut residues: Vec<ResidueAccum> = Vec::new();
    let mut index: HashMap<ResidueKey, usize> = HashMap::new();

    let mut chain_label_to_id: HashMap<(u8, usize), u8> = HashMap::new();
    let mut chain_labels: Vec<String> = Vec::new();
    let mut predictor_metadata = false;
    let mut experimental_metadata = false;

    let mut model = None;
    let mut segment = 0;
    for line in reader.lines() {
        let line = line?;
        if line.starts_with("MODEL ") {
            if model.is_some() {
                break;
            }
            model = Some(
                line[6..]
                    .trim()
                    .parse::<i32>()
                    .context("invalid PDB MODEL serial")?,
            );
            continue;
        }
        if line.starts_with("ENDMDL") && model.is_some() {
            break;
        }
        if line.starts_with("TER ") || line == "TER" {
            segment += 1;
            continue;
        }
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

        let kind = match slice_trim(&line, 12, 16) {
            "N" => BackboneAtom::N,
            "CA" => BackboneAtom::Ca,
            "C" => BackboneAtom::C,
            "O" => BackboneAtom::O,
            _ => continue,
        };
        model.get_or_insert(1);

        let res_name = slice_trim(&line, 17, 20);
        let res_name = res_name.trim().to_ascii_uppercase();
        // The record type says how the depositor classed the component,
        // not what it is: modified residues come as HETATM inside the
        // chain. Keep a HETATM only when its component is an amino acid.
        if is_hetatm && !crate::core::residues::is_amino_acid(&res_name) {
            continue;
        }
        let raw_chain = line.as_bytes().get(21).copied().unwrap_or(b' ');
        let chain_id = if let Some(&id) = chain_label_to_id.get(&(raw_chain, segment)) {
            id
        } else {
            let count = chain_label_to_id.len();
            if count >= 256 {
                anyhow::bail!(
                    "PDB has more than 256 distinct chains; raise Protein::chain_id width to u16"
                );
            }
            let id = count as u8;
            chain_label_to_id.insert((raw_chain, segment), id);
            chain_labels.push(if raw_chain == b' ' {
                String::new()
            } else {
                (raw_chain as char).to_string()
            });
            id
        };
        let ins_code = line.as_bytes().get(26).copied().unwrap_or(b' ');
        let res_seq = decode_pdb_residue_number(slice_trim(&line, 22, 26));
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

        crate::core::input::validate_coordinates(
            [x, y, z],
            model.unwrap_or(1),
            &chain_labels[usize::from(chain_id)],
            res_seq,
            Some(ins_code),
            slice_trim(&line, 12, 16),
        )?;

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
        let occupancy = slice_trim(&line, 54, 60)
            .parse::<f32>()
            .ok()
            .filter(|x| x.is_finite())
            .unwrap_or(1.0);
        let atom = Atom {
            x,
            y,
            z,
            b,
            occupancy,
        };
        let res = &mut residues[idx];
        if is_hetatm {
            res.hetatm = true;
        }
        if res.res_name.is_empty() {
            res.res_name = res_name;
        }

        res.atoms.insert(kind, alt_loc, atom);
    }

    let mut protein = Protein::new();
    let mut stats = ParseStats {
        residues_total: order.len(),
        reader: Some(crate::core::input::StructureReader::Pdb),
        model,
        ..Default::default()
    };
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
        let [n, ca, c, o] = res.atoms.select();
        let ca = match ca {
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
            n.map(|a| a.b).unwrap_or(f32::NAN),
            ca.b,
            c.map(|a| a.b).unwrap_or(f32::NAN),
            o.map(|a| a.b).unwrap_or(f32::NAN),
        ];
        probe.record_residue(&backbone_b, &mut acc, ca.b);

        push_atom_or_nan(
            &mut protein.n_x,
            &mut protein.n_y,
            &mut protein.n_z,
            n.is_some(),
            n,
        );
        if n.is_none() {
            stats.missing_n += 1;
        }

        push_atom_or_nan(
            &mut protein.c_x,
            &mut protein.c_y,
            &mut protein.c_z,
            c.is_some(),
            c,
        );
        if c.is_none() {
            stats.missing_c += 1;
        }

        push_atom_or_nan(
            &mut protein.o_x,
            &mut protein.o_y,
            &mut protein.o_z,
            o.is_some(),
            o,
        );
        if o.is_none() {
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

    normalize_by_ca(&mut protein)?;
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
                .map(|b| {
                    if b.is_finite() {
                        b * verdict.scale
                    } else {
                        f32::NAN
                    }
                })
                .collect(),
        ),
        BColumnKind::BFactor | BColumnKind::Absent => None,
    };
    ConfidenceProvenance::from_probe(source, probe, verdict)
}

fn decode_pdb_residue_number(field: &str) -> Option<i32> {
    if let Ok(value) = field.parse() {
        return Some(value);
    }
    if field.len() != 4 {
        return None;
    }
    let first = *field.as_bytes().first()?;
    let block = 36i32.pow(3);
    let base = match first {
        b'A'..=b'Z' if !field.bytes().any(|c| c.is_ascii_lowercase()) => 10_000 - 10 * block,
        b'a'..=b'z' if !field.bytes().any(|c| c.is_ascii_uppercase()) => 10_000 + 16 * block,
        _ => return None,
    };
    i32::from_str_radix(field, 36)
        .ok()
        .map(|value| value + base)
}

fn slice_trim<'a>(line: &'a str, start: usize, end: usize) -> &'a str {
    if line.len() < end {
        ""
    } else {
        line[start..end].trim()
    }
}

fn push_atom_or_nan(
    xs: &mut Vec<f32>,
    ys: &mut Vec<f32>,
    zs: &mut Vec<f32>,
    present: bool,
    atom: Option<Atom>,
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

pub(crate) fn normalize_by_ca(protein: &mut Protein) -> Result<()> {
    if protein.n_res == 0 {
        return Ok(());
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
    anyhow::ensure!(
        [mean_x, mean_y, mean_z].into_iter().all(f32::is_finite),
        "coordinate center exceeds f32 range"
    );
    protein.center_offset = [mean_x, mean_y, mean_z];

    center_coords(&mut protein.ca_x, mean_x)?;
    center_coords(&mut protein.ca_y, mean_y)?;
    center_coords(&mut protein.ca_z, mean_z)?;
    center_coords(&mut protein.n_x, mean_x)?;
    center_coords(&mut protein.n_y, mean_y)?;
    center_coords(&mut protein.n_z, mean_z)?;
    center_coords(&mut protein.c_x, mean_x)?;
    center_coords(&mut protein.c_y, mean_y)?;
    center_coords(&mut protein.c_z, mean_z)?;
    center_coords(&mut protein.o_x, mean_x)?;
    center_coords(&mut protein.o_y, mean_y)?;
    center_coords(&mut protein.o_z, mean_z)?;
    Ok(())
}

fn center_coords(coords: &mut [f32], mean: f32) -> Result<()> {
    for value in coords.iter_mut() {
        *value -= mean;
        anyhow::ensure!(
            !value.is_infinite(),
            "centered coordinate exceeds f32 range"
        );
    }
    Ok(())
}
