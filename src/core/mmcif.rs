use crate::core::cif_tables::starts_with_ascii;
use anyhow::{Context, Result};
use kira_mmcif::{AtomName, MmCifError, ReadOptions, read_mmcif_from};
use memmap2::Mmap;
use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

use crate::core::atom_selection::{Atom, BackboneAtom, Conformers};
use crate::core::confidence::{
    BColumnProbe, ConfidenceSource, ProbeAccumulator, line_names_experiment, line_names_predictor,
};
use crate::core::input::{StructureReader, is_gzip, open_source};
use crate::core::pdb::apply_b_column_verdict;
use crate::core::{ParseStats, Protein};

pub fn load_mmcif<P: AsRef<Path>>(path: P) -> Result<(Protein, ParseStats)> {
    load_mmcif_with(path, ConfidenceSource::Auto)
}

/// Like [`load_mmcif`], with an explicit rule for `B_iso_or_equiv`
/// (see `core::confidence`).
/// Which mmCIF reader to use, fixed once per process by the CLI.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum MmcifParser {
    /// The full `kira-mmcif` reader; if it rejects the file, the
    /// `_atom_site` reader takes over in memory.
    #[default]
    Auto,
    /// The full reader only. A file it rejects is an error.
    Full,
    /// The `_atom_site` reader only. Faster on large files and the
    /// reference for the fallback path.
    AtomSite,
}

impl std::str::FromStr for MmcifParser {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s.trim().to_ascii_lowercase().as_str() {
            "auto" => Ok(MmcifParser::Auto),
            "full" => Ok(MmcifParser::Full),
            "atom-site" | "atom_site" | "fast" => Ok(MmcifParser::AtomSite),
            other => Err(format!(
                "unknown mmCIF parser '{other}' (expected auto, full or atom-site)"
            )),
        }
    }
}

impl std::fmt::Display for MmcifParser {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            MmcifParser::Auto => "auto",
            MmcifParser::Full => "full",
            MmcifParser::AtomSite => "atom-site",
        })
    }
}

static PARSER: std::sync::OnceLock<MmcifParser> = std::sync::OnceLock::new();

/// Fixes the reader for this process. The first caller wins.
pub fn set_parser(parser: MmcifParser) {
    let _ = PARSER.set(parser);
}

pub fn parser() -> MmcifParser {
    PARSER.get().copied().unwrap_or_default()
}

pub fn load_mmcif_with<P: AsRef<Path>>(
    path: P,
    source: ConfidenceSource,
) -> Result<(Protein, ParseStats)> {
    load_mmcif_with_parser(path.as_ref(), source, parser())
}

pub(crate) fn load_mmcif_with_parser(
    path: &Path,
    source: ConfidenceSource,
    selected_parser: MmcifParser,
) -> Result<(Protein, ParseStats)> {
    match selected_parser {
        MmcifParser::AtomSite => return load_mmcif_atom_site(path, source),
        MmcifParser::Full => {}
        MmcifParser::Auto => {}
    }
    let structure = match read_mmcif_from(open_source(path)?, &ReadOptions::default()) {
        Ok(parsed) => parsed.structure,
        Err(
            err @ (MmCifError::Parse(_)
            | MmCifError::InvalidChainId(_)
            | MmCifError::MissingField(_)),
        ) if selected_parser == MmcifParser::Auto => {
            // The full reader could not take the file; the `_atom_site`
            // reader works from the bytes in memory and needs nothing
            // outside that loop.
            if crate::core::stats::enabled() {
                eprintln!("mmcif: full reader failed ({err}), using the atom-site reader");
            }
            return load_mmcif_atom_site(path, source).with_context(|| {
                format!(
                    "read mmCIF {} (atom-site reader after: {err})",
                    path.display()
                )
            });
        }
        Err(err) => {
            return Err(anyhow::Error::from(err))
                .with_context(|| format!("read mmCIF {}", path.display()));
        }
    };
    let model = structure.models.first().context("mmCIF missing model")?;
    // kira-mmcif keeps the first entry for each atom name. Re-read the atom
    // loop with all conformers available when an alternate was retained.
    if model
        .chains
        .iter()
        .flat_map(|chain| &chain.residues)
        .flat_map(|residue| &residue.atoms)
        .any(|atom| atom.altloc.is_some())
    {
        return load_mmcif_atom_site(path, source)
            .context("select alternate locations from the mmCIF atom loop");
    }

    let mut protein = Protein::new();
    let mut stats = ParseStats {
        residues_total: model.chains.iter().map(|chain| chain.residues.len()).sum(),
        reader: Some(StructureReader::MmcifFull),
        model: Some(model.num),
        ..Default::default()
    };
    let (predictor_metadata, experimental_metadata) = mmcif_scan_metadata(path);
    let mut probe = BColumnProbe {
        predictor_metadata,
        experimental_metadata,
        ..Default::default()
    };
    let mut acc = ProbeAccumulator::new();

    for (chain_idx, chain) in model.chains.iter().enumerate() {
        if chain_idx >= 256 {
            return Err(anyhow::anyhow!(
                "mmCIF contains more than 256 distinct chains; raise Protein::chain_id width to u16"
            ));
        }
        let chain_id = chain_id_to_ascii(chain_idx as u8);
        // Author label: what PyMOL/ChimeraX/SIFTS use; falls back to the
        // entity-based label_asym_id when the file has no auth column.
        let auth_label = if chain.auth_id.is_empty() {
            chain.id.as_str().to_string()
        } else {
            chain.auth_id.as_str().to_string()
        };
        protein.chain_labels.push(auth_label);
        protein.label_chains.push(chain.id.as_str().to_owned());
        for residue in &chain.residues {
            let mut n = None;
            let mut ca = None;
            let mut c = None;
            let mut o = None;

            for atom in &residue.atoms {
                crate::core::input::validate_coordinates(
                    [atom.x, atom.y, atom.z],
                    model.num,
                    chain.id.as_str(),
                    residue.auth_seq_id.or(residue.seq_id).unwrap_or_default(),
                    residue.ins_code,
                    atom.name.as_str(),
                )?;
                match atom.name {
                    AtomName::N => n = Some(atom),
                    AtomName::CA => ca = Some(atom),
                    AtomName::C => c = Some(atom),
                    AtomName::O => o = Some(atom),
                    // CB/OXT only appear under `AtomSet::BackboneCb*`.
                    _ => {}
                }
            }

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
            protein.b_factor.push(ca.b_factor);
            let backbone_b = [
                n.map(|a| a.b_factor).unwrap_or(f32::NAN),
                ca.b_factor,
                c.map(|a| a.b_factor).unwrap_or(f32::NAN),
                o.map(|a| a.b_factor).unwrap_or(f32::NAN),
            ];
            probe.record_residue(&backbone_b, &mut acc, ca.b_factor);

            push_atom_or_nan(&mut protein.n_x, &mut protein.n_y, &mut protein.n_z, n);
            if n.is_none() {
                stats.missing_n += 1;
            }

            push_atom_or_nan(&mut protein.c_x, &mut protein.c_y, &mut protein.c_z, c);
            if c.is_none() {
                stats.missing_c += 1;
            }

            push_atom_or_nan(&mut protein.o_x, &mut protein.o_y, &mut protein.o_z, o);
            if o.is_none() {
                stats.missing_o += 1;
            }

            // `comp_id` is the name as written; the shared table resolves
            // modified components and force-field spellings that the
            // reader's own parent relation does not know.
            let aa = crate::core::residues::aa_index(residue.comp_id.as_str()).unwrap_or(20);
            if aa == 20 {
                stats.unknown_residue += 1;
            }
            if residue.het {
                stats.hetatm_residues += 1;
            }
            protein.aa.push(aa);
            protein.chain_id.push(chain_id);
            // auth_seq_id is the literature numbering; label_seq_id is the
            // entity-internal one. Prefer the former, fall back to the latter,
            // and finally to the running index so the vector stays aligned.
            let auth_seq = residue
                .auth_seq_id
                .or(residue.seq_id)
                .unwrap_or(protein.aa.len() as i32);
            protein.res_seq.push(auth_seq);
            protein.label_seq.push(residue.seq_id);
            protein.ins_code.push(residue.ins_code.unwrap_or(b' '));
        }
    }

    protein.n_res = protein.aa.len();
    stats.residues_kept = protein.n_res;

    probe.finish(&acc);
    stats.confidence = apply_b_column_verdict(&mut protein, source, &probe);

    crate::core::pdb::normalize_by_ca(&mut protein)?;
    protein.populate_cb();

    protein.check_invariants()?;
    Ok((protein, stats))
}

/// Scans the metadata part of an mmCIF file (everything before the first
/// `_atom_site` data row) and returns `(names_predictor, names_experiment)`.
/// Only data-item lines (starting with `_`) and text-field lines (starting
/// with `;`) are examined, so a chain or ligand name inside `_atom_site`
/// cannot trigger either flag. The scan stops at the first atom row; the
/// byte cap only guards against pathological files.
fn mmcif_scan_metadata(path: &Path) -> (bool, bool) {
    const SCAN_LIMIT: u64 = 64 * 1024 * 1024;
    let Ok(file) = open_source(path) else {
        return (false, false);
    };
    let reader = BufReader::new(file.take(SCAN_LIMIT));
    let mut in_atom_site = false;
    let mut predictor = false;
    let mut experiment = false;
    for line in reader.lines() {
        let Ok(line) = line else { break };
        let t = line.trim_start();
        if starts_with_ascii(t, "_atom_site.") {
            in_atom_site = true;
            continue;
        }
        if in_atom_site && (t.starts_with("ATOM") || t.starts_with("HETATM")) {
            break;
        }
        if t.starts_with('_') || t.starts_with(';') {
            if !predictor && line_names_predictor(t) {
                predictor = true;
            }
            if !experiment && line_names_experiment(t) {
                experiment = true;
            }
            if predictor && experiment {
                break;
            }
        }
    }
    (predictor, experiment)
}

/// Reads only the `_atom_site` loop, plus the metadata scan the confidence
/// probe needs. Files above 8 MB are memory-mapped.
fn load_mmcif_atom_site(path: &Path, source: ConfidenceSource) -> Result<(Protein, ParseStats)> {
    let metadata =
        std::fs::metadata(path).with_context(|| format!("stat mmCIF {}", path.display()))?;
    let use_mmap = !is_gzip(path) && metadata.len() > 8 * 1024 * 1024;
    if use_mmap {
        let file = File::open(path).with_context(|| format!("open mmCIF {}", path.display()))?;
        let mmap = unsafe { Mmap::map(&file).context("mmap mmCIF")? };
        parse_mmcif_bytes(&mmap, source)
    } else {
        parse_mmcif_reader(open_source(path)?, source)
    }
}

fn parse_mmcif_bytes(bytes: &[u8], source: ConfidenceSource) -> Result<(Protein, ParseStats)> {
    let mut predictor_metadata = false;
    let mut experimental_metadata = false;
    let mut in_loop = false;
    let mut collecting_cols = false;
    let mut loop_is_atom_site = false;
    let mut cols: Vec<&str> = Vec::new();
    let mut row_tokens: Vec<&str> = Vec::new();

    let mut col_group = None;
    let mut col_atom = None;
    let mut col_comp = None;
    let mut col_chain = None;
    let mut col_seq = None;
    let mut col_x = None;
    let mut col_y = None;
    let mut col_z = None;
    let mut col_alt = None;
    let mut col_model = None;
    let mut col_b = None;
    let mut col_occupancy = None;
    let mut col_auth_seq = None;
    let mut col_auth_chain = None;
    let mut col_ins = None;

    let mut chain_map: HashMap<String, u8> = HashMap::new();
    let mut chain_labels: Vec<String> = Vec::new();
    let mut label_chains: Vec<String> = Vec::new();
    let mut chain_order: Vec<u8> = Vec::new();
    let mut residues: HashMap<u8, BTreeMap<i32, ResidueAccum>> = HashMap::new();
    let mut stats = ParseStats {
        reader: Some(StructureReader::MmcifAtomSite),
        ..Default::default()
    };

    let mut start = 0usize;
    while start <= bytes.len() {
        let end = bytes[start..]
            .iter()
            .position(|b| *b == b'\n')
            .map(|pos| start + pos)
            .unwrap_or(bytes.len());
        let line_bytes = &bytes[start..end];
        start = end + 1;
        let line = std::str::from_utf8(line_bytes).unwrap_or("");
        let trimmed = line.trim_end();

        if !loop_is_atom_site && (trimmed.starts_with('_') || trimmed.starts_with(';')) {
            if !predictor_metadata && line_names_predictor(trimmed) {
                predictor_metadata = true;
            }
            if !experimental_metadata && line_names_experiment(trimmed) {
                experimental_metadata = true;
            }
        }

        if starts_with_ascii(trimmed, "loop_") {
            in_loop = true;
            collecting_cols = true;
            loop_is_atom_site = false;
            cols.clear();
            row_tokens.clear();
            continue;
        }

        if in_loop && collecting_cols {
            if trimmed.starts_with('_') {
                if starts_with_ascii(trimmed, "_atom_site.") {
                    loop_is_atom_site = true;
                    cols.push(trimmed);
                }
                continue;
            } else {
                collecting_cols = false;
                if loop_is_atom_site {
                    let (group, atom, comp, chain, seq, x, y, z, alt, model, b, occupancy, auth) =
                        map_atom_site_columns(&cols)?;
                    col_auth_seq = auth.seq;
                    col_auth_chain = auth.chain;
                    col_ins = auth.ins;
                    col_group = Some(group);
                    col_atom = Some(atom);
                    col_comp = Some(comp);
                    col_chain = Some(chain);
                    col_seq = Some(seq);
                    col_x = Some(x);
                    col_y = Some(y);
                    col_z = Some(z);
                    col_alt = alt;
                    col_model = model;
                    col_b = b;
                    col_occupancy = occupancy;
                }
            }
        }

        if in_loop {
            if loop_is_atom_site {
                if is_loop_terminator(trimmed) {
                    break;
                }
                if !trimmed.is_empty() && !trimmed.starts_with('#') {
                    if trimmed.starts_with(';') {
                        return Err(anyhow::anyhow!("unsupported multiline token in atom_site"));
                    }
                    tokenize_cif_line_view(trimmed, &mut row_tokens)?;
                    let row_len = cols.len();
                    while row_tokens.len() >= row_len && row_len > 0 {
                        let row = &row_tokens[..row_len];
                        let (
                            col_group,
                            col_atom,
                            col_comp,
                            col_chain,
                            col_seq,
                            col_x,
                            col_y,
                            col_z,
                        ) = match (
                            col_group, col_atom, col_comp, col_chain, col_seq, col_x, col_y, col_z,
                        ) {
                            (
                                Some(group),
                                Some(atom),
                                Some(comp),
                                Some(chain),
                                Some(seq),
                                Some(x),
                                Some(y),
                                Some(z),
                            ) => (group, atom, comp, chain, seq, x, y, z),
                            _ => return Err(anyhow::anyhow!("missing _atom_site columns")),
                        };
                        process_atom_site_row(
                            row,
                            col_group,
                            col_atom,
                            col_comp,
                            col_chain,
                            col_seq,
                            col_x,
                            col_y,
                            col_z,
                            col_alt,
                            col_model,
                            col_b,
                            col_occupancy,
                            AuthColumns {
                                seq: col_auth_seq,
                                chain: col_auth_chain,
                                ins: col_ins,
                            },
                            &mut chain_map,
                            &mut chain_labels,
                            &mut label_chains,
                            &mut chain_order,
                            &mut residues,
                            &mut stats,
                        )?;
                        row_tokens.drain(..row_len);
                    }
                }
            } else if is_loop_terminator(trimmed) {
                if starts_with_ascii(trimmed, "loop_") {
                    in_loop = true;
                    collecting_cols = true;
                    loop_is_atom_site = false;
                    cols.clear();
                    row_tokens.clear();
                } else {
                    in_loop = false;
                }
            }
        }
    }

    if residues.is_empty() {
        return Err(anyhow::anyhow!("mmCIF missing _atom_site loop"));
    }

    let mut protein = Protein::new();
    let mut probe = BColumnProbe {
        predictor_metadata,
        experimental_metadata,
        ..Default::default()
    };
    let mut acc = ProbeAccumulator::new();
    for chain_id in chain_order {
        if let Some(chain_residues) = residues.get(&chain_id) {
            for (seq_id, res) in chain_residues {
                stats.residues_total += 1;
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

                push_atom_or_nan_sel(&mut protein.n_x, &mut protein.n_y, &mut protein.n_z, n);
                if n.is_none() {
                    stats.missing_n += 1;
                }

                push_atom_or_nan_sel(&mut protein.c_x, &mut protein.c_y, &mut protein.c_z, c);
                if c.is_none() {
                    stats.missing_c += 1;
                }

                push_atom_or_nan_sel(&mut protein.o_x, &mut protein.o_y, &mut protein.o_z, o);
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
                protein.chain_id.push(chain_id);
                protein.res_seq.push(res.auth_seq.unwrap_or(*seq_id));
                protein.label_seq.push(Some(*seq_id));
                protein.ins_code.push(res.ins_code);
            }
        }
    }

    protein.chain_labels = chain_labels;
    protein.label_chains = label_chains;
    protein.n_res = protein.aa.len();
    stats.residues_kept = protein.n_res;

    probe.finish(&acc);
    stats.confidence = apply_b_column_verdict(&mut protein, source, &probe);

    crate::core::pdb::normalize_by_ca(&mut protein)?;
    protein.populate_cb();

    protein.check_invariants()?;
    Ok((protein, stats))
}

/// Streaming reader path: previously contained a ~400-line clone of
/// `parse_mmcif_bytes` operating on owned `String` tokens instead of
/// borrowed `&str` views. We now read the file into memory and delegate
/// to `parse_mmcif_bytes`. For files large enough that this matters, the
/// memory-mapped path in `load_mmcif_fast` is preferred anyway.
fn parse_mmcif_reader<R: BufRead>(
    mut reader: R,
    source: ConfidenceSource,
) -> Result<(Protein, ParseStats)> {
    let mut buf = Vec::new();
    reader.read_to_end(&mut buf).context("read mmCIF stream")?;
    parse_mmcif_bytes(&buf, source)
}

fn map_atom_site_columns(
    cols: &[&str],
) -> Result<(
    usize,
    usize,
    usize,
    usize,
    usize,
    usize,
    usize,
    usize,
    Option<usize>,
    Option<usize>,
    Option<usize>,
    Option<usize>,
    AuthColumns,
)> {
    let mut group = None;
    let mut atom = None;
    let mut comp = None;
    let mut chain = None;
    let mut seq = None;
    let mut x = None;
    let mut y = None;
    let mut z = None;
    let mut alt = None;
    let mut model = None;
    let mut b = None;
    let mut occupancy = None;
    let mut auth = AuthColumns::default();
    for (idx, col) in cols.iter().enumerate() {
        match col.to_ascii_lowercase().as_str() {
            "_atom_site.group_pdb" => group = Some(idx),
            "_atom_site.label_atom_id" => atom = Some(idx),
            "_atom_site.label_comp_id" => comp = Some(idx),
            "_atom_site.label_asym_id" => chain = Some(idx),
            "_atom_site.label_seq_id" => seq = Some(idx),
            "_atom_site.cartn_x" => x = Some(idx),
            "_atom_site.cartn_y" => y = Some(idx),
            "_atom_site.cartn_z" => z = Some(idx),
            "_atom_site.label_alt_id" => alt = Some(idx),
            "_atom_site.pdbx_pdb_model_num" => model = Some(idx),
            "_atom_site.b_iso_or_equiv" => b = Some(idx),
            "_atom_site.occupancy" => occupancy = Some(idx),
            "_atom_site.auth_seq_id" => auth.seq = Some(idx),
            "_atom_site.auth_asym_id" => auth.chain = Some(idx),
            "_atom_site.pdbx_pdb_ins_code" => auth.ins = Some(idx),
            _ => {}
        }
    }
    Ok((
        group.ok_or_else(|| anyhow::anyhow!("missing _atom_site.group_PDB"))?,
        atom.ok_or_else(|| anyhow::anyhow!("missing _atom_site.label_atom_id"))?,
        comp.ok_or_else(|| anyhow::anyhow!("missing _atom_site.label_comp_id"))?,
        chain.ok_or_else(|| anyhow::anyhow!("missing _atom_site.label_asym_id"))?,
        seq.ok_or_else(|| anyhow::anyhow!("missing _atom_site.label_seq_id"))?,
        x.ok_or_else(|| anyhow::anyhow!("missing _atom_site.Cartn_x"))?,
        y.ok_or_else(|| anyhow::anyhow!("missing _atom_site.Cartn_y"))?,
        z.ok_or_else(|| anyhow::anyhow!("missing _atom_site.Cartn_z"))?,
        alt,
        model,
        b,
        occupancy,
        auth,
    ))
}

/// Column indices of the author-numbering items, all optional in the
/// dictionary.
#[derive(Debug, Clone, Copy, Default)]
struct AuthColumns {
    seq: Option<usize>,
    chain: Option<usize>,
    ins: Option<usize>,
}

fn process_atom_site_row(
    row: &[&str],
    col_group: usize,
    col_atom: usize,
    col_comp: usize,
    col_chain: usize,
    col_seq: usize,
    col_x: usize,
    col_y: usize,
    col_z: usize,
    col_alt: Option<usize>,
    col_model: Option<usize>,
    col_b: Option<usize>,
    col_occupancy: Option<usize>,
    auth: AuthColumns,
    chain_map: &mut HashMap<String, u8>,
    chain_labels: &mut Vec<String>,
    label_chains: &mut Vec<String>,
    chain_order: &mut Vec<u8>,
    residues: &mut HashMap<u8, BTreeMap<i32, ResidueAccum>>,
    stats: &mut ParseStats,
) -> Result<()> {
    let group = row.get(col_group).copied().unwrap_or("");
    let is_hetatm = group == "HETATM";
    if group != "ATOM" && !is_hetatm {
        return Ok(());
    }
    let model = col_model
        .and_then(|idx| row.get(idx))
        .and_then(|value| value.parse::<i32>().ok())
        .unwrap_or(1);
    if *stats.model.get_or_insert(model) != model {
        return Ok(());
    }
    let alt_byte = col_alt
        .and_then(|idx| row.get(idx))
        .filter(|value| **value != "." && **value != "?")
        .and_then(|value| value.bytes().next())
        .unwrap_or(b' ');

    let atom_name = row.get(col_atom).copied().unwrap_or("");
    let atom_kind = match atom_name {
        "N" => BackboneAtom::N,
        "CA" => BackboneAtom::Ca,
        "C" => BackboneAtom::C,
        "O" => BackboneAtom::O,
        _ => return Ok(()),
    };
    let res_name = row.get(col_comp).copied().unwrap_or("");
    // A HETATM row is kept only for an amino-acid component; the numeric
    // `label_seq_id` test below then confirms it sits in the polymer.
    if is_hetatm && !crate::core::residues::is_amino_acid(res_name) {
        return Ok(());
    }
    let chain_label = row.get(col_chain).copied().unwrap_or("");
    let seq_id = row.get(col_seq).copied().unwrap_or("").parse::<i32>().ok();
    let (x, y, z) = match (
        row.get(col_x).copied().unwrap_or("").parse::<f32>(),
        row.get(col_y).copied().unwrap_or("").parse::<f32>(),
        row.get(col_z).copied().unwrap_or("").parse::<f32>(),
    ) {
        (Ok(x), Ok(y), Ok(z)) => (x, y, z),
        _ => return Ok(()),
    };
    let seq_id = match seq_id {
        Some(value) => value,
        None => return Ok(()),
    };
    let auth_seq = auth
        .seq
        .and_then(|idx| row.get(idx))
        .and_then(|value| value.parse::<i32>().ok());
    let insertion = auth
        .ins
        .and_then(|idx| row.get(idx))
        .filter(|value| **value != "." && **value != "?")
        .and_then(|value| value.bytes().next());
    crate::core::input::validate_coordinates(
        [x, y, z],
        model,
        chain_label,
        auth_seq.unwrap_or(seq_id),
        insertion,
        atom_name,
    )?;
    let b = col_b
        .and_then(|idx| row.get(idx).copied())
        .and_then(|v| v.parse::<f32>().ok())
        .unwrap_or(f32::NAN);

    let chain_id = if let Some(&chain_id) = chain_map.get(chain_label) {
        chain_id
    } else {
        let count = chain_map.len();
        if count >= 256 {
            return Err(anyhow::anyhow!(
                "mmCIF contains more than 256 distinct chains; raise Protein::chain_id width to u16"
            ));
        }
        let chain_id = count as u8;
        chain_map.insert(chain_label.to_string(), chain_id);
        chain_order.push(chain_id);
        // Author chain label, falling back to label_asym_id.
        let auth_chain = auth
            .chain
            .and_then(|idx| row.get(idx).copied())
            .filter(|v| *v != "." && *v != "?")
            .unwrap_or(chain_label);
        chain_labels.push(auth_chain.to_string());
        label_chains.push(chain_label.to_owned());
        chain_id
    };

    let chain_entry = residues.entry(chain_id).or_insert_with(BTreeMap::new);
    let entry = chain_entry
        .entry(seq_id)
        .or_insert_with(ResidueAccum::default);
    if is_hetatm {
        entry.hetatm = true;
    }
    if entry.res_name.is_empty() {
        entry.res_name = res_name.to_string();
        entry.auth_seq = auth_seq;
        entry.ins_code = insertion.unwrap_or(b' ');
    }
    let occupancy = col_occupancy
        .and_then(|idx| row.get(idx))
        .and_then(|value| value.parse::<f32>().ok())
        .filter(|value| value.is_finite())
        .unwrap_or(1.0);
    entry.atoms.insert(
        atom_kind,
        alt_byte,
        Atom {
            x,
            y,
            z,
            b,
            occupancy,
        },
    );
    Ok(())
}

fn tokenize_cif_line_view<'a>(line: &'a str, out: &mut Vec<&'a str>) -> Result<()> {
    let mut i = 0usize;
    let bytes = line.as_bytes();
    while i < bytes.len() {
        if bytes[i].is_ascii_whitespace() {
            i += 1;
            continue;
        }
        if bytes[i] == b'\'' || bytes[i] == b'"' {
            let quote = bytes[i];
            let start = i + 1;
            i += 1;
            while i < bytes.len() && bytes[i] != quote {
                i += 1;
            }
            let end = i.min(bytes.len());
            out.push(&line[start..end]);
            i += 1;
            continue;
        }
        let start = i;
        while i < bytes.len() && !bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        out.push(&line[start..i]);
    }
    Ok(())
}

#[derive(Debug, Default)]
struct ResidueAccum {
    res_name: String,
    /// Any atom of the residue came from a HETATM row.
    hetatm: bool,
    atoms: Conformers,
    auth_seq: Option<i32>,
    ins_code: u8,
}

fn is_loop_terminator(line: &str) -> bool {
    let t = line.trim_start();
    t.is_empty()
        || t.starts_with('#')
        || starts_with_ascii(t, "loop_")
        || starts_with_ascii(t, "data_")
        || starts_with_ascii(t, "stop_")
        || t.starts_with('_')
}

fn chain_id_to_ascii(idx: u8) -> u8 {
    idx
}

fn push_atom_or_nan(
    xs: &mut Vec<f32>,
    ys: &mut Vec<f32>,
    zs: &mut Vec<f32>,
    atom: Option<&kira_mmcif::Atom>,
) {
    if let Some(atom) = atom {
        xs.push(atom.x);
        ys.push(atom.y);
        zs.push(atom.z);
    } else {
        xs.push(f32::NAN);
        ys.push(f32::NAN);
        zs.push(f32::NAN);
    }
}

fn push_atom_or_nan_sel(
    xs: &mut Vec<f32>,
    ys: &mut Vec<f32>,
    zs: &mut Vec<f32>,
    atom: Option<Atom>,
) {
    if let Some(atom) = atom {
        xs.push(atom.x);
        ys.push(atom.y);
        zs.push(atom.z);
    } else {
        xs.push(f32::NAN);
        ys.push(f32::NAN);
        zs.push(f32::NAN);
    }
}
