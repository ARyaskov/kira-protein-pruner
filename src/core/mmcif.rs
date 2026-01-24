use anyhow::{Context, Result};
use kira_mmcif::{AtomName, MmCifError, ResidueName, Structure, read_structure};
use memmap2::Mmap;
use std::collections::{BTreeMap, HashMap};
use std::fs::{File, remove_file};
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

use crate::core::{ParseStats, Protein};

pub fn load_mmcif<P: AsRef<Path>>(path: P) -> Result<(Protein, ParseStats)> {
    if std::env::var("KIRA_MMCIF_FAST").is_ok() {
        let start = std::time::Instant::now();
        match load_mmcif_fast(path.as_ref()) {
            Ok(result) => {
                if std::env::var("KIRA_PROTEIN_PRUNER_STATS").is_ok() {
                    eprintln!(
                        "mmcif_fast_parse: {:.3} ms",
                        start.elapsed().as_secs_f64() * 1000.0
                    );
                }
                return Ok(result);
            }
            Err(err) => {
                if std::env::var("KIRA_PROTEIN_PRUNER_STATS").is_ok() {
                    eprintln!("mmcif_fast_parse failed: {}", err);
                }
            }
        }
    }

    let structure = read_structure_with_fallback(path.as_ref())
        .with_context(|| format!("read mmCIF {}", path.as_ref().display()))?;
    let model = structure.models.first().context("mmCIF missing model")?;

    let mut protein = Protein::new();
    let mut stats = ParseStats::default();
    stats.residues_total = model.chains.iter().map(|chain| chain.residues.len()).sum();

    for chain in &model.chains {
        let chain_id = chain_id_to_ascii(chain.id.as_u8());
        for residue in &chain.residues {
            let mut n = None;
            let mut ca = None;
            let mut c = None;
            let mut o = None;

            for atom in &residue.atoms {
                match atom.name {
                    AtomName::N => n = Some(atom),
                    AtomName::CA => ca = Some(atom),
                    AtomName::C => c = Some(atom),
                    AtomName::O => o = Some(atom),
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
            protein.plddt.push(f32::NAN);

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

            let aa = map_residue(residue.name);
            if aa == 20 {
                stats.unknown_residue += 1;
            }
            protein.aa.push(aa);
            protein.chain_id.push(chain_id);
        }
    }

    protein.n_res = protein.aa.len();
    stats.residues_kept = protein.n_res;

    crate::core::pdb::normalize_by_ca(&mut protein);

    Ok((protein, stats))
}

fn load_mmcif_fast(path: &Path) -> Result<(Protein, ParseStats)> {
    let metadata =
        std::fs::metadata(path).with_context(|| format!("stat mmCIF {}", path.display()))?;
    let use_mmap = std::env::var("KIRA_MMCIF_MMAP").is_ok() || metadata.len() > 8 * 1024 * 1024;
    if use_mmap {
        let file = File::open(path).with_context(|| format!("open mmCIF {}", path.display()))?;
        let mmap = unsafe { Mmap::map(&file).context("mmap mmCIF")? };
        parse_mmcif_bytes(&mmap)
    } else {
        let file = File::open(path).with_context(|| format!("open mmCIF {}", path.display()))?;
        let reader = BufReader::new(file);
        parse_mmcif_reader(reader)
    }
}

fn read_structure_with_fallback(path: &Path) -> Result<Structure> {
    match read_structure(path) {
        Ok(structure) => Ok(structure),
        Err(MmCifError::Parse(_)) | Err(MmCifError::InvalidChainId(_)) => {
            let tmp_path = write_atom_site_only(path)?;
            let result = read_structure(&tmp_path)
                .with_context(|| format!("read mmCIF atom_site loop {}", tmp_path.display()));
            let _ = remove_file(&tmp_path);
            result
        }
        Err(err) => Err(err.into()),
    }
}

fn parse_mmcif_bytes(bytes: &[u8]) -> Result<(Protein, ParseStats)> {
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

    let mut chain_map: HashMap<String, u8> = HashMap::new();
    let mut chain_order: Vec<u8> = Vec::new();
    let mut residues: HashMap<u8, BTreeMap<i32, ResidueAccum>> = HashMap::new();
    let mut stats = ParseStats::default();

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

        if trimmed.starts_with("loop_") {
            in_loop = true;
            collecting_cols = true;
            loop_is_atom_site = false;
            cols.clear();
            row_tokens.clear();
            continue;
        }

        if in_loop && collecting_cols {
            if trimmed.starts_with('_') {
                if trimmed.starts_with("_atom_site.") {
                    loop_is_atom_site = true;
                    cols.push(trimmed);
                }
                continue;
            } else {
                collecting_cols = false;
                if loop_is_atom_site {
                    let (group, atom, comp, chain, seq, x, y, z, alt, model) =
                        map_atom_site_columns(&cols)?;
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
                        let row = row_tokens.drain(0..row_len).collect::<Vec<&str>>();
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
                            &row,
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
                            &mut chain_map,
                            &mut chain_order,
                            &mut residues,
                            &mut stats,
                        )?;
                    }
                }
            } else if is_loop_terminator(trimmed) {
                if trimmed.starts_with("loop_") {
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
    for chain_id in chain_order {
        if let Some(chain_residues) = residues.get(&chain_id) {
            for (seq_id, res) in chain_residues {
                stats.residues_total += 1;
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
                protein.plddt.push(f32::NAN);

                push_atom_or_nan_sel(&mut protein.n_x, &mut protein.n_y, &mut protein.n_z, res.n);
                if res.n.is_none() {
                    stats.missing_n += 1;
                }

                push_atom_or_nan_sel(&mut protein.c_x, &mut protein.c_y, &mut protein.c_z, res.c);
                if res.c.is_none() {
                    stats.missing_c += 1;
                }

                push_atom_or_nan_sel(&mut protein.o_x, &mut protein.o_y, &mut protein.o_z, res.o);
                if res.o.is_none() {
                    stats.missing_o += 1;
                }

                let aa = map_residue_str(&res.res_name);
                if aa == 20 {
                    stats.unknown_residue += 1;
                }
                protein.aa.push(aa);
                protein.chain_id.push(chain_id);
                let _ = seq_id;
            }
        }
    }

    protein.n_res = protein.aa.len();
    stats.residues_kept = protein.n_res;

    crate::core::pdb::normalize_by_ca(&mut protein);

    Ok((protein, stats))
}

fn parse_mmcif_reader<R: BufRead>(mut reader: R) -> Result<(Protein, ParseStats)> {
    let mut in_loop = false;
    let mut collecting_cols = false;
    let mut loop_is_atom_site = false;
    let mut cols: Vec<String> = Vec::new();
    let mut row_tokens: Vec<String> = Vec::new();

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

    let mut chain_map: HashMap<String, u8> = HashMap::new();
    let mut chain_order: Vec<u8> = Vec::new();
    let mut residues: HashMap<u8, BTreeMap<i32, ResidueAccum>> = HashMap::new();
    let mut stats = ParseStats::default();

    let mut line = String::new();
    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end();

        if trimmed.starts_with("loop_") {
            in_loop = true;
            collecting_cols = true;
            loop_is_atom_site = false;
            cols.clear();
            row_tokens.clear();
            continue;
        }

        if in_loop && collecting_cols {
            if trimmed.starts_with('_') {
                if trimmed.starts_with("_atom_site.") {
                    loop_is_atom_site = true;
                    cols.push(trimmed.to_string());
                }
                continue;
            } else {
                collecting_cols = false;
                if loop_is_atom_site {
                    let (group, atom, comp, chain, seq, x, y, z, alt, model) =
                        map_atom_site_columns_owned(&cols)?;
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
                    tokenize_cif_line_owned(trimmed, &mut row_tokens)?;
                    let row_len = cols.len();
                    while row_tokens.len() >= row_len && row_len > 0 {
                        let row = row_tokens.drain(0..row_len).collect::<Vec<String>>();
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
                        process_atom_site_row_owned(
                            &row,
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
                            &mut chain_map,
                            &mut chain_order,
                            &mut residues,
                            &mut stats,
                        )?;
                    }
                }
            } else if is_loop_terminator(trimmed) {
                if trimmed.starts_with("loop_") {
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
    for chain_id in chain_order {
        if let Some(chain_residues) = residues.get(&chain_id) {
            for (_seq_id, res) in chain_residues {
                stats.residues_total += 1;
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
                protein.plddt.push(f32::NAN);

                push_atom_or_nan_sel(&mut protein.n_x, &mut protein.n_y, &mut protein.n_z, res.n);
                if res.n.is_none() {
                    stats.missing_n += 1;
                }

                push_atom_or_nan_sel(&mut protein.c_x, &mut protein.c_y, &mut protein.c_z, res.c);
                if res.c.is_none() {
                    stats.missing_c += 1;
                }

                push_atom_or_nan_sel(&mut protein.o_x, &mut protein.o_y, &mut protein.o_z, res.o);
                if res.o.is_none() {
                    stats.missing_o += 1;
                }

                let aa = map_residue_str(&res.res_name);
                if aa == 20 {
                    stats.unknown_residue += 1;
                }
                protein.aa.push(aa);
                protein.chain_id.push(chain_id);
            }
        }
    }

    protein.n_res = protein.aa.len();
    stats.residues_kept = protein.n_res;

    crate::core::pdb::normalize_by_ca(&mut protein);

    Ok((protein, stats))
}

fn map_atom_site_columns_owned(
    cols: &[String],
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
    for (idx, col) in cols.iter().enumerate() {
        match col.as_str() {
            "_atom_site.group_PDB" => group = Some(idx),
            "_atom_site.label_atom_id" => atom = Some(idx),
            "_atom_site.label_comp_id" => comp = Some(idx),
            "_atom_site.label_asym_id" => chain = Some(idx),
            "_atom_site.label_seq_id" => seq = Some(idx),
            "_atom_site.Cartn_x" => x = Some(idx),
            "_atom_site.Cartn_y" => y = Some(idx),
            "_atom_site.Cartn_z" => z = Some(idx),
            "_atom_site.label_alt_id" => alt = Some(idx),
            "_atom_site.pdbx_PDB_model_num" => model = Some(idx),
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
    ))
}

fn process_atom_site_row_owned(
    row: &[String],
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
    chain_map: &mut HashMap<String, u8>,
    chain_order: &mut Vec<u8>,
    residues: &mut HashMap<u8, BTreeMap<i32, ResidueAccum>>,
    stats: &mut ParseStats,
) -> Result<()> {
    if row.get(col_group).map(|s| s.as_str()).unwrap_or("") != "ATOM" {
        return Ok(());
    }
    if let Some(idx) = col_model {
        if row.get(idx).map(|s| s.as_str()).unwrap_or("") != "1" {
            return Ok(());
        }
    }
    if let Some(idx) = col_alt {
        let alt = row.get(idx).map(|s| s.as_str()).unwrap_or("");
        if alt != "." && alt != "A" && alt != "?" {
            return Ok(());
        }
    }

    let atom_name = row.get(col_atom).map(|s| s.as_str()).unwrap_or("");
    let atom_kind = match atom_name {
        "N" => AtomKind::N,
        "CA" => AtomKind::CA,
        "C" => AtomKind::C,
        "O" => AtomKind::O,
        _ => return Ok(()),
    };
    let res_name = row.get(col_comp).map(|s| s.as_str()).unwrap_or("");
    let chain_label = row.get(col_chain).map(|s| s.as_str()).unwrap_or("");
    let seq_id = row
        .get(col_seq)
        .map(|s| s.as_str())
        .unwrap_or("")
        .parse::<i32>()
        .ok();
    let (x, y, z) = match (
        row.get(col_x)
            .map(|s| s.as_str())
            .unwrap_or("")
            .parse::<f32>(),
        row.get(col_y)
            .map(|s| s.as_str())
            .unwrap_or("")
            .parse::<f32>(),
        row.get(col_z)
            .map(|s| s.as_str())
            .unwrap_or("")
            .parse::<f32>(),
    ) {
        (Ok(x), Ok(y), Ok(z)) => (x, y, z),
        _ => return Ok(()),
    };
    let seq_id = match seq_id {
        Some(value) => value,
        None => return Ok(()),
    };

    let chain_id = if let Some(&chain_id) = chain_map.get(chain_label) {
        chain_id
    } else {
        let chain_id = chain_char_for_index(chain_map.len() as u8) as u8;
        chain_map.insert(chain_label.to_string(), chain_id);
        chain_order.push(chain_id);
        chain_id
    };

    let chain_entry = residues.entry(chain_id).or_insert_with(BTreeMap::new);
    let entry = chain_entry
        .entry(seq_id)
        .or_insert_with(ResidueAccum::default);
    if entry.res_name.is_empty() {
        entry.res_name = res_name.to_string();
    }
    let atom = AtomSel {
        alt_loc: b'A',
        x,
        y,
        z,
    };
    match atom_kind {
        AtomKind::N => pick_atom(&mut entry.n, atom),
        AtomKind::CA => pick_atom(&mut entry.ca, atom),
        AtomKind::C => pick_atom(&mut entry.c, atom),
        AtomKind::O => pick_atom(&mut entry.o, atom),
    }
    let _ = stats;
    Ok(())
}

fn tokenize_cif_line_owned(line: &str, out: &mut Vec<String>) -> Result<()> {
    let mut chars = line.chars().peekable();
    while let Some(ch) = chars.peek().copied() {
        if ch.is_whitespace() {
            chars.next();
            continue;
        }
        if ch == '\'' || ch == '"' {
            let quote = ch;
            chars.next();
            let mut token = String::new();
            while let Some(c) = chars.next() {
                if c == quote {
                    break;
                }
                token.push(c);
            }
            out.push(token);
            continue;
        }
        let mut token = String::new();
        while let Some(c) = chars.peek().copied() {
            if c.is_whitespace() {
                break;
            }
            token.push(c);
            chars.next();
        }
        if !token.is_empty() {
            out.push(token);
        }
    }
    Ok(())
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
    for (idx, col) in cols.iter().enumerate() {
        match *col {
            "_atom_site.group_PDB" => group = Some(idx),
            "_atom_site.label_atom_id" => atom = Some(idx),
            "_atom_site.label_comp_id" => comp = Some(idx),
            "_atom_site.label_asym_id" => chain = Some(idx),
            "_atom_site.label_seq_id" => seq = Some(idx),
            "_atom_site.Cartn_x" => x = Some(idx),
            "_atom_site.Cartn_y" => y = Some(idx),
            "_atom_site.Cartn_z" => z = Some(idx),
            "_atom_site.label_alt_id" => alt = Some(idx),
            "_atom_site.pdbx_PDB_model_num" => model = Some(idx),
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
    ))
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
    chain_map: &mut HashMap<String, u8>,
    chain_order: &mut Vec<u8>,
    residues: &mut HashMap<u8, BTreeMap<i32, ResidueAccum>>,
    stats: &mut ParseStats,
) -> Result<()> {
    if row.get(col_group).copied().unwrap_or("") != "ATOM" {
        return Ok(());
    }
    if let Some(idx) = col_model {
        if row.get(idx).copied().unwrap_or("") != "1" {
            return Ok(());
        }
    }
    if let Some(idx) = col_alt {
        let alt = row.get(idx).copied().unwrap_or("");
        if alt != "." && alt != "A" && alt != "?" {
            return Ok(());
        }
    }

    let atom_name = row.get(col_atom).copied().unwrap_or("");
    let atom_kind = match atom_name {
        "N" => AtomKind::N,
        "CA" => AtomKind::CA,
        "C" => AtomKind::C,
        "O" => AtomKind::O,
        _ => return Ok(()),
    };
    let res_name = row.get(col_comp).copied().unwrap_or("");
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

    let chain_id = if let Some(&chain_id) = chain_map.get(chain_label) {
        chain_id
    } else {
        let chain_id = chain_char_for_index(chain_map.len() as u8) as u8;
        chain_map.insert(chain_label.to_string(), chain_id);
        chain_order.push(chain_id);
        chain_id
    };

    let chain_entry = residues.entry(chain_id).or_insert_with(BTreeMap::new);
    let entry = chain_entry
        .entry(seq_id)
        .or_insert_with(ResidueAccum::default);
    if entry.res_name.is_empty() {
        entry.res_name = res_name.to_string();
    }
    let atom = AtomSel {
        alt_loc: b'A',
        x,
        y,
        z,
    };
    match atom_kind {
        AtomKind::N => pick_atom(&mut entry.n, atom),
        AtomKind::CA => pick_atom(&mut entry.ca, atom),
        AtomKind::C => pick_atom(&mut entry.c, atom),
        AtomKind::O => pick_atom(&mut entry.o, atom),
    }
    let _ = stats;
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

#[derive(Debug, Clone, Copy)]
enum AtomKind {
    N,
    CA,
    C,
    O,
}

#[derive(Debug, Clone, Copy)]
struct AtomSel {
    alt_loc: u8,
    x: f32,
    y: f32,
    z: f32,
}

#[derive(Debug, Default)]
struct ResidueAccum {
    res_name: String,
    n: Option<AtomSel>,
    ca: Option<AtomSel>,
    c: Option<AtomSel>,
    o: Option<AtomSel>,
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

fn map_residue_str(res_name: &str) -> u8 {
    if res_name.eq_ignore_ascii_case("ALA") {
        0
    } else if res_name.eq_ignore_ascii_case("CYS") {
        1
    } else if res_name.eq_ignore_ascii_case("ASP") {
        2
    } else if res_name.eq_ignore_ascii_case("GLU") {
        3
    } else if res_name.eq_ignore_ascii_case("PHE") {
        4
    } else if res_name.eq_ignore_ascii_case("GLY") {
        5
    } else if res_name.eq_ignore_ascii_case("HIS") {
        6
    } else if res_name.eq_ignore_ascii_case("ILE") {
        7
    } else if res_name.eq_ignore_ascii_case("LYS") {
        8
    } else if res_name.eq_ignore_ascii_case("LEU") {
        9
    } else if res_name.eq_ignore_ascii_case("MET") {
        10
    } else if res_name.eq_ignore_ascii_case("ASN") {
        11
    } else if res_name.eq_ignore_ascii_case("PRO") {
        12
    } else if res_name.eq_ignore_ascii_case("GLN") {
        13
    } else if res_name.eq_ignore_ascii_case("ARG") {
        14
    } else if res_name.eq_ignore_ascii_case("SER") {
        15
    } else if res_name.eq_ignore_ascii_case("THR") {
        16
    } else if res_name.eq_ignore_ascii_case("VAL") {
        17
    } else if res_name.eq_ignore_ascii_case("TRP") {
        18
    } else if res_name.eq_ignore_ascii_case("TYR") {
        19
    } else {
        20
    }
}

fn write_atom_site_only(path: &Path) -> Result<PathBuf> {
    let file = File::open(path).with_context(|| format!("open mmCIF {}", path.display()))?;
    let reader = BufReader::new(file);

    let mut in_loop = false;
    let mut collecting_cols = false;
    let mut loop_is_atom_site = false;
    let mut cols: Vec<String> = Vec::new();
    let mut data: Vec<String> = Vec::new();
    let mut data_tokens: Vec<String> = Vec::new();
    let mut chain_map: HashMap<String, String> = HashMap::new();
    let mut next_chain_idx: u8 = 0;
    let mut chain_col_idx: Option<usize> = None;

    for line in reader.lines() {
        let line = line?;
        let trimmed = line.trim_end();

        if trimmed.starts_with("loop_") {
            in_loop = true;
            collecting_cols = true;
            loop_is_atom_site = false;
            cols.clear();
            continue;
        }

        if in_loop && collecting_cols {
            if trimmed.starts_with('_') {
                if trimmed.starts_with("_atom_site.") {
                    loop_is_atom_site = true;
                    cols.push(trimmed.to_string());
                }
                continue;
            } else {
                collecting_cols = false;
                if loop_is_atom_site {
                    chain_col_idx = cols
                        .iter()
                        .position(|col| col == "_atom_site.label_asym_id");
                }
            }
        }

        if in_loop {
            if loop_is_atom_site {
                if is_loop_terminator(trimmed) {
                    break;
                }
                if !trimmed.is_empty() && !trimmed.starts_with('#') {
                    tokenize_cif_line(trimmed, &mut data_tokens)?;
                    let row_len = cols.len();
                    while data_tokens.len() >= row_len && row_len > 0 {
                        let mut row: Vec<String> = data_tokens.drain(0..row_len).collect();
                        if let Some(idx) = chain_col_idx {
                            if let Some(token) = row.get_mut(idx) {
                                let mapped =
                                    map_chain_id_token(token, &mut chain_map, &mut next_chain_idx)?;
                                *token = mapped;
                            }
                        }
                        data.push(row.join(" "));
                    }
                }
            } else if is_loop_terminator(trimmed) {
                if trimmed.starts_with("loop_") {
                    in_loop = true;
                    collecting_cols = true;
                    loop_is_atom_site = false;
                    cols.clear();
                    chain_col_idx = None;
                } else {
                    in_loop = false;
                }
            }
        }
    }

    if cols.is_empty() || data.is_empty() {
        return Err(anyhow::anyhow!("mmCIF missing _atom_site loop"));
    }

    let mut output = String::from("data_kira\n#\nloop_\n");
    for col in cols {
        output.push_str(&col);
        output.push('\n');
    }
    for row in data {
        output.push_str(&row);
        output.push('\n');
    }
    output.push_str("#\n");

    let mut tmp_path = std::env::temp_dir();
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    tmp_path.push(format!(
        "kira_atom_site_{}_{}.cif",
        std::process::id(),
        nanos
    ));

    let mut tmp = File::create(&tmp_path)
        .with_context(|| format!("create temp mmCIF {}", tmp_path.display()))?;
    tmp.write_all(output.as_bytes())
        .with_context(|| format!("write temp mmCIF {}", tmp_path.display()))?;

    Ok(tmp_path)
}

fn is_loop_terminator(line: &str) -> bool {
    let t = line.trim_start();
    t.is_empty()
        || t.starts_with('#')
        || t.starts_with("loop_")
        || t.starts_with("data_")
        || t.starts_with("stop_")
        || t.starts_with('_')
}

fn tokenize_cif_line(line: &str, out: &mut Vec<String>) -> Result<()> {
    let mut chars = line.chars().peekable();
    while let Some(ch) = chars.peek().copied() {
        if ch.is_whitespace() {
            chars.next();
            continue;
        }
        if ch == '\'' || ch == '"' {
            let quote = ch;
            chars.next();
            let mut token = String::new();
            while let Some(c) = chars.next() {
                if c == quote {
                    break;
                }
                token.push(c);
            }
            out.push(token);
            continue;
        }

        let mut token = String::new();
        while let Some(c) = chars.peek().copied() {
            if c.is_whitespace() {
                break;
            }
            token.push(c);
            chars.next();
        }
        if !token.is_empty() {
            out.push(token);
        }
    }
    Ok(())
}

fn map_chain_id_token(
    token: &str,
    chain_map: &mut HashMap<String, String>,
    next_chain_idx: &mut u8,
) -> Result<String> {
    if token == "." || token == "?" {
        return Ok(token.to_string());
    }
    if let Some(mapped) = chain_map.get(token) {
        return Ok(mapped.clone());
    }
    let mapped = chain_char_for_index(*next_chain_idx);
    *next_chain_idx += 1;
    let mapped = mapped.to_string();
    chain_map.insert(token.to_string(), mapped.clone());
    Ok(mapped)
}

fn chain_id_to_ascii(idx: u8) -> u8 {
    chain_char_for_index(idx) as u8
}

const CHAIN_ALPHABET: &[u8] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZ";

fn chain_char_for_index(idx: u8) -> char {
    let pos = (idx as usize) % CHAIN_ALPHABET.len();
    CHAIN_ALPHABET[pos] as char
}

fn map_residue(res_name: ResidueName) -> u8 {
    match res_name {
        ResidueName::ALA => 0,
        ResidueName::CYS => 1,
        ResidueName::ASP => 2,
        ResidueName::GLU => 3,
        ResidueName::PHE => 4,
        ResidueName::GLY => 5,
        ResidueName::HIS => 6,
        ResidueName::ILE => 7,
        ResidueName::LYS => 8,
        ResidueName::LEU => 9,
        ResidueName::MET => 10,
        ResidueName::ASN => 11,
        ResidueName::PRO => 12,
        ResidueName::GLN => 13,
        ResidueName::ARG => 14,
        ResidueName::SER => 15,
        ResidueName::THR => 16,
        ResidueName::VAL => 17,
        ResidueName::TRP => 18,
        ResidueName::TYR => 19,
        ResidueName::UNK => 20,
    }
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
    atom: Option<AtomSel>,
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
