//! Batch per-residue feature extraction.
//!
//! Reads a list of PDB / mmCIF input paths from a text file, decompresses
//! gzipped inputs in-memory, computes per-residue features for each protein
//! in parallel with rayon, and concatenates everything to a single TSV.
//!
//! This eliminates the per-protein subprocess overhead that dominates the
//! Python `step40_run_kira_human.py` wall-clock when running on the full
//! AlphaFold human proteome (≈ 50 ms × 15 000 proteins ≈ 12 min just on
//! Windows process spawns).

use anyhow::{Context, Result};
use flate2::read::GzDecoder;
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

use crate::cli::args::PerResidueBatchArgs;
use crate::core::load_structure;
use crate::pipeline::per_residue::{self, centrality::CentralityOptions};

pub fn cmd_per_residue_batch(args: PerResidueBatchArgs) -> Result<()> {
    if args.workers > 0 {
        rayon::ThreadPoolBuilder::new()
            .num_threads(args.workers)
            .build_global()
            .ok();
    }

    let opts = CentralityOptions {
        betweenness_samples: if args.betweenness_samples > 0 {
            Some(args.betweenness_samples)
        } else {
            None
        },
    };

    let paths = read_input_list(&args.input_list)
        .with_context(|| format!("read input list {}", args.input_list.display()))?;
    eprintln!("Loaded {} input paths from {}", paths.len(), args.input_list.display());
    if let Some(k) = opts.betweenness_samples {
        eprintln!("Approximate Brandes: {} source samples per protein", k);
    } else {
        eprintln!("Exact Brandes betweenness (slow but precise)");
    }

    let done = AtomicUsize::new(0);
    let ok = AtomicUsize::new(0);
    let errors = AtomicUsize::new(0);
    let total = paths.len();

    let max_bytes = args.max_input_bytes;
    let progress_every = args.progress_every.max(1);

    let all_rows: Vec<Vec<per_residue::ResidueRow>> = paths
        .par_iter()
        .map(|path| {
            let r = process_one(path, &opts, max_bytes);
            let n = done.fetch_add(1, Ordering::Relaxed) + 1;
            match &r {
                Ok(_)  => { ok.fetch_add(1, Ordering::Relaxed); }
                Err(_) => { errors.fetch_add(1, Ordering::Relaxed); }
            }
            if n % progress_every == 0 || n == total {
                eprintln!(
                    "  {:>6}/{} ok={} err={}",
                    n, total,
                    ok.load(Ordering::Relaxed),
                    errors.load(Ordering::Relaxed),
                );
            }
            r.unwrap_or_default()
        })
        .collect();

    let final_ok = ok.load(Ordering::Relaxed);
    let final_err = errors.load(Ordering::Relaxed);
    eprintln!("\nProcessing complete: {} ok, {} errors", final_ok, final_err);

    eprintln!("Writing to {} ...", args.output_tsv.display());
    let t_write_start = Instant::now();
    let raw_file = File::create(&args.output_tsv)
        .with_context(|| format!("create output {}", args.output_tsv.display()))?;
    let mut out = BufWriter::with_capacity(8 * 1024 * 1024, raw_file);

    writeln!(
        out,
        "protein_id\tchain\tresidue_index\tauth_seq\tins_code\taa\tplddt\tphi\tpsi\tomega\tss_label\t\
         degree_8a\tneighbor_count_10a\tcb_neighbor_count_8a\t\
         hydrophobic_neighbor_count\tcharged_neighbor_count\t\
         is_core\tis_surface\tlocal_contact_density\tsap_value\trama_zone\trama_score\t\
         ca_bond_outlier\tomega_strained\tis_hydrophobic\tis_charged\t\
         betweenness\tk_core\tcycle_participation\ttls\ttls_label\tctls\tlocation_type\t\
         position_risk_tier\tis_aromatic_anchor\tbetw_pct\tis_metal_anchor"
    )?;

    let mut total_rows = 0usize;
    let mut total_proteins_written = 0usize;
    let mut line_buf = String::with_capacity(512);
    for rows in &all_rows {
        if rows.is_empty() {
            continue;
        }
        for r in rows {
            line_buf.clear();
            use std::fmt::Write as _;
            write!(
                &mut line_buf,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\n",
                r.protein_id, r.chain, r.residue_index, r.auth_seq, r.ins_code, r.aa,
                f32_or_nan(r.plddt), f32_or_nan(r.phi), f32_or_nan(r.psi), f32_or_nan(r.omega),
                r.ss_label, r.degree_8a, r.neighbor_count_10a, r.cb_neighbor_count_8a,
                r.hydrophobic_neighbor_count, r.charged_neighbor_count,
                r.is_core, r.is_surface, r.local_contact_density, r.sap_value,
                r.rama_zone, f32_or_nan(r.rama_score), r.ca_bond_outlier, r.omega_strained,
                r.is_hydrophobic, r.is_charged,
                r.betweenness, r.k_core, r.cycle_participation, r.tls, r.tls_label,
                f32_or_nan(r.ctls), r.location_type,
                r.position_risk_tier, r.is_aromatic_anchor, r.betw_pct, r.is_metal_anchor,
            ).expect("write to String cannot fail");
            out.write_all(line_buf.as_bytes())?;
            total_rows += 1;
        }
        total_proteins_written += 1;
        if total_proteins_written % 1000 == 0 {
            eprintln!(
                "  wrote {} proteins ({} rows so far, {:.1}s elapsed)",
                total_proteins_written, total_rows, t_write_start.elapsed().as_secs_f64()
            );
        }
    }
    out.flush()?;
    eprintln!(
        "Wrote {} residue rows for {} proteins in {:.1}s.",
        total_rows, final_ok, t_write_start.elapsed().as_secs_f64()
    );

    Ok(())
}

fn process_one(
    path: &Path,
    opts: &CentralityOptions,
    max_bytes: u64,
) -> Result<Vec<per_residue::ResidueRow>> {
    if max_bytes > 0 {
        if let Ok(meta) = path.metadata() {
            if meta.len() > max_bytes {
                anyhow::bail!("file exceeds max_input_bytes ({} > {})", meta.len(), max_bytes);
            }
        }
    }

    let is_gz = path
        .extension()
        .and_then(|s| s.to_str())
        .map(|s| s.eq_ignore_ascii_case("gz"))
        .unwrap_or(false);

    let work_path: PathBuf;
    let _tmp_holder;
    if is_gz {
        let bytes = std::fs::read(path)
            .with_context(|| format!("read {}", path.display()))?;
        let mut decoded = String::new();
        GzDecoder::new(&bytes[..]).read_to_string(&mut decoded)?;
        let inner_ext = path
            .file_stem()
            .and_then(|s| Path::new(s).extension())
            .and_then(|s| s.to_str())
            .unwrap_or("pdb")
            .to_string();
        let mut tmp = tempfile::Builder::new()
            .prefix("kira_input_")
            .suffix(&format!(".{}", inner_ext))
            .tempfile()?;
        tmp.write_all(decoded.as_bytes())?;
        work_path = tmp.path().to_path_buf();
        _tmp_holder = Some(tmp);
    } else {
        work_path = path.to_path_buf();
        _tmp_holder = None;
    }

    let (protein, _) = load_structure(&work_path)
        .with_context(|| format!("parse {}", path.display()))?;

    let mut stem = path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("protein")
        .to_string();
    if stem.ends_with(".pdb") || stem.ends_with(".cif") {
        stem.truncate(stem.len() - 4);
    }

    let rows = per_residue::compute_with_options(&stem, &protein, opts);
    Ok(rows)
}

fn read_input_list(list_path: &Path) -> Result<Vec<PathBuf>> {
    let f = File::open(list_path)?;
    let reader = BufReader::new(f);
    let mut out = Vec::new();
    for line in reader.lines() {
        let line = line?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        out.push(PathBuf::from(trimmed));
    }
    Ok(out)
}

fn f32_or_nan(v: f32) -> String {
    if v.is_nan() {
        "NaN".to_string()
    } else {
        format!("{:.4}", v)
    }
}
