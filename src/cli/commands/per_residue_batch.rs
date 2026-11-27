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
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use crate::cli::args::PerResidueBatchArgs;
use crate::core::load_structure;
use crate::pipeline::per_residue::{self, centrality::CentralityOptions};

pub fn cmd_per_residue_batch(args: PerResidueBatchArgs) -> Result<()> {
    super::workers::with_workers(args.workers, move || per_residue_batch(args))
}

fn per_residue_batch(args: PerResidueBatchArgs) -> Result<()> {
    let opts = CentralityOptions {
        betweenness_samples: if args.betweenness_samples > 0 {
            Some(args.betweenness_samples)
        } else {
            None
        },
    };

    let paths = read_input_list(&args.input_list)
        .with_context(|| format!("read input list {}", args.input_list.display()))?;
    eprintln!(
        "Loaded {} input paths from {}",
        paths.len(),
        args.input_list.display()
    );
    if let Some(k) = opts.betweenness_samples {
        eprintln!("Approximate Brandes: {} source samples per protein", k);
    } else {
        eprintln!("Exact Brandes betweenness (slow but precise)");
    }

    let total = paths.len();
    let progress_every = args.progress_every.max(1);
    let start = Instant::now();
    super::output::check_paths(
        [args.output_tsv.as_path()],
        paths
            .iter()
            .map(PathBuf::as_path)
            .chain([args.input_list.as_path()]),
    )?;
    let profile = crate::core::stats::enabled();
    let ((features, tsv), writes) =
        super::output::write_atomic_measured(&args.output_tsv, profile, |mut out| {
            let mut features = Duration::ZERO;
            let mut tsv = Duration::ZERO;
            let start_tsv = profile.then(Instant::now);
            per_residue::write_tsv_header(&mut out, true)?;
            if let Some(start) = start_tsv {
                tsv += start.elapsed();
            }

            let mut input_ids = super::run_inputs::InputIds::default();
            let mut done = 0;
            let mut ok = 0;
            let mut errors = 0;
            let mut total_rows = 0;
            let chunk_size = rayon::current_num_threads().max(1) * 2;
            for paths in paths.chunks(chunk_size) {
                let start_features = profile.then(Instant::now);
                let results: Vec<_> = paths
                    .par_iter()
                    .map(|path| process_one(path, &opts, args.max_input_bytes))
                    .collect();
                if let Some(start) = start_features {
                    features += start.elapsed();
                }
                for (path, result) in paths.iter().zip(results) {
                    let id = input_ids.assign(path);
                    done += 1;
                    match result {
                        Ok(rows) => {
                            let start_tsv = profile.then(Instant::now);
                            per_residue::write_tsv_rows(&mut out, &rows, Some(&id))?;
                            if let Some(start) = start_tsv {
                                tsv += start.elapsed();
                            }
                            total_rows += rows.len();
                            ok += 1;
                        }
                        Err(error) => {
                            eprintln!("skipping {}: {error:#}", path.display());
                            errors += 1;
                        }
                    }
                    if done % progress_every == 0 || done == total {
                        eprintln!("  {done:>6}/{total} ok={ok} err={errors}");
                    }
                }
            }
            eprintln!(
                "Wrote {total_rows} residue rows for {ok} proteins in {:.1}s ({errors} errors).",
                start.elapsed().as_secs_f64()
            );
            anyhow::ensure!(ok > 0 || errors == 0, "no input could be processed");
            if profile {
                let start = Instant::now();
                out.flush()?;
                tsv += start.elapsed();
            }
            Ok((features, tsv))
        })?;
    if profile {
        eprintln!(
            "per_residue_batch: features_ms={:.3} tsv_format_ms={:.3} file_write_ms={:.3}",
            features.as_secs_f64() * 1000.0,
            tsv.saturating_sub(writes).as_secs_f64() * 1000.0,
            writes.as_secs_f64() * 1000.0,
        );
    }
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
                anyhow::bail!(
                    "file exceeds max_input_bytes ({} > {})",
                    meta.len(),
                    max_bytes
                );
            }
        }
    }

    let (protein, _) = load_structure(path).with_context(|| format!("parse {}", path.display()))?;

    let stem = super::run_inputs::protein_stem(path);
    let rows = per_residue::compute_with_options(stem, &protein, opts);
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
