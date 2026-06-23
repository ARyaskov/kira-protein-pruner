//! CLI args for the `per-residue-batch` subcommand: process many PDB inputs
//! in a single Rust process to avoid per-protein subprocess overhead.

use clap::Parser;
use std::path::PathBuf;

#[derive(Parser)]
pub struct PerResidueBatchArgs {
    /// Path to a text file listing one PDB / mmCIF file path per line.  Lines
    /// beginning with `#` are treated as comments.  Both plain `.pdb` /
    /// `.cif` and gzipped `.pdb.gz` / `.cif.gz` files are accepted.
    #[arg(long)]
    pub input_list: PathBuf,

    /// Output TSV path.  All proteins are concatenated; the header is
    /// emitted once at the top.  The `protein_id` column contains the input
    /// file stem (no extension, no `.gz`).
    #[arg(long)]
    pub output_tsv: PathBuf,

    /// Approximate Brandes betweenness via random source-node sampling.
    /// `0` (default) → exact (every vertex is a source); a positive value
    /// `k` samples `k` source vertices per protein and scales the result.
    /// `k = 300` is the sweet spot on AlphaFold-sized proteins:
    /// 3–10× faster than exact, Spearman ρ ≥ 0.96 with exact ranks.
    #[arg(long, default_value_t = 0)]
    pub betweenness_samples: usize,

    /// Number of worker threads.  Defaults to the number of CPU cores.
    /// Set to 1 for sequential / debugging.
    #[arg(long, default_value_t = 0)]
    pub workers: usize,

    /// Skip proteins whose decompressed structure file exceeds this size
    /// in bytes (default ≈ 5 MB ≈ 25 000 residues).  Set to 0 to disable.
    #[arg(long, default_value_t = 5_000_000)]
    pub max_input_bytes: u64,

    /// Print one progress line every N proteins (default 200).
    #[arg(long, default_value_t = 200)]
    pub progress_every: usize,
}
