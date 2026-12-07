use anyhow::Result;
use clap::{Parser, Subcommand};
use std::time::Instant;

use kira_protein_pruner::cli::args::*;
use kira_protein_pruner::cli::commands::*;

#[derive(Parser)]
#[command(name = "kira-protein-pruner")]
#[command(about = "High-performance protein analysis tools")]
#[command(version, author)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    #[command(about = "Run PDB/mmCIF pruner pipeline")]
    Run(Box<RunArgs>),
    #[command(
        name = "per-residue-batch",
        about = "Extract per-residue features for many proteins in one process \
                 (eliminates per-protein subprocess overhead; supports .pdb.gz \
                 inputs and approximate Brandes betweenness via --betweenness-samples)"
    )]
    PerResidueBatch(PerResidueBatchArgs),
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    let start = Instant::now();

    let result = match cli.command {
        Commands::Run(args) => cmd_run(*args),
        Commands::PerResidueBatch(args) => cmd_per_residue_batch(args),
    };

    if std::env::var("KIRA_BT_TIMING").is_ok() {
        let elapsed = start.elapsed();
        eprintln!("Total time: {:.3}s", elapsed.as_secs_f64());
    }

    result
}
