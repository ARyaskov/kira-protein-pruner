use anyhow::{Context, Result, anyhow};
use std::env;
use std::path::PathBuf;
use std::process::Command;

fn main() -> Result<()> {
    if env::var("CARGO_FEATURE_CUDA").is_err() {
        return Ok(());
    }

    println!("cargo:rerun-if-changed=src/cuda/stage1_ca_distance.cu");

    let out_dir = PathBuf::from(env::var("OUT_DIR").context("OUT_DIR not set")?);
    let src = PathBuf::from("src/cuda/stage1_ca_distance.cu");
    let out_ptx = out_dir.join("stage1_ca_distance.ptx");

    let status = Command::new("nvcc")
        .arg("-ptx")
        .arg("-O3")
        .arg("-o")
        .arg(&out_ptx)
        .arg(&src)
        .status()
        .with_context(|| "failed to run nvcc")?;

    if !status.success() {
        return Err(anyhow!("nvcc failed to compile {}", src.display()));
    }

    Ok(())
}
