use anyhow::{Context, Result};
use std::env;
use std::path::PathBuf;
use std::process::Command;

fn main() -> Result<()> {
    if env::var("CARGO_FEATURE_CUDA").is_err() {
        return Ok(());
    }

    println!("cargo:rerun-if-changed=src/cuda/stage1_ca_distance.cu");
    println!("cargo:rerun-if-env-changed=KIRA_CUDA_PTX_STUB");

    let out_dir = PathBuf::from(env::var("OUT_DIR").context("OUT_DIR not set")?);
    let src = PathBuf::from("src/cuda/stage1_ca_distance.cu");
    let out_ptx = out_dir.join("stage1_ca_distance.ptx");

    // Set KIRA_CUDA_PTX_STUB=1 when developing on a host without nvcc/cl.exe;
    // a placeholder PTX header is written so `cargo check --features cuda`
    // succeeds. Real CUDA execution still requires a proper compile.
    if env::var("KIRA_CUDA_PTX_STUB").is_ok() {
        std::fs::write(
            &out_ptx,
            "// Stub PTX generated because KIRA_CUDA_PTX_STUB=1\n.version 7.0\n.target sm_60\n.address_size 64\n",
        )
        .with_context(|| format!("write stub PTX {}", out_ptx.display()))?;
        return Ok(());
    }

    let status = Command::new("nvcc")
        .arg("-ptx")
        .arg("-O3")
        .arg("-o")
        .arg(&out_ptx)
        .arg(&src)
        .status()
        .with_context(|| "failed to run nvcc")?;

    if !status.success() {
        anyhow::bail!("nvcc failed to compile {}", src.display());
    }

    Ok(())
}
