//! CUDA backend for CA-CA distance computation.
//!
//! Migrated from the dead `cust = "0.3.2"` (Feb 2022) crate to the actively
//! maintained `cudarc` (0.19+, May 2026). `cudarc` is a safe wrapper around
//! the CUDA Driver API and matches our "PTX is built externally by `build.rs`,
//! loaded as a module at runtime" pattern.
//!
//! See: <https://docs.rs/cudarc>

use anyhow::{Context, Result};
use cudarc::driver::{CudaContext, LaunchConfig, PushKernelArg};
use cudarc::nvrtc::Ptx;

const PTX: &str = include_str!(concat!(env!("OUT_DIR"), "/stage1_ca_distance.ptx"));

pub fn ca_distances(ca_x: &[f32], ca_y: &[f32], ca_z: &[f32]) -> Result<Vec<f32>> {
    let n = ca_x.len();
    let len = n.saturating_sub(1);
    if len == 0 {
        return Ok(Vec::new());
    }

    let ctx = CudaContext::new(0).context("init CUDA context (device 0)")?;
    let stream = ctx.default_stream();
    let module = ctx
        .load_module(Ptx::from_src(PTX))
        .context("load PTX module")?;
    let function = module
        .load_function("stage1_ca_distance")
        .context("locate stage1_ca_distance kernel")?;

    let d_x = stream.clone_htod(ca_x).context("upload ca_x to device")?;
    let d_y = stream.clone_htod(ca_y).context("upload ca_y to device")?;
    let d_z = stream.clone_htod(ca_z).context("upload ca_z to device")?;
    let mut d_out = stream
        .alloc_zeros::<f32>(len)
        .context("allocate device output buffer")?;

    let threads = 256u32;
    let blocks = (len as u32).div_ceil(threads);
    let cfg = LaunchConfig {
        grid_dim: (blocks, 1, 1),
        block_dim: (threads, 1, 1),
        shared_mem_bytes: 0,
    };

    let n_arg: i32 = n as i32;
    let mut launch = stream.launch_builder(&function);
    launch.arg(&d_x);
    launch.arg(&d_y);
    launch.arg(&d_z);
    launch.arg(&mut d_out);
    launch.arg(&n_arg);
    // SAFETY: the PTX kernel `stage1_ca_distance(x, y, z, out, n)` takes four
    unsafe {
        launch.launch(cfg).context("launch kernel")?;
    }

    stream.synchronize().context("synchronise stream")?;

    let out = stream
        .clone_dtoh(&d_out)
        .context("download output buffer")?;
    Ok(out)
}
