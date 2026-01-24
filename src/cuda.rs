use anyhow::{Context, Result};
use cust::prelude::*;

const PTX: &str = include_str!(concat!(env!("OUT_DIR"), "/stage1_ca_distance.ptx"));

pub fn ca_distances(ca_x: &[f32], ca_y: &[f32], ca_z: &[f32]) -> Result<Vec<f32>> {
    let n = ca_x.len();
    let len = n.saturating_sub(1);
    if len == 0 {
        return Ok(Vec::new());
    }

    let _ctx = cust::quick_init().context("init CUDA context")?;
    let module = Module::from_ptx(PTX, &[]).context("load PTX")?;
    let stream = Stream::new(StreamFlags::NON_BLOCKING, None).context("create stream")?;
    let function = module.get_function("stage1_ca_distance")?;

    let mut d_x = DeviceBuffer::from_slice(ca_x).context("upload ca_x")?;
    let mut d_y = DeviceBuffer::from_slice(ca_y).context("upload ca_y")?;
    let mut d_z = DeviceBuffer::from_slice(ca_z).context("upload ca_z")?;
    let mut d_out = DeviceBuffer::<f32>::zeroed(len).context("alloc output")?;

    let threads = 256u32;
    let blocks = ((len as u32) + threads - 1) / threads;

    unsafe {
        launch!(
            function<<<blocks, threads, 0, stream>>>(
                d_x.as_device_ptr(),
                d_y.as_device_ptr(),
                d_z.as_device_ptr(),
                d_out.as_device_ptr(),
                n as i32
            )
        )
        .context("launch kernel")?;
    }

    stream.synchronize().context("sync stream")?;

    let mut out = vec![0.0f32; len];
    d_out.copy_to(&mut out).context("download output")?;
    Ok(out)
}
