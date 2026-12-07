use core::arch::aarch64::*;

/// Computes distances between adjacent points in the coordinate arrays.
///
/// # Safety
///
/// The CPU must support NEON. When `ca_x` has more than one element,
/// `ca_y` and `ca_z` must each contain at least as many elements as `ca_x`.
#[target_feature(enable = "neon")]
pub unsafe fn ca_distances(ca_x: &[f32], ca_y: &[f32], ca_z: &[f32]) -> Vec<f32> {
    let len = ca_x.len().saturating_sub(1);
    let mut out = vec![0.0f32; len];
    if len == 0 {
        return out;
    }

    let mut i = 0usize;
    while i + 4 <= len {
        let (x0, x1, y0, y1, z0, z1) = unsafe {
            (
                vld1q_f32(ca_x.as_ptr().add(i)),
                vld1q_f32(ca_x.as_ptr().add(i + 1)),
                vld1q_f32(ca_y.as_ptr().add(i)),
                vld1q_f32(ca_y.as_ptr().add(i + 1)),
                vld1q_f32(ca_z.as_ptr().add(i)),
                vld1q_f32(ca_z.as_ptr().add(i + 1)),
            )
        };

        let dx = vsubq_f32(x1, x0);
        let dy = vsubq_f32(y1, y0);
        let dz = vsubq_f32(z1, z0);

        let dx2 = vmulq_f32(dx, dx);
        let dy2 = vmulq_f32(dy, dy);
        let dz2 = vmulq_f32(dz, dz);
        let sum = vaddq_f32(vaddq_f32(dx2, dy2), dz2);
        let dist = vsqrtq_f32(sum);

        unsafe {
            vst1q_f32(out.as_mut_ptr().add(i), dist);
        }
        i += 4;
    }

    while i < len {
        let dx = ca_x[i + 1] - ca_x[i];
        let dy = ca_y[i + 1] - ca_y[i];
        let dz = ca_z[i + 1] - ca_z[i];
        out[i] = (dx * dx + dy * dy + dz * dz).sqrt();
        i += 1;
    }

    out
}
