use core::arch::x86_64::*;

/// Computes distances between adjacent points in the coordinate arrays.
///
/// # Safety
///
/// The CPU must support AVX2. When `ca_x` has more than one element,
/// `ca_y` and `ca_z` must each contain at least as many elements as `ca_x`.
#[target_feature(enable = "avx2")]
pub unsafe fn ca_distances(ca_x: &[f32], ca_y: &[f32], ca_z: &[f32]) -> Vec<f32> {
    let len = ca_x.len().saturating_sub(1);
    let mut out = vec![0.0f32; len];
    if len == 0 {
        return out;
    }

    let mut i = 0usize;
    while i + 8 <= len {
        let (x0, x1, y0, y1, z0, z1) = unsafe {
            (
                _mm256_loadu_ps(ca_x.as_ptr().add(i)),
                _mm256_loadu_ps(ca_x.as_ptr().add(i + 1)),
                _mm256_loadu_ps(ca_y.as_ptr().add(i)),
                _mm256_loadu_ps(ca_y.as_ptr().add(i + 1)),
                _mm256_loadu_ps(ca_z.as_ptr().add(i)),
                _mm256_loadu_ps(ca_z.as_ptr().add(i + 1)),
            )
        };

        let dx = _mm256_sub_ps(x1, x0);
        let dy = _mm256_sub_ps(y1, y0);
        let dz = _mm256_sub_ps(z1, z0);

        let dx2 = _mm256_mul_ps(dx, dx);
        let dy2 = _mm256_mul_ps(dy, dy);
        let dz2 = _mm256_mul_ps(dz, dz);
        let sum = _mm256_add_ps(_mm256_add_ps(dx2, dy2), dz2);
        let dist = _mm256_sqrt_ps(sum);

        unsafe {
            _mm256_storeu_ps(out.as_mut_ptr().add(i), dist);
        }
        i += 8;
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
