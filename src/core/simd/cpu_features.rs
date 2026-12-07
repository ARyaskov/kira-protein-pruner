//! Cached CPU feature detection.
//!
//! `is_x86_feature_detected!` and `is_aarch64_feature_detected!` perform
//! atomic loads (after the first run) but the macro expansion includes
//! a small amount of work that becomes measurable when called from inside
//! tight inner loops (e.g. per-cell-pair in spatial-grid clash detection).
//!
//! This module caches the result in a `OnceLock<bool>` so each feature
//! probe runs exactly once per process.
//!
//! The vector paths can be switched off at run time with
//! [`set_simd_enabled`] or the `KIRA_PROTEIN_PRUNER_NO_SIMD` environment
//! variable. The benchmarks use this to compare the vector kernels against
//! the scalar code they replace on the same machine.

use std::sync::OnceLock;
use std::sync::atomic::{AtomicBool, Ordering};

static AVX2: OnceLock<bool> = OnceLock::new();
static NEON: OnceLock<bool> = OnceLock::new();
static ENABLED: OnceLock<AtomicBool> = OnceLock::new();

fn enabled() -> &'static AtomicBool {
    ENABLED
        .get_or_init(|| AtomicBool::new(std::env::var_os("KIRA_PROTEIN_PRUNER_NO_SIMD").is_none()))
}

/// Turn the vector kernels on or off for the whole process. Off means every
/// dispatch point takes its scalar path, whatever the CPU supports.
pub fn set_simd_enabled(on: bool) {
    enabled().store(on, Ordering::Relaxed);
}

/// Whether the vector kernels are currently allowed to run.
pub fn simd_enabled() -> bool {
    enabled().load(Ordering::Relaxed)
}

/// Returns whether the running CPU supports AVX2 (x86_64 only) and the
/// vector kernels are enabled. On non-x86_64 targets this is always `false`.
#[inline]
pub fn has_avx2() -> bool {
    simd_enabled()
        && *AVX2.get_or_init(|| {
            #[cfg(target_arch = "x86_64")]
            {
                std::arch::is_x86_feature_detected!("avx2")
            }
            #[cfg(not(target_arch = "x86_64"))]
            {
                false
            }
        })
}

/// Returns whether the running CPU supports NEON (aarch64 only) and the
/// vector kernels are enabled. On non-aarch64 targets this is always `false`.
#[inline]
pub fn has_neon() -> bool {
    simd_enabled()
        && *NEON.get_or_init(|| {
            #[cfg(target_arch = "aarch64")]
            {
                std::arch::is_aarch64_feature_detected!("neon")
            }
            #[cfg(not(target_arch = "aarch64"))]
            {
                false
            }
        })
}
