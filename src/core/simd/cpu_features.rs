//! Cached CPU feature detection.
//!
//! `is_x86_feature_detected!` and `is_aarch64_feature_detected!` perform
//! atomic loads (after the first run) but the macro expansion includes
//! a small amount of work that becomes measurable when called from inside
//! tight inner loops (e.g. per-cell-pair in spatial-grid clash detection).
//!
//! This module caches the result in a `OnceLock<bool>` so each feature
//! probe runs exactly once per process.

use std::sync::OnceLock;

static AVX2: OnceLock<bool> = OnceLock::new();
static NEON: OnceLock<bool> = OnceLock::new();

/// Returns whether the running CPU supports AVX2 (x86_64 only).
/// On non-x86_64 targets this is always `false`.
#[inline]
pub fn has_avx2() -> bool {
    *AVX2.get_or_init(|| {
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

/// Returns whether the running CPU supports NEON (aarch64 only).
/// On non-aarch64 targets this is always `false`.
#[inline]
pub fn has_neon() -> bool {
    *NEON.get_or_init(|| {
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
