//! One switch for the timing lines on stderr.
//!
//! `KIRA_PROTEIN_PRUNER_STATS` is read once, on first use. Code that must
//! keep stderr clean regardless of the environment (the `--short` report)
//! turns the switch off with [`set_enabled`] instead of editing the
//! process environment, which is unsafe in Rust 2024 and racy once stages
//! run on several threads.

use std::sync::OnceLock;
use std::sync::atomic::{AtomicBool, Ordering};

static ENABLED: OnceLock<AtomicBool> = OnceLock::new();

fn cell() -> &'static AtomicBool {
    ENABLED.get_or_init(|| AtomicBool::new(std::env::var_os("KIRA_PROTEIN_PRUNER_STATS").is_some()))
}

/// Whether per-stage and per-filter timings should be printed.
#[inline]
pub fn enabled() -> bool {
    cell().load(Ordering::Relaxed)
}

/// Overrides the environment for the rest of the process.
pub fn set_enabled(on: bool) {
    cell().store(on, Ordering::Relaxed);
}
