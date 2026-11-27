//! Backbone-only filtering pipeline for protein structures.
//!
//! Every unsafe operation inside an `unsafe fn` is marked at the call site
//! with its own SAFETY note; the four vector kernels are the only unsafe
//! code in the crate.
#![deny(unsafe_op_in_unsafe_fn)]

#[cfg(feature = "cli")]
pub mod cli;
pub mod core;
pub mod pipeline;
