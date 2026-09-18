#[cfg(target_arch = "x86_64")]
pub mod avx2;

pub mod cpu_features;

#[cfg(target_arch = "aarch64")]
pub mod neon;
