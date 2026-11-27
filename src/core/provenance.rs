//! What produced a report: crate version, the command line, the inputs
//! with their content hashes, and every effective setting. A report that
//! carries this block can be reproduced from the block alone.

use serde::Serialize;
use sha2::{Digest, Sha256};
use std::path::Path;

#[derive(Debug, Serialize, Clone)]
pub struct Provenance {
    pub crate_name: &'static str,
    pub crate_version: &'static str,
    /// The process arguments as received, program name first.
    pub command_line: Vec<String>,
    /// One record per input that produced an entry, in entry order.
    pub inputs: Vec<InputProvenance>,
    /// Secondary-structure method fixed for the run (`--ss-method`).
    pub ss_method: crate::pipeline::secondary::SsMethod,
    /// mmCIF reader fixed for the run (`--mmcif-parser`).
    pub mmcif_parser: crate::core::mmcif::MmcifParser,
    /// Whether the vector kernels were enabled (`KIRA_PROTEIN_PRUNER_NO_SIMD`
    /// unset). They change floating-point summation order in two
    /// reductions, so two runs that differ here can differ in the last
    /// digits of Rg and mean pLDDT.
    pub simd_enabled: bool,
    /// Rayon worker threads in use.
    pub threads: usize,
    /// Every command-line setting as parsed, defaults filled in.
    pub args: serde_json::Value,
    /// The geometry configuration after the config file and the flags were
    /// applied; `None` when the geometry stage was disabled.
    pub geometry: Option<crate::pipeline::geometry::GeometryConfig>,
}

#[derive(Debug, Serialize, Clone)]
pub struct InputProvenance {
    pub path: String,
    pub bytes: u64,
    /// SHA-256 of the file as read, lower-case hex; `None` when the file
    /// could not be re-read for hashing.
    pub sha256: Option<String>,
}

impl InputProvenance {
    pub fn of(path: &Path) -> Self {
        let (bytes, sha256) = match file_digest(path) {
            Ok((bytes, hash)) => (bytes, Some(hash)),
            Err(_) => (0, None),
        };
        Self {
            path: path.to_string_lossy().to_string(),
            bytes,
            sha256,
        }
    }
}

fn file_digest(path: &Path) -> std::io::Result<(u64, String)> {
    let mut file = std::fs::File::open(path)?;
    let mut hash = Sha256::new();
    let bytes = std::io::copy(&mut file, &mut hash)?;
    Ok((bytes, format!("{:x}", hash.finalize())))
}

pub fn sha256_hex(data: &[u8]) -> String {
    format!("{:x}", Sha256::digest(data))
}
