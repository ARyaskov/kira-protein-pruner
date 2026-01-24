use anyhow::Result;
use std::path::Path;

use crate::core::{ParseStats, Protein};

pub fn load_structure<P: AsRef<Path>>(path: P) -> Result<(Protein, ParseStats)> {
    let path = path.as_ref();
    match path
        .extension()
        .and_then(|ext| ext.to_str())
        .map(|ext| ext.to_ascii_lowercase())
        .as_deref()
    {
        Some("cif") | Some("mmcif") => crate::core::mmcif::load_mmcif(path),
        _ => crate::core::pdb::load_pdb(path),
    }
}
