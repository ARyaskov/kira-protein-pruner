use anyhow::Result;
use std::path::Path;

use crate::core::confidence::ConfidenceSource;
use crate::core::{ParseStats, Protein};

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum StructureReader {
    Pdb,
    MmcifFull,
    MmcifAtomSite,
}

pub fn load_structure<P: AsRef<Path>>(path: P) -> Result<(Protein, ParseStats)> {
    load_structure_with(path, ConfidenceSource::Auto)
}

/// Loads a PDB or mmCIF file with an explicit rule for the temperature-factor
/// column (see `core::confidence`).
pub fn load_structure_with<P: AsRef<Path>>(
    path: P,
    source: ConfidenceSource,
) -> Result<(Protein, ParseStats)> {
    load_structure_with_parser(path, source, crate::core::mmcif::parser())
}

pub fn load_structure_with_parser<P: AsRef<Path>>(
    path: P,
    source: ConfidenceSource,
    parser: crate::core::mmcif::MmcifParser,
) -> Result<(Protein, ParseStats)> {
    let path = path.as_ref();
    match path
        .extension()
        .and_then(|ext| ext.to_str())
        .map(|ext| ext.to_ascii_lowercase())
        .as_deref()
    {
        Some("cif") | Some("mmcif") => {
            crate::core::mmcif::load_mmcif_with_parser(path, source, parser)
        }
        _ => crate::core::pdb::load_pdb_with(path, source),
    }
}
