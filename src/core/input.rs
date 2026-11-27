use anyhow::{Context, Result, ensure};
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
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

/// Scope of the supplied coordinates, according to the input manifest.
#[derive(Debug, Clone, Default, PartialEq, Eq, serde::Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum CoordinateScope {
    #[default]
    AsProvided,
    /// A previously expanded biological assembly.
    BiologicalAssembly { id: String },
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
    let name = if is_gzip(path) {
        path.file_stem().map(Path::new).unwrap_or(path)
    } else {
        path
    };
    let (protein, stats) = match name
        .extension()
        .and_then(|ext| ext.to_str())
        .map(|ext| ext.to_ascii_lowercase())
        .as_deref()
    {
        Some("cif") | Some("mmcif") => {
            crate::core::mmcif::load_mmcif_with_parser(path, source, parser)
        }
        _ => crate::core::pdb::load_pdb_with(path, source),
    }?;
    ensure!(
        protein.n_res > 0,
        "{} contains no retained protein Cα atoms",
        path.display()
    );
    Ok((protein, stats))
}

pub(crate) fn is_gzip(path: &Path) -> bool {
    path.extension()
        .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"))
}

pub(crate) fn open_source(path: &Path) -> Result<Box<dyn BufRead>> {
    let file = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let reader = BufReader::new(file);
    if is_gzip(path) {
        Ok(Box::new(BufReader::new(
            flate2::bufread::MultiGzDecoder::new(reader),
        )))
    } else {
        Ok(Box::new(reader))
    }
}

pub(crate) fn read_source_text(path: &Path) -> Result<String> {
    let mut text = String::new();
    open_source(path)?
        .read_to_string(&mut text)
        .with_context(|| format!("read {}", path.display()))?;
    Ok(text)
}

pub(crate) fn validate_coordinates(
    xyz: [f32; 3],
    model: i32,
    chain: &str,
    residue: i32,
    insertion: Option<u8>,
    atom: &str,
) -> Result<()> {
    if !xyz.into_iter().all(f32::is_finite) {
        let insertion = insertion
            .filter(|&code| code != b' ')
            .map_or(String::new(), |code| char::from(code).to_string());
        anyhow::bail!(
            "non-finite coordinates in model {model}, chain {chain:?}, residue {residue}{insertion}, atom {atom}"
        );
    }
    Ok(())
}
