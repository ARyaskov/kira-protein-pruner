use anyhow::{Context, Result};
use std::env;
use std::io::Write;
use std::path::{Path, PathBuf};

fn main() -> Result<()> {
    let out_dir = PathBuf::from(env::var("OUT_DIR").context("OUT_DIR not set")?);

    pack_ramachandran_grids(&out_dir)?;

    Ok(())
}

// ---------------------------------------------------------------------------
// Top8000 Ramachandran grids
//
// The six MolProbity contour grids (CC BY 4.0, see data/top8000_rama/NOTICE.md)
// are text files of "phi psi value" rows on a 2° lattice, with zero-density
// cells omitted. They are packed here into one dense binary table so the crate
// can `include_bytes!` it and never parse text at run time.
//
// Layout of `rama8000.bin`: six tables in RAMA_FILES order, each 180 × 180
// little-endian u16, row-major with phi as the outer index. A cell stores the
// contour value in fourth-root space, `q = round(v^0.25 · 65535)`, which keeps
// ~3e-6 absolute precision around the 0.02 favored cutoff (cctbx plots in the
// same space). Zero density is q = 0.
// ---------------------------------------------------------------------------

const RAMA_BINS: usize = 180;

const RAMA_FILES: [&str; 6] = [
    "rama8000-general-noGPIVpreP.data",
    "rama8000-gly-sym.data",
    "rama8000-cispro.data",
    "rama8000-transpro.data",
    "rama8000-prepro-noGP.data",
    "rama8000-ileval-nopreP.data",
];

fn pack_ramachandran_grids(out_dir: &Path) -> Result<()> {
    let data_dir = PathBuf::from("data/top8000_rama");
    let mut packed: Vec<u8> = Vec::with_capacity(RAMA_FILES.len() * RAMA_BINS * RAMA_BINS * 2);

    for name in RAMA_FILES {
        let path = data_dir.join(name);
        println!("cargo:rerun-if-changed={}", path.display());
        let text = std::fs::read_to_string(&path)
            .with_context(|| format!("read Ramachandran grid {}", path.display()))?;

        let mut grid = vec![0u16; RAMA_BINS * RAMA_BINS];
        let mut rows = 0usize;
        for (line_no, line) in text.lines().enumerate() {
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let mut it = line.split_whitespace();
            let (Some(phi), Some(psi), Some(val)) = (it.next(), it.next(), it.next()) else {
                anyhow::bail!("{}:{}: expected three columns", path.display(), line_no + 1);
            };
            let phi: f64 = phi
                .parse()
                .with_context(|| format!("{}:{}: phi", name, line_no + 1))?;
            let psi: f64 = psi
                .parse()
                .with_context(|| format!("{}:{}: psi", name, line_no + 1))?;
            let val: f64 = val
                .parse()
                .with_context(|| format!("{}:{}: value", name, line_no + 1))?;
            let (i, j) = (
                bin_index(phi, name, line_no)?,
                bin_index(psi, name, line_no)?,
            );
            let q = (val.clamp(0.0, 1.0).powf(0.25) * 65535.0).round() as u16;
            grid[i * RAMA_BINS + j] = q;
            rows += 1;
        }
        if rows < 1000 {
            anyhow::bail!("{}: only {rows} rows parsed; file looks truncated", name);
        }
        for q in grid {
            packed.extend_from_slice(&q.to_le_bytes());
        }
    }

    let out = out_dir.join("rama8000.bin");
    let mut f = std::fs::File::create(&out).with_context(|| format!("create {}", out.display()))?;
    f.write_all(&packed)
        .with_context(|| format!("write {}", out.display()))?;
    Ok(())
}

/// Bin centres sit at −179, −177, …, 179; the bin index is
/// `(angle + 180) / 2` for a centre, and the same formula floors correctly
/// for any angle inside the bin.
fn bin_index(angle: f64, name: &str, line_no: usize) -> Result<usize> {
    let idx = ((angle + 180.0) / 2.0).floor();
    if !(0.0..RAMA_BINS as f64).contains(&idx) {
        anyhow::bail!("{}:{}: angle {angle} out of range", name, line_no + 1);
    }
    Ok(idx as usize)
}
