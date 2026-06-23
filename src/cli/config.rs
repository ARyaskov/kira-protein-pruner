//! Optional TOML config-file loader.
//!
//! The CLI has grown to 70+ flags, which is unwieldy. This module lets the
//! user supply a TOML config (`--config path/to/run.toml`) that pre-loads
//! sane defaults; CLI flags still take precedence for anything explicitly
//! set on the command line.
//!
//! Example `run.toml`:
//!
//! ```toml
//! [geometry]
//! vdw_scale = 1.0
//! clash_tolerance = 0.4
//! severe_clash_tolerance = 0.7
//! max_clashes = 25
//! max_severe_clashes = 5
//! max_inter_chain_clashes = 0
//! enable_cb_clashes = true
//! mask_low_plddt_below = 50.0       # nullable; omit to disable
//!
//! [geometry.ramachandran]
//! enable = true
//! max_outlier_fraction = 0.005
//! min_favored_fraction = 0.90
//! max_cis_non_pro = 0
//! max_trans_outliers = 5
//!
//! [geometry.knot]
//! enable = true
//! min_chain_length = 30
//! min_knotted_residues = 4
//!
//! [geometry.net_charge]
//! enable = true
//! max_charge_density_fraction = 0.10
//! max_absolute = 30
//! ```
//!
//! Only the fields you care about need be present — anything missing falls
//! back to the type's `Default`.

use anyhow::{Context, Result};
use serde::{Deserialize, Serialize};
use std::path::Path;

use crate::pipeline::geometry::GeometryConfig;

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(default)]
pub struct PrunerConfig {
    pub geometry: GeometryConfig,
}

impl PrunerConfig {
    pub fn load<P: AsRef<Path>>(path: P) -> Result<Self> {
        let raw = std::fs::read_to_string(path.as_ref())
            .with_context(|| format!("read config {}", path.as_ref().display()))?;
        let cfg: PrunerConfig = toml::from_str(&raw)
            .with_context(|| format!("parse config {}", path.as_ref().display()))?;
        Ok(cfg)
    }
}
