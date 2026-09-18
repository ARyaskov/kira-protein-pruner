use anyhow::{Result, anyhow};
use serde::Serialize;
use std::path::PathBuf;

use crate::core::{Batch, RunReport, Stage};

#[derive(Debug, Serialize, Clone)]
pub struct BadRegion {
    /// Internal dense chain index; not part of the report.
    #[serde(skip)]
    pub chain_id: u8,
    /// Author chain label as written in the input (`A`, `H`, `AB` …).
    pub chain: String,
    /// Author residue number of the first residue, insertion code included.
    pub auth_start: String,
    /// Author residue number of the last residue, insertion code included.
    pub auth_end: String,
    pub start_res: usize,
    pub end_res: usize,
    pub max_dev: f32,
}

#[derive(Debug, Serialize, Clone)]
pub struct BadRegionStats {
    pub regions: Vec<BadRegion>,
    pub total_bad_residues: usize,
}

pub struct Stage1BadRegions {
    expand: usize,
    max_region_len: Option<usize>,
}

impl Stage1BadRegions {
    pub fn new(expand: usize, max_region_len: Option<usize>) -> Self {
        Self {
            expand,
            max_region_len,
        }
    }
}

impl Stage for Stage1BadRegions {
    fn name(&self) -> &'static str {
        "stage1_5_bad_regions"
    }

    fn run(&self, _inputs: &[PathBuf], batch: &mut Batch, report: &mut RunReport) -> Result<()> {
        if report.entries.len() != batch.proteins.len() {
            return Err(anyhow!(
                "report entries ({}) do not match proteins ({})",
                report.entries.len(),
                batch.proteins.len()
            ));
        }
        if batch.stage1_cache.len() != batch.proteins.len() {
            return Err(anyhow!("missing Stage1 cache"));
        }
        if batch.bad_masks.len() != batch.proteins.len() {
            batch.bad_masks = vec![Vec::new(); batch.proteins.len()];
        }

        for idx in 0..batch.proteins.len() {
            let protein = &batch.proteins[idx];
            let cache = &batch.stage1_cache[idx];

            let mut mask = vec![0u8; protein.n_res];
            let mut devs = vec![0.0f32; protein.n_res];
            let mut regions: Vec<BadRegion> = Vec::with_capacity((protein.n_res / 8).max(4));
            let mut total_bad_residues = 0usize;
            let mut reject = false;

            for chain in &cache.chains {
                if chain.len < 2 {
                    continue;
                }
                for (i, dist) in chain.distances.iter().enumerate() {
                    // A long step across an unmodelled gap is not a defect of
                    // the residues on either side, so it must not mask them.
                    if !chain.sequential.get(i).copied().unwrap_or(true) {
                        continue;
                    }
                    if *dist < 3.0 || *dist > 4.6 {
                        let dev = (*dist - 3.8).abs();
                        let start: usize = i.saturating_sub(self.expand);
                        let mut end: usize = i + 1 + self.expand;
                        if end >= chain.len {
                            end = chain.len - 1;
                        }
                        let base = chain.start;
                        for j in start..=end {
                            let idx = base + j;
                            mask[idx] = 1;
                            if dev > devs[idx] {
                                devs[idx] = dev;
                            }
                        }
                    }
                }

                let mut i = 0usize;
                while i < chain.len {
                    let idx_global = chain.start + i;
                    if mask[idx_global] == 0 {
                        i += 1;
                        continue;
                    }
                    let start_res = i;
                    let mut end_res = i;
                    let mut max_dev = devs[idx_global];
                    i += 1;
                    while i < chain.len {
                        let idx_global = chain.start + i;
                        if mask[idx_global] == 0 {
                            break;
                        }
                        if devs[idx_global] > max_dev {
                            max_dev = devs[idx_global];
                        }
                        end_res = i;
                        i += 1;
                    }
                    let region_len = end_res - start_res + 1;
                    total_bad_residues += region_len;
                    if let Some(max_len) = self.max_region_len {
                        if region_len > max_len {
                            reject = true;
                        }
                    }
                    regions.push(BadRegion {
                        chain_id: chain.chain_id,
                        chain: protein.chain_label_of(chain.chain_id),
                        auth_start: protein.auth_residue(chain.start + start_res),
                        auth_end: protein.auth_residue(chain.start + end_res),
                        start_res,
                        end_res,
                        max_dev,
                    });
                }
            }

            batch.bad_masks[idx] = mask;
            let entry = &mut report.entries[idx];
            entry.bad_regions = Some(BadRegionStats {
                regions,
                total_bad_residues,
            });
            if reject {
                entry.reject = true;
                if entry.reject_reason.is_none() {
                    entry.reject_reason = Some("bad_region_too_long".to_string());
                }
            }
        }

        Ok(())
    }
}
