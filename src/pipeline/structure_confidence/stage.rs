use anyhow::{Context, Result, anyhow};
use serde::Serialize;
use std::fs::File;
use std::io::Read;
use std::path::{Path, PathBuf};

use crate::core::{Batch, RunReport, Stage};
use crate::pipeline::structure_confidence::{
    PAE, StructureConfidenceConfig, StructureConfidenceInputs, StructureConfidenceReport,
    run_structure_confidence_stage,
};

#[derive(Debug, Serialize, Clone)]
pub struct Stage2StructureConfidenceStats {
    pub confidence: StructureConfidenceReport,
}

pub struct Stage2StructureConfidence {
    config: StructureConfidenceConfig,
    confidence_json: Option<PathBuf>,
    pae_json: Option<PathBuf>,
}

impl Stage2StructureConfidence {
    pub fn new(
        config: StructureConfidenceConfig,
        confidence_json: Option<PathBuf>,
        pae_json: Option<PathBuf>,
    ) -> Self {
        Self {
            config,
            confidence_json,
            pae_json,
        }
    }
}

impl Stage for Stage2StructureConfidence {
    fn name(&self) -> &'static str {
        "stage2_structure_confidence"
    }

    fn run(&self, _inputs: &[PathBuf], batch: &mut Batch, report: &mut RunReport) -> Result<()> {
        if report.entries.len() != batch.proteins.len() {
            return Err(anyhow!(
                "report entries ({}) do not match proteins ({})",
                report.entries.len(),
                batch.proteins.len()
            ));
        }
        if batch.bad_masks.len() != batch.proteins.len() {
            return Err(anyhow!("missing bad-region masks"));
        }

        let plddt_from_json = match &self.confidence_json {
            Some(path) => parse_plddt_json(path)
                .with_context(|| format!("read confidence JSON {}", path.display()))?,
            None => None,
        };
        let pae_from_json = match &self.pae_json {
            Some(path) => {
                parse_pae_json(path).with_context(|| format!("read PAE JSON {}", path.display()))?
            }
            None => None,
        };

        if (plddt_from_json.is_some() || pae_from_json.is_some()) && batch.proteins.len() > 1 {
            return Err(anyhow!(
                "pLDDT/PAE sidecar JSON is single-protein but batch has {} proteins; \
                 supply a sidecar per protein or run them one at a time",
                batch.proteins.len()
            ));
        }

        for idx in 0..batch.proteins.len() {
            let protein = &batch.proteins[idx];
            let mask = &batch.bad_masks[idx];
            let geom = report.entries[idx]
                .stage1_geom
                .as_ref()
                .map(|g| &g.geometry);

            let plddt = match &plddt_from_json {
                Some(v) if v.len() == protein.n_res => Some(v.clone()),
                Some(v) => {
                    return Err(anyhow!(
                        "pLDDT JSON length ({}) does not match protein {} length ({})",
                        v.len(),
                        idx,
                        protein.n_res,
                    ));
                }
                None => None,
            };
            let pae = match &pae_from_json {
                Some(p) if p.n == protein.n_res => Some(p.clone()),
                Some(p) => {
                    return Err(anyhow!(
                        "PAE JSON size ({}) does not match protein {} length ({})",
                        p.n,
                        idx,
                        protein.n_res,
                    ));
                }
                None => None,
            };

            let inputs = StructureConfidenceInputs { plddt, pae };

            let confidence =
                run_structure_confidence_stage(protein, mask, geom, None, &inputs, &self.config);

            let entry = &mut report.entries[idx];
            entry.stage2_confidence = Some(Stage2StructureConfidenceStats {
                confidence: confidence.clone(),
            });
            if !confidence.passes_thresholds {
                entry.reject = true;
                if entry.reject_reason.is_none() && !confidence.reject_reasons.is_empty() {
                    entry.reject_reason = Some(confidence.reject_reasons[0].clone());
                }
            }
        }

        Ok(())
    }
}

fn parse_plddt_json(path: &Path) -> Result<Option<Vec<f32>>> {
    let mut file = File::open(path)?;
    let mut buf = String::new();
    file.read_to_string(&mut buf)?;
    let value: serde_json::Value = serde_json::from_str(&buf)?;
    Ok(extract_plddt(&value))
}

fn extract_plddt(value: &serde_json::Value) -> Option<Vec<f32>> {
    match value {
        serde_json::Value::Array(arr) => parse_f32_array(arr),
        serde_json::Value::Object(map) => {
            for key in ["plddt", "confidence", "predicted_lddt", "per_residue_plddt"] {
                if let Some(val) = map.get(key) {
                    if let Some(arr) = val.as_array() {
                        if let Some(parsed) = parse_f32_array(arr) {
                            return Some(parsed);
                        }
                    }
                }
            }
            None
        }
        _ => None,
    }
}

fn parse_pae_json(path: &Path) -> Result<Option<PAE>> {
    let mut file = File::open(path)?;
    let mut buf = String::new();
    file.read_to_string(&mut buf)?;
    let value: serde_json::Value = serde_json::from_str(&buf)?;
    Ok(extract_pae(&value))
}

fn extract_pae(value: &serde_json::Value) -> Option<PAE> {
    let matrix = match value {
        serde_json::Value::Array(arr) => parse_matrix(arr),
        serde_json::Value::Object(map) => {
            for key in ["pae", "predicted_aligned_error"] {
                if let Some(val) = map.get(key) {
                    if let Some(arr) = val.as_array() {
                        if let Some(mat) = parse_matrix(arr) {
                            return Some(mat);
                        }
                    }
                }
            }
            None
        }
        _ => None,
    };
    matrix
}

fn parse_f32_array(arr: &[serde_json::Value]) -> Option<Vec<f32>> {
    let mut out = Vec::with_capacity(arr.len());
    for v in arr {
        let val = v.as_f64()? as f32;
        out.push(val);
    }
    Some(out)
}

fn parse_matrix(arr: &[serde_json::Value]) -> Option<PAE> {
    let n = arr.len();
    if n == 0 {
        return None;
    }
    let mut values = Vec::with_capacity(n * n);
    for row in arr {
        let row_arr = row.as_array()?;
        if row_arr.len() != n {
            return None;
        }
        for v in row_arr {
            let val = v.as_f64()? as f32;
            values.push(val);
        }
    }
    Some(PAE { n, values })
}
