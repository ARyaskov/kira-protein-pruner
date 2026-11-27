use crate::core::input::load_structure_with_parser;
use crate::core::mmcif::{self, MmcifParser};
use crate::pipeline::structure_confidence::import::{read_pae, read_plddt};
use crate::pipeline::structure_confidence::modelcif::read_modelcif;
use anyhow::{Context, Result, ensure};
use rayon::prelude::*;
use std::path::PathBuf;

use crate::core::{Batch, ConfidenceSource, FailedInput, RunEntry, RunReport, Stage};

pub struct Stage0Parse {
    confidence_source: ConfidenceSource,
    mmcif_parser: Option<MmcifParser>,
    confidence_json: Option<PathBuf>,
    pae_json: Option<PathBuf>,
    modelcif_metrics: Option<PathBuf>,
}

impl Stage0Parse {
    pub fn new() -> Self {
        Self {
            confidence_source: ConfidenceSource::Auto,
            mmcif_parser: None,
            confidence_json: None,
            pae_json: None,
            modelcif_metrics: None,
        }
    }

    /// Sets how the temperature-factor column is interpreted for every input
    /// of this run (see `core::confidence`).
    pub fn with_confidence_source(confidence_source: ConfidenceSource) -> Self {
        Self {
            confidence_source,
            mmcif_parser: None,
            confidence_json: None,
            pae_json: None,
            modelcif_metrics: None,
        }
    }

    pub fn with_mmcif_parser(mut self, parser: MmcifParser) -> Self {
        self.mmcif_parser = Some(parser);
        self
    }
    pub fn with_confidence_files(mut self, plddt: Option<PathBuf>, pae: Option<PathBuf>) -> Self {
        self.confidence_json = plddt;
        self.pae_json = pae;
        self
    }
    pub fn with_modelcif_metrics(mut self, metrics: Option<PathBuf>) -> Self {
        self.modelcif_metrics = metrics;
        self
    }
}

impl Stage for Stage0Parse {
    fn name(&self) -> &'static str {
        "stage0_parse"
    }

    fn run(&self, inputs: &[PathBuf], batch: &mut Batch, report: &mut RunReport) -> Result<()> {
        // Inputs parse independently and in parallel. A file that fails,
        // whether by a parse error or by a panic inside the parser, is
        // reported under `failed` and leaves the batch; the others carry on.
        // With one input the failure is still an error, so a single bad
        // file cannot produce an empty but successful report.
        ensure!(
            inputs.len() == 1
                || (self.confidence_json.is_none()
                    && self.pae_json.is_none()
                    && self.modelcif_metrics.is_none()),
            "explicit confidence files require a single input structure"
        );
        let source = self.confidence_source;
        let parser = self.mmcif_parser.unwrap_or_else(mmcif::parser);
        let parsed: Vec<Result<_, String>> = inputs
            .par_iter()
            .map(|input| {
                match std::panic::catch_unwind(|| {
                    let (mut protein, mut stats) =
                        load_structure_with_parser(input, source, parser)?;
                    let model = stats.model.unwrap_or(1);
                    let mut pae = None;
                    if let Some(path) = &self.modelcif_metrics {
                        let (plddt, paired) = read_modelcif(path, &protein, model)
                            .with_context(|| format!("read ModelCIF metrics {}", path.display()))?;
                        if let Some(plddt) = plddt {
                            protein.plddt = Some(plddt);
                            stats.plddt_file = Some(path.to_string_lossy().into_owned());
                        }
                        if paired.is_some() {
                            stats.pae_file = Some(path.to_string_lossy().into_owned());
                            pae = paired;
                        }
                    }
                    if let Some(path) = &self.confidence_json {
                        protein.plddt = Some(
                            read_plddt(path, &protein, input, model)
                                .with_context(|| format!("read pLDDT {}", path.display()))?,
                        );
                        stats.plddt_file = Some(path.to_string_lossy().into_owned());
                    }
                    if let Some(path) = &self.pae_json {
                        stats.pae_file = Some(path.to_string_lossy().into_owned());
                        pae = Some(
                            read_pae(path, &protein)
                                .with_context(|| format!("read PAE {}", path.display()))?,
                        );
                    }
                    Ok::<_, anyhow::Error>((protein, stats, pae))
                }) {
                    Ok(Ok(loaded)) => Ok(loaded),
                    Ok(Err(err)) => Err(format!("{err:#}")),
                    Err(payload) => Err(format!("parser panicked: {}", panic_message(&payload))),
                }
            })
            .collect();
        if inputs.len() == 1
            && let Some(Err(err)) = parsed.first()
        {
            anyhow::bail!("{}: {err}", inputs[0].display());
        }
        for (path, result) in inputs.iter().zip(parsed) {
            let (protein, stats, pae) = match result {
                Ok(loaded) => loaded,
                Err(error) => {
                    eprintln!("skipping {}: {error}", path.display());
                    report.failed.push(FailedInput {
                        input: path.to_string_lossy().to_string(),
                        error,
                    });
                    continue;
                }
            };
            batch.proteins.push(protein);
            batch.pae.push(pae);
            report.entries.push(RunEntry {
                input: path.to_string_lossy().to_string(),
                parse: stats,
                stage1: None,
                bad_regions: None,
                stage2: None,
                stage2_1: None,
                stage2_5: None,
                stage2_2: None,
                stage2_3: None,
                stage2_4: None,
                stage2_confidence: None,
                stage2_generative: None,
                stage1_geom: None,
                stage2_topology_sanity: None,
                stage3_0: None,
                stage3_1: None,
                stage3_2: None,
                stage3_3: None,
                stage4_0: None,
                stage4_1: None,
                salvage_candidates: None,
                input_verdict: None,
                salvage_verdict: None,
                salvage_ready_count: None,
                salvage_best_ready: None,
                recommended_action: None,
                recommended_candidate: None,
                reject: false,
                reject_reason: None,
            });
        }
        if batch.proteins.is_empty() {
            anyhow::bail!("no input could be parsed");
        }
        if batch.contact_graph_chain.len() != batch.proteins.len() {
            batch.contact_graph_chain = vec![None; batch.proteins.len()];
        }
        if batch.secondary_labels.len() != batch.proteins.len() {
            batch.secondary_labels = vec![None; batch.proteins.len()];
        }
        Ok(())
    }
}

fn panic_message(payload: &Box<dyn std::any::Any + Send>) -> String {
    if let Some(s) = payload.downcast_ref::<&str>() {
        (*s).to_string()
    } else if let Some(s) = payload.downcast_ref::<String>() {
        s.clone()
    } else {
        "unknown panic".to_string()
    }
}
