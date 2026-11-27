use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, ensure};
use serde::Deserialize;

use crate::cli::args::RunArgs;
use crate::core::input::CoordinateScope;
use crate::pipeline::ingest::parse::{ConfidenceFiles, InputMetadata};

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct InputSource {
    pub path: PathBuf,
    #[serde(default)]
    pub id: String,
    #[serde(default)]
    pub confidence: ConfidenceFiles,
    #[serde(default)]
    pub assembly_id: Option<String>,
}

impl InputSource {
    pub fn metadata(&self) -> InputMetadata {
        InputMetadata {
            confidence: self.confidence.clone(),
            coordinate_scope: self
                .assembly_id
                .clone()
                .map_or(CoordinateScope::AsProvided, |id| {
                    CoordinateScope::BiologicalAssembly { id }
                }),
        }
    }
}

pub(super) fn collect_inputs(args: &RunArgs) -> Result<Vec<InputSource>> {
    let mut paths = args.input.clone();
    if let Some(list) = &args.input_list {
        let reader =
            BufReader::new(File::open(list).with_context(|| format!("open {}", list.display()))?);
        for line in reader.lines() {
            let line = line?;
            let line = line.trim();
            if !line.is_empty() && !line.starts_with('#') {
                paths.push(PathBuf::from(line));
            }
        }
    }

    let mut inputs: Vec<_> = paths
        .into_iter()
        .map(|path| InputSource {
            path,
            id: String::new(),
            confidence: ConfidenceFiles::default(),
            assembly_id: None,
        })
        .collect();
    if let Some(manifest) = &args.input_manifest {
        let base = manifest.parent().unwrap_or_else(|| Path::new(""));
        let reader = BufReader::new(
            File::open(manifest).with_context(|| format!("open {}", manifest.display()))?,
        );
        for (index, line) in reader.lines().enumerate() {
            let line = line?;
            if line.trim().is_empty() {
                continue;
            }
            let mut entry: InputSource = serde_json::from_str(&line)
                .with_context(|| format!("read {}:{}", manifest.display(), index + 1))?;
            ensure!(
                !entry.path.as_os_str().is_empty(),
                "{}:{}: missing input path",
                manifest.display(),
                index + 1
            );
            entry.path = base.join(entry.path);
            for path in [
                &mut entry.confidence.plddt_json,
                &mut entry.confidence.pae_json,
                &mut entry.confidence.modelcif_metrics,
            ]
            .into_iter()
            .flatten()
            {
                *path = base.join(&*path);
            }
            inputs.push(entry);
        }
    }
    ensure!(
        !inputs.is_empty(),
        "no inputs: supply --input, --input-list or --input-manifest"
    );

    if let Some(id) = &args.assembly_id {
        ensure!(
            inputs.len() == 1,
            "use per-input assembly IDs in --input-manifest for a batch"
        );
        inputs[0].assembly_id = Some(id.clone());
    }
    for input in &inputs {
        ensure!(
            input
                .assembly_id
                .as_deref()
                .is_none_or(|id| !id.trim().is_empty()),
            "empty assembly ID for {}",
            input.path.display()
        );
    }

    let global = ConfidenceFiles {
        plddt_json: args.confidence_json.clone(),
        pae_json: args.pae_json.clone(),
        modelcif_metrics: args.modelcif_metrics.clone(),
    };
    if !global.is_empty() {
        ensure!(
            inputs.len() == 1,
            "use per-input confidence files in --input-manifest for a batch"
        );
        let files = &mut inputs[0].confidence;
        files.plddt_json = global.plddt_json.or(files.plddt_json.take());
        files.pae_json = global.pae_json.or(files.pae_json.take());
        files.modelcif_metrics = global.modelcif_metrics.or(files.modelcif_metrics.take());
    }

    let mut ids = InputIds::default();
    for input in inputs.iter().filter(|input| !input.id.is_empty()) {
        ensure!(
            !input.id.contains(['\t', '\n', '\r']),
            "input ID contains a tab or newline"
        );
        ensure!(
            ids.used.insert(input.id.clone()),
            "duplicate input ID {}",
            input.id
        );
    }
    for input in inputs.iter_mut().filter(|input| input.id.is_empty()) {
        input.id = ids.assign(&input.path);
    }
    Ok(inputs)
}

#[derive(Default)]
pub(super) struct InputIds {
    used: HashSet<String>,
    next_suffix: HashMap<String, usize>,
}

impl InputIds {
    pub(super) fn assign(&mut self, path: &Path) -> String {
        let base = path_id(path);
        if self.used.insert(base.clone()) {
            return base;
        }
        let suffix = self.next_suffix.entry(base.clone()).or_insert(2);
        loop {
            let id = format!("{base}#{suffix}");
            *suffix += 1;
            if self.used.insert(id.clone()) {
                return id;
            }
        }
    }
}

fn path_id(path: &Path) -> String {
    path.to_string_lossy()
        .replace('%', "%25")
        .replace('\t', "%09")
        .replace('\n', "%0A")
        .replace('\r', "%0D")
}

pub(super) fn protein_stem(path: &Path) -> &str {
    let path = if crate::core::input::is_gzip(path) {
        path.file_stem().map(Path::new).unwrap_or(path)
    } else {
        path
    };
    path.file_stem()
        .and_then(|stem| stem.to_str())
        .unwrap_or("protein")
}
