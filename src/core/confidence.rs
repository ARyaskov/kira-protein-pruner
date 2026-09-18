//! Interpretation of the temperature-factor column.
//!
//! Every structure file carries one per-atom scalar in the "B" slot: PDB
//! columns 61–66, mmCIF `_atom_site.B_iso_or_equiv`. What that scalar *means*
//! depends on where the file came from:
//!
//!   * Experimental structures (X-ray, cryo-EM, NMR) store the isotropic
//!     displacement parameter in Å². Typical values are 10–40, they differ
//!     from atom to atom within a residue, and a value of 17 says nothing
//!     about whether the model is trustworthy.
//!   * Predicted models (AlphaFold, ESMFold, ColabFold, Boltz, Chai …) store
//!     the per-residue confidence pLDDT on 0–100 (ESMFold sometimes 0–1).
//!     Every atom of a residue carries the same value.
//!
//! Treating one as the other is not a small error: a 1.5 Å crystal structure
//! of lysozyme reads as "mean pLDDT 17.6" and is rejected as low-confidence.
//! This module keeps the two apart. The parser records the raw column in
//! `Protein::b_factor` unconditionally, gathers a [`BColumnProbe`] describing
//! what the column looks like, and only when the evidence says "predicted
//! model" does `Protein::plddt` get populated.
//!
//! The decision is recorded in the report (`ParseStats::confidence`) so a
//! reader can always see *why* a structure was or was not treated as a
//! prediction, and `--confidence-source` overrides the automatic choice.

use serde::{Deserialize, Serialize};

/// How the temperature-factor column of the input should be interpreted.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum ConfidenceSource {
    /// Decide from the file's own evidence (metadata + value pattern).
    #[default]
    Auto,
    /// The column holds pLDDT. Use for predicted models whose files lack the
    /// usual metadata (stripped headers, custom pipelines).
    Plddt,
    /// The column holds a crystallographic/EM B-factor. The structure then
    /// provides no pLDDT; a `--confidence-json` sidecar still can.
    BFactor,
}

impl ConfidenceSource {
    pub fn as_str(self) -> &'static str {
        match self {
            ConfidenceSource::Auto => "auto",
            ConfidenceSource::Plddt => "plddt",
            ConfidenceSource::BFactor => "b-factor",
        }
    }
}

impl std::str::FromStr for ConfidenceSource {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s.trim().to_ascii_lowercase().as_str() {
            "auto" => Ok(ConfidenceSource::Auto),
            "plddt" => Ok(ConfidenceSource::Plddt),
            "b-factor" | "bfactor" | "b_factor" => Ok(ConfidenceSource::BFactor),
            other => Err(format!(
                "unknown confidence source '{other}' (expected auto, plddt or b-factor)"
            )),
        }
    }
}

/// What the B column turned out to hold.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BColumnKind {
    /// Per-residue predicted confidence; `Protein::plddt` is populated.
    Plddt,
    /// Experimental displacement parameter; `Protein::plddt` stays `None`.
    BFactor,
    /// No finite values in the column at all.
    Absent,
}

/// Evidence about the B column, gathered during parsing.
#[derive(Debug, Clone, Default)]
pub struct BColumnProbe {
    /// Residues on which at least two backbone atoms carried a finite value.
    pub residues_probed: usize,
    /// Of those, residues whose present backbone atoms all carried the same
    /// value. Predictors write one pLDDT per residue, so this is ~100 % for
    /// them and ~0 % for refined experimental structures.
    pub residues_uniform: usize,
    /// Finite per-residue (CA) values seen.
    pub finite_values: usize,
    pub min: f32,
    pub max: f32,
    pub mean: f32,
    pub stddev: f32,
    /// The file's own metadata named a structure predictor or a pLDDT metric
    /// (PDB `TITLE`/`REMARK`, mmCIF `_ma_qa_metric`).
    pub predictor_metadata: bool,
    /// The file's own metadata records an experiment (`EXPDTA`,
    /// `_exptl.method`, `_refine.*`, `_em_3d_reconstruction.*`). This wins
    /// over every other signal: a deposited structure may well mention
    /// AlphaFold in its title while carrying refined B-factors.
    pub experimental_metadata: bool,
    /// Distinct per-residue values seen, counted at 0.01 resolution. Grouped
    /// B-factor refinement (one value per residue, routine for cryo-EM and
    /// large assemblies) produces a handful of distinct values; a genuine
    /// pLDDT is continuous.
    pub distinct_values: usize,
}

/// Tolerance for "all atoms of the residue carry the same value". PDB writes
/// two decimals, so anything under 0.005 is the same number.
const UNIFORM_EPS: f32 = 0.005;
/// Fraction of residues that must be per-residue-uniform to call the column
/// pLDDT without metadata support.
const UNIFORM_FRACTION_MIN: f32 = 0.98;
/// A column that never varies (e.g. every atom 20.00, or every atom 0.00) is
/// a placeholder, not a confidence.
const STDDEV_MIN: f32 = 0.5;
/// Upper bound for pLDDT on the 0–100 scale, with rounding slack.
const PLDDT_MAX: f32 = 100.5;
/// Fewer distinct values than this (on at least `DISTINCT_MIN_SAMPLE`
/// residues) means a binned or grouped column, not a continuous confidence.
/// The 80S ribosome 4V6X, for instance, carries exactly three: 10, 30, 70.
const DISTINCT_MIN: usize = 8;
const DISTINCT_MIN_SAMPLE: usize = 16;
/// Upper bound on the distinct-value set: past this the column is
/// unambiguously continuous, so counting further wastes memory.
const DISTINCT_CAP: usize = 64;

impl BColumnProbe {
    /// Accumulates one residue's backbone B values. `values` may contain NaN
    /// for missing atoms; `ca` is the CA value used for the per-residue
    /// statistics (NaN when CA is absent).
    pub fn record_residue(&mut self, values: &[f32], acc: &mut ProbeAccumulator, ca: f32) {
        let finite: Vec<f32> = values.iter().copied().filter(|v| v.is_finite()).collect();
        if finite.len() >= 2 {
            self.residues_probed += 1;
            let lo = finite.iter().cloned().fold(f32::INFINITY, f32::min);
            let hi = finite.iter().cloned().fold(f32::NEG_INFINITY, f32::max);
            if hi - lo <= UNIFORM_EPS {
                self.residues_uniform += 1;
            }
        }
        if ca.is_finite() {
            acc.push(ca);
        }
    }

    /// Finalises the running statistics.
    pub fn finish(&mut self, acc: &ProbeAccumulator) {
        self.finite_values = acc.n;
        self.distinct_values = acc.distinct_values();
        if acc.n == 0 {
            self.min = f32::NAN;
            self.max = f32::NAN;
            self.mean = f32::NAN;
            self.stddev = f32::NAN;
            return;
        }
        self.min = acc.min;
        self.max = acc.max;
        let n = acc.n as f64;
        let mean = acc.sum / n;
        let var = (acc.sum_sq / n - mean * mean).max(0.0);
        self.mean = mean as f32;
        self.stddev = var.sqrt() as f32;
    }

    pub fn uniform_fraction(&self) -> f32 {
        if self.residues_probed == 0 {
            f32::NAN
        } else {
            self.residues_uniform as f32 / self.residues_probed as f32
        }
    }

    /// Decides what the column holds. `source` is the user's override.
    pub fn classify(&self, source: ConfidenceSource) -> BColumnVerdict {
        if self.finite_values == 0 {
            return BColumnVerdict {
                kind: BColumnKind::Absent,
                scale: 1.0,
                reason: "no_finite_values",
            };
        }
        let scale = if self.max <= 1.0 { 100.0 } else { 1.0 };
        match source {
            ConfidenceSource::Plddt => BColumnVerdict {
                kind: BColumnKind::Plddt,
                scale,
                reason: "forced_by_flag",
            },
            ConfidenceSource::BFactor => BColumnVerdict {
                kind: BColumnKind::BFactor,
                scale: 1.0,
                reason: "forced_by_flag",
            },
            ConfidenceSource::Auto => self.classify_auto(scale),
        }
    }

    fn classify_auto(&self, scale: f32) -> BColumnVerdict {
        if self.experimental_metadata {
            return BColumnVerdict {
                kind: BColumnKind::BFactor,
                scale: 1.0,
                reason: "experimental_metadata",
            };
        }
        if self.predictor_metadata {
            return BColumnVerdict {
                kind: BColumnKind::Plddt,
                scale,
                reason: "predictor_metadata",
            };
        }
        let in_range = self.min >= 0.0 && self.max <= PLDDT_MAX;
        if !in_range {
            return BColumnVerdict {
                kind: BColumnKind::BFactor,
                scale: 1.0,
                reason: "outside_plddt_range",
            };
        }
        // Compare on the 0–100 scale so a 0–1 file is judged by the same
        // yardstick as a 0–100 one.
        if self.stddev * scale < STDDEV_MIN {
            return BColumnVerdict {
                kind: BColumnKind::BFactor,
                scale: 1.0,
                reason: "constant_column",
            };
        }
        if self.finite_values >= DISTINCT_MIN_SAMPLE && self.distinct_values < DISTINCT_MIN {
            return BColumnVerdict {
                kind: BColumnKind::BFactor,
                scale: 1.0,
                reason: "binned_column",
            };
        }
        let uniform = self.uniform_fraction();
        if uniform.is_nan() {
            // Only one backbone atom per residue was available (CA-only
            // trace): the per-residue test cannot run. Without metadata we
            // refuse to guess.
            return BColumnVerdict {
                kind: BColumnKind::BFactor,
                scale: 1.0,
                reason: "cannot_probe_per_residue",
            };
        }
        if uniform >= UNIFORM_FRACTION_MIN {
            BColumnVerdict {
                kind: BColumnKind::Plddt,
                scale,
                reason: "per_residue_uniform",
            }
        } else {
            BColumnVerdict {
                kind: BColumnKind::BFactor,
                scale: 1.0,
                reason: "per_atom_variation",
            }
        }
    }
}

/// Running sums for the per-residue statistics (kept separate so the probe
/// itself stays `Copy`-cheap to report).
#[derive(Debug, Clone, Default)]
pub struct ProbeAccumulator {
    n: usize,
    sum: f64,
    sum_sq: f64,
    min: f32,
    max: f32,
    /// Values seen, keyed at 0.01 resolution. Capped: once the column has
    /// shown itself to be continuous there is nothing left to learn, and an
    /// unbounded set would grow with a 100 000-residue assembly.
    distinct: std::collections::HashSet<i32>,
}

impl ProbeAccumulator {
    pub fn new() -> Self {
        Self {
            n: 0,
            sum: 0.0,
            sum_sq: 0.0,
            min: f32::INFINITY,
            max: f32::NEG_INFINITY,
            distinct: std::collections::HashSet::new(),
        }
    }

    fn distinct_values(&self) -> usize {
        self.distinct.len()
    }

    fn push(&mut self, v: f32) {
        self.n += 1;
        if self.distinct.len() < DISTINCT_CAP {
            self.distinct.insert((v * 100.0).round() as i32);
        }
        self.sum += v as f64;
        self.sum_sq += (v as f64) * (v as f64);
        if v < self.min {
            self.min = v;
        }
        if v > self.max {
            self.max = v;
        }
    }
}

/// Outcome of [`BColumnProbe::classify`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BColumnVerdict {
    pub kind: BColumnKind,
    /// Multiplier that brings the column onto the 0–100 pLDDT scale
    /// (100 for files that write 0–1, otherwise 1).
    pub scale: f32,
    /// Machine-readable justification, echoed into the report.
    pub reason: &'static str,
}

/// What ends up in the JSON report so the decision is auditable.
#[derive(Debug, Clone, Serialize)]
pub struct ConfidenceProvenance {
    /// Requested interpretation (`auto`, `plddt`, `b-factor`).
    pub source: &'static str,
    /// What the column was taken to hold.
    pub b_column: BColumnKind,
    pub reason: &'static str,
    pub residues_probed: usize,
    /// Fraction of probed residues with one value on every backbone atom.
    pub uniform_fraction: f32,
    pub min: f32,
    pub max: f32,
    pub predictor_metadata: bool,
    /// The file states an experimental method; vetoes the pLDDT reading.
    pub experimental_metadata: bool,
    /// Distinct per-residue values (capped at 64).
    pub distinct_values: usize,
    /// Multiplier applied to the column before storing it as pLDDT.
    pub scale_applied: f32,
}

impl Default for ConfidenceProvenance {
    fn default() -> Self {
        Self {
            source: "auto",
            b_column: BColumnKind::Absent,
            reason: "not_parsed",
            residues_probed: 0,
            uniform_fraction: f32::NAN,
            min: f32::NAN,
            max: f32::NAN,
            predictor_metadata: false,
            experimental_metadata: false,
            distinct_values: 0,
            scale_applied: 1.0,
        }
    }
}

impl ConfidenceProvenance {
    pub fn from_probe(
        source: ConfidenceSource,
        probe: &BColumnProbe,
        verdict: BColumnVerdict,
    ) -> Self {
        Self {
            source: source.as_str(),
            b_column: verdict.kind,
            reason: verdict.reason,
            residues_probed: probe.residues_probed,
            uniform_fraction: probe.uniform_fraction(),
            min: probe.min,
            max: probe.max,
            predictor_metadata: probe.predictor_metadata,
            experimental_metadata: probe.experimental_metadata,
            distinct_values: probe.distinct_values,
            scale_applied: verdict.scale,
        }
    }
}

/// Markers that identify a predicted model in free-text metadata. Matched
/// case-insensitively against header records only (PDB `HEADER`/`TITLE`/
/// `COMPND`/`REMARK`/`EXPDTA`, mmCIF non-loop items before `_atom_site`), so
/// a chain named "AF" or a ligand called "BOLTZ" cannot trigger it.
const PREDICTOR_MARKERS: &[&str] = &[
    "ALPHAFOLD",
    "ESMFOLD",
    "COLABFOLD",
    "OPENFOLD",
    "ROSETTAFOLD",
    "RFDIFFUSION",
    "OMEGAFOLD",
    "BOLTZ-",
    "CHAI-1",
    "PLDDT",
    "THEORETICAL MODEL",
    "_MA_QA_METRIC",
    "_MA_MODEL_LIST",
];

/// Metadata that only a deposited experimental structure carries. Matched as
/// a prefix against header records, so it cannot be triggered by free text.
const EXPERIMENT_MARKERS: &[&str] = &[
    "_EXPTL.METHOD",
    "_EXPTL_CRYSTAL",
    "_REFINE.",
    "_REFINE_HIST.",
    "_REFLNS.",
    "_EM_3D_RECONSTRUCTION.",
    "_DIFFRN.",
    "_CELL.LENGTH_A",
];

/// True if `text` (one header line, any case) names a structure predictor.
pub fn line_names_predictor(text: &str) -> bool {
    let upper = text.to_ascii_uppercase();
    PREDICTOR_MARKERS.iter().any(|m| upper.contains(m))
}

/// True if `text` (one header line, any case) records an experiment.
///
/// `EXPDTA THEORETICAL MODEL` is deliberately *not* experimental: that is how
/// pre-mmCIF predicted models identify themselves, and
/// [`line_names_predictor`] already claims it.
pub fn line_names_experiment(text: &str) -> bool {
    let upper = text.trim_start().to_ascii_uppercase();
    if upper.starts_with("EXPDTA") {
        return !upper.contains("THEORETICAL MODEL") && !upper.contains("PREDIC");
    }
    EXPERIMENT_MARKERS.iter().any(|m| upper.starts_with(m))
}

/// True for PDB record types whose free text may legitimately mention a
/// predictor.
pub fn is_pdb_header_record(line: &str) -> bool {
    line.starts_with("HEADER")
        || line.starts_with("TITLE ")
        || line.starts_with("COMPND")
        || line.starts_with("REMARK")
        || line.starts_with("EXPDTA")
        || line.starts_with("KEYWDS")
        || line.starts_with("JRNL  ")
}

#[cfg(test)]
#[path = "confidence_tests.rs"]
mod tests;
