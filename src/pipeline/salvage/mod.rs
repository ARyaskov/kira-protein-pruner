use anyhow::{Context, Result, anyhow};
use rayon::prelude::*;
use serde::Serialize;
use std::cmp::Ordering;
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};

use crate::core::{
    Batch, RunReport, Stage, Stage2DesignabilityStats, Stage2DomainStats, Stage2FlexibleStats,
    Stage2SecondaryStats, Stage2StabilityStats, Stage2Stats,
};
use crate::pipeline::geometry::{GeometryConfig, GeometryReport, run_geometry_stage};
use crate::pipeline::interface::InterfaceConfig;

#[derive(Debug, Serialize, Clone)]
pub struct SalvageScore {
    pub score: f32,
    pub len_score: f32,
    pub contact_score: f32,
    pub loop_score: f32,
    pub purity_score: f32,
}

#[derive(Debug, Serialize, Clone)]
pub struct SalvageCandidate {
    /// Internal dense chain index; not part of the report.
    #[serde(skip)]
    pub chain_id: u8,
    /// Author chain label as written in the input (`A`, `H`, `AB` …).
    pub chain: String,
    /// Author residue number of the first residue, insertion code included.
    pub auth_start: String,
    /// Author residue number of the last residue, insertion code included.
    pub auth_end: String,
    /// Index of the first residue in the whole protein; not part of the
    /// report, used to write the candidate's coordinates out.
    #[serde(skip)]
    pub global_start: usize,
    pub start_res: usize,
    pub end_res: usize,
    pub kept_residues: usize,
    pub stage2: Stage2Stats,
    pub stage2_1: Stage2DomainStats,
    pub stage2_5: Stage2SecondaryStats,
    pub stage2_2: Stage2FlexibleStats,
    pub stage2_3: Stage2StabilityStats,
    pub stage2_4: Stage2DesignabilityStats,
    pub stage3_0: Option<crate::core::Stage3InterfaceStats>,
    pub stage3_1: Option<crate::core::Stage3PackingStats>,
    pub stage3_2: Option<crate::core::Stage3SymmetryStats>,
    pub stage3_3: Option<crate::core::Stage3MotifStats>,
    pub stage4_0: Option<crate::core::Stage4ModeVerdicts>,
    pub stage4_1: Option<crate::core::Stage4RecommendationStats>,
    pub geometry: Option<GeometryReport>,
    pub salvage_score: SalvageScore,
}

pub struct Stage3SalvageCandidates {
    min_len: usize,
    top_k: usize,
    min_score: Option<f32>,
    target_len: usize,
    max_loop_fraction: f32,
    min_loop_fraction: f32,
    emit_dir: Option<PathBuf>,
    emit_mmcif_dir: Option<PathBuf>,
    rg_min_mult: f32,
    rg_max_mult: f32,
    min_contacts: f32,
    max_fragments: usize,
    min_helix_len: usize,
    min_strand_len: usize,
    min_hlh: usize,
    long_loop_min_len: usize,
    domain_min_residues: usize,
    domain_min_density: f32,
    enable_stage3_0: bool,
    enable_stage3_1: bool,
    enable_stage3_2: bool,
    enable_stage3_3: bool,
    enable_stage4_0: bool,
    allow_multidomain: bool,
    geometry_config: Option<GeometryConfig>,
    interface_config: Option<InterfaceConfig>,
}

impl Stage3SalvageCandidates {
    pub fn new(
        min_len: usize,
        top_k: usize,
        min_score: Option<f32>,
        target_len: usize,
        max_loop_fraction: f32,
        min_loop_fraction: f32,
        emit_dir: Option<PathBuf>,
        rg_min_mult: f32,
        rg_max_mult: f32,
        min_contacts: f32,
        max_fragments: usize,
        min_helix_len: usize,
        min_strand_len: usize,
        min_hlh: usize,
        long_loop_min_len: usize,
        domain_min_residues: usize,
        domain_min_density: f32,
        enable_stage3_0: bool,
        enable_stage3_1: bool,
        enable_stage3_2: bool,
        enable_stage3_3: bool,
        enable_stage4_0: bool,
        allow_multidomain: bool,
        geometry_config: Option<GeometryConfig>,
        interface_config: Option<InterfaceConfig>,
    ) -> Self {
        Self {
            min_len,
            top_k,
            min_score,
            target_len,
            max_loop_fraction,
            min_loop_fraction,
            emit_dir,
            emit_mmcif_dir: None,
            rg_min_mult,
            rg_max_mult,
            min_contacts,
            max_fragments,
            min_helix_len,
            min_strand_len,
            min_hlh,
            long_loop_min_len,
            domain_min_residues,
            domain_min_density,
            enable_stage3_0,
            enable_stage3_1,
            enable_stage3_2,
            enable_stage3_3,
            enable_stage4_0,
            allow_multidomain,
            geometry_config,
            interface_config,
        }
    }

    pub fn with_mmcif_output(mut self, directory: Option<PathBuf>) -> Self {
        self.emit_mmcif_dir = directory;
        self
    }
}

impl Stage for Stage3SalvageCandidates {
    fn name(&self) -> &'static str {
        "stage3_salvage_candidates"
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

        // Candidate collection is independent per protein; a batch runs
        // it in parallel and the per-protein bookkeeping below stays in
        // input order.
        let emit_stats = crate::core::stats::enabled();
        let collected: Vec<Result<Vec<SalvageCandidate>>> = (0..batch.proteins.len())
            .into_par_iter()
            .map(|idx| {
                let labels = batch
                    .secondary_labels
                    .get(idx)
                    .and_then(|val| val.as_deref());
                let start = std::time::Instant::now();
                let candidates = collect_candidates(
                    &batch.proteins[idx],
                    &batch.bad_masks[idx],
                    self.min_len,
                    self.rg_min_mult,
                    self.rg_max_mult,
                    self.min_contacts,
                    self.max_fragments,
                    self.min_helix_len,
                    self.min_strand_len,
                    self.max_loop_fraction,
                    self.min_loop_fraction,
                    self.min_hlh,
                    self.long_loop_min_len,
                    self.target_len,
                    self.min_score,
                    self.domain_min_residues,
                    self.domain_min_density,
                    self.enable_stage3_0,
                    self.enable_stage3_1,
                    self.enable_stage3_2,
                    self.enable_stage3_3,
                    self.enable_stage4_0,
                    self.allow_multidomain,
                    labels,
                    self.geometry_config.as_ref(),
                    self.interface_config.as_ref(),
                )?;
                if emit_stats {
                    eprintln!(
                        "stage3_salvage: {:.3} ms ({} candidates, labels: {})",
                        start.elapsed().as_secs_f64() * 1000.0,
                        candidates.len(),
                        labels.is_some()
                    );
                }
                Ok(candidates)
            })
            .collect();

        for (idx, collected) in collected.into_iter().enumerate() {
            let protein = &batch.proteins[idx];
            let mut candidates = collected?;
            candidates.sort_by(|a, b| {
                b.salvage_score
                    .score
                    .partial_cmp(&a.salvage_score.score)
                    .unwrap_or(Ordering::Equal)
                    .then_with(|| b.kept_residues.cmp(&a.kept_residues))
                    .then_with(|| a.chain_id.cmp(&b.chain_id))
                    .then_with(|| a.start_res.cmp(&b.start_res))
            });

            if self.top_k > 0 && candidates.len() > self.top_k {
                candidates.truncate(self.top_k);
            }

            if let Some(dir) = &self.emit_dir {
                emit_candidates(
                    dir,
                    &report.entries[idx].input,
                    protein,
                    &candidates,
                    CandidateFormat::Pdb,
                )?;
            }
            if let Some(dir) = &self.emit_mmcif_dir {
                emit_candidates(
                    dir,
                    &report.entries[idx].input,
                    protein,
                    &candidates,
                    CandidateFormat::Mmcif,
                )?;
            }

            let entry = &mut report.entries[idx];
            let (ready_count, best_ready) = ready_summary(
                candidates.as_slice(),
                self.min_len,
                self.min_contacts,
                self.max_loop_fraction,
            );
            entry.salvage_ready_count = Some(ready_count);
            entry.salvage_best_ready = Some(best_ready);
            entry.salvage_candidates = Some(candidates.clone());
            entry.input_verdict = Some(if entry.reject { "REJECT" } else { "ACCEPT" }.to_string());
            entry.salvage_verdict = Some(
                if candidates.is_empty() {
                    "NONE"
                } else if ready_count > 0 {
                    "HAS_CANDIDATES"
                } else {
                    "STABILIZABLE"
                }
                .to_string(),
            );
            if !candidates.is_empty() && ready_count == 0 {
                entry.recommended_action = Some("loop_redesign".to_string());
            }
        }

        Ok(())
    }
}

/// Contact cutoff for the per-segment graph, matching the rest of the
/// pipeline.
const SEGMENT_CONTACT_CUTOFF: f32 = 8.0;

/// One candidate segment, located before any analysis runs.
struct Segment {
    chain_id: u8,
    /// Index of the segment's first residue in the whole protein.
    global_start: usize,
    /// Index of the segment's first residue within its chain.
    chain_offset: usize,
    len: usize,
}

/// Finds the maximal runs of unmasked residues inside each chain.
fn find_segments(protein: &crate::core::Protein, mask: &[u8], min_len: usize) -> Vec<Segment> {
    let n = protein.n_res;
    let mut out = Vec::new();
    let mut chain_start = 0usize;
    while chain_start < n {
        let chain_id = protein.chain_id[chain_start];
        let mut chain_end = chain_start + 1;
        while chain_end < n && protein.chain_id[chain_end] == chain_id {
            chain_end += 1;
        }
        let mut i = chain_start;
        while i < chain_end {
            if mask[i] != 0 {
                i += 1;
                continue;
            }
            let seg_start = i;
            while i < chain_end && mask[i] == 0 {
                i += 1;
            }
            let len = i - seg_start;
            if len >= min_len {
                out.push(Segment {
                    chain_id,
                    global_start: seg_start,
                    chain_offset: seg_start - chain_start,
                    len,
                });
            }
        }
        chain_start = chain_end;
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn collect_candidates(
    protein: &crate::core::Protein,
    mask: &[u8],
    min_len: usize,
    rg_min_mult: f32,
    rg_max_mult: f32,
    min_contacts: f32,
    max_fragments: usize,
    min_helix_len: usize,
    min_strand_len: usize,
    max_loop_fraction: f32,
    min_loop_fraction: f32,
    min_hlh: usize,
    long_loop_min_len: usize,
    target_len: usize,
    min_score: Option<f32>,
    domain_min_residues: usize,
    domain_min_density: f32,
    enable_stage3_0: bool,
    enable_stage3_1: bool,
    enable_stage3_2: bool,
    enable_stage3_3: bool,
    enable_stage4_0: bool,
    allow_multidomain: bool,
    labels: Option<&[u8]>,
    geometry_config: Option<&GeometryConfig>,
    interface_config: Option<&InterfaceConfig>,
) -> Result<Vec<SalvageCandidate>> {
    if mask.len() != protein.n_res {
        return Err(anyhow!("bad mask length mismatch"));
    }

    let segments = find_segments(protein, mask, min_len);

    // Each segment is analysed independently on its own slice, so the work
    // parallelises with no shared state.
    let results: Vec<Result<Option<SalvageCandidate>>> = segments
        .par_iter()
        .map(|seg| {
            analyse_segment(
                protein,
                seg,
                rg_min_mult,
                rg_max_mult,
                min_contacts,
                max_fragments,
                min_helix_len,
                min_strand_len,
                max_loop_fraction,
                min_loop_fraction,
                min_hlh,
                long_loop_min_len,
                target_len,
                min_score,
                domain_min_residues,
                domain_min_density,
                enable_stage3_0,
                enable_stage3_1,
                enable_stage3_2,
                enable_stage3_3,
                enable_stage4_0,
                allow_multidomain,
                labels,
                geometry_config,
                interface_config,
            )
        })
        .collect();

    let mut out = Vec::with_capacity(results.len());
    for r in results {
        if let Some(candidate) = r? {
            out.push(candidate);
        }
    }
    Ok(out)
}

/// Analyses one segment on a slice of the protein.
///
/// The cheap stages run first and the score gate is applied before the
/// expensive ones: `min_score` used to be checked only after domain
/// detection, interface analysis, packing, symmetry, motifs and the whole
/// geometry suite had already run on a candidate that was then thrown away.
#[allow(clippy::too_many_arguments)]
fn analyse_segment(
    protein: &crate::core::Protein,
    seg: &Segment,
    rg_min_mult: f32,
    rg_max_mult: f32,
    min_contacts: f32,
    max_fragments: usize,
    min_helix_len: usize,
    min_strand_len: usize,
    max_loop_fraction: f32,
    min_loop_fraction: f32,
    min_hlh: usize,
    long_loop_min_len: usize,
    target_len: usize,
    min_score: Option<f32>,
    domain_min_residues: usize,
    domain_min_density: f32,
    enable_stage3_0: bool,
    enable_stage3_1: bool,
    enable_stage3_2: bool,
    enable_stage3_3: bool,
    enable_stage4_0: bool,
    allow_multidomain: bool,
    labels: Option<&[u8]>,
    geometry_config: Option<&GeometryConfig>,
    interface_config: Option<&InterfaceConfig>,
) -> Result<Option<SalvageCandidate>> {
    let sub = protein.slice(seg.global_start, seg.len);
    let sub_mask = vec![0u8; sub.n_res];
    let sub_labels: Option<Vec<u8>> = labels.and_then(|l| {
        if l.len() == protein.n_res {
            Some(l[seg.global_start..seg.global_start + seg.len].to_vec())
        } else {
            None
        }
    });
    // One grid-built graph per segment, shared by every stage that wants it.
    let graph =
        crate::core::contact_graph::build_contact_graph(&sub, &sub_mask, SEGMENT_CONTACT_CUTOFF);

    // --- cheap stages, needed for the score ---------------------------
    let (stage2, _) = crate::pipeline::topology_basic::compute_topology_stats(
        &sub,
        &sub_mask,
        rg_min_mult,
        rg_max_mult,
        min_contacts,
        max_fragments,
        Some(&graph),
    )?;

    let (stage2_5, _) = match sub_labels.as_deref() {
        Some(l) => crate::pipeline::secondary::compute_secondary_stats_from_labels(
            &sub,
            &sub_mask,
            l,
            min_helix_len,
            min_strand_len,
            max_loop_fraction,
            min_hlh,
            long_loop_min_len,
        )?,
        None => crate::pipeline::secondary::compute_secondary_stats(
            &sub,
            &sub_mask,
            min_helix_len,
            min_strand_len,
            max_loop_fraction,
            min_hlh,
            long_loop_min_len,
        )?,
    };

    let score = compute_salvage_score(
        seg.len,
        target_len,
        stage2.contacts_per_residue,
        stage2_5.loop_fraction,
        stage2.largest_fragment_fraction,
        max_loop_fraction,
        min_loop_fraction,
    );
    if let Some(min_score) = min_score {
        if score.score < min_score {
            return Ok(None);
        }
    }

    // --- domain detection and the multi-domain filter ------------------
    let stage2_1 = crate::pipeline::domain::compute_domain_stats_with_graph(
        &sub,
        &sub_mask,
        &graph,
        domain_min_residues,
        domain_min_density,
    )?;
    if !allow_multidomain && stage2_1.domain_count > 1 {
        return Ok(None);
    }

    // --- the rest ------------------------------------------------------
    let stage2_2 = crate::pipeline::flexible::compute_flexible_stats_with_graph(
        &sub,
        &sub_mask,
        &graph,
        sub_labels.as_deref(),
        min_helix_len,
        min_strand_len,
    )?;
    let stage2_3 =
        crate::pipeline::stability::compute_stability_stats(&sub, &sub_mask, &stage2, &stage2_5)?;
    let stage2_4 = crate::pipeline::designability::compute_designability_stats(
        &stage2_1, &stage2_3, &stage2_5,
    );

    let stage3_0 = if enable_stage3_0 {
        Some(
            crate::pipeline::interface::compute_interface_stats_with_graph(
                &sub,
                &sub_mask,
                Some(&graph),
                interface_config,
            )?,
        )
    } else {
        None
    };
    let stage3_1 = if enable_stage3_1 {
        Some(crate::pipeline::packing::compute_packing_stats(
            &sub, &sub_mask,
        )?)
    } else {
        None
    };
    let stage3_2 = if enable_stage3_2 {
        Some(crate::pipeline::symmetry::compute_symmetry_stats(
            &sub, &sub_mask,
        )?)
    } else {
        None
    };
    let stage3_3 = if enable_stage3_3 {
        Some(crate::pipeline::motif::compute_motif_stats(
            &sub,
            &sub_mask,
            sub_labels.as_deref(),
            min_helix_len,
            min_strand_len,
        )?)
    } else {
        None
    };
    let stage4_0 = if enable_stage4_0 {
        match (&stage3_0, &stage3_1, &stage3_3) {
            (Some(interface), Some(packing), Some(motif)) => {
                Some(crate::pipeline::verdict::compute_mode_verdicts(
                    &stage2_5, &stage2_3, interface, packing, motif,
                ))
            }
            _ => None,
        }
    } else {
        None
    };

    let geometry = geometry_config.map(|cfg| run_geometry_stage(&sub, &sub_mask, cfg));

    Ok(Some(SalvageCandidate {
        chain_id: seg.chain_id,
        chain: sub.chain_label_of(seg.chain_id),
        auth_start: sub.auth_residue(0),
        auth_end: sub.auth_residue(sub.n_res.saturating_sub(1)),
        global_start: seg.global_start,
        // Reported positions stay relative to the chain, as before; the
        // per-stage spans inside are relative to the segment because they
        // were computed on the slice.
        start_res: seg.chain_offset,
        end_res: seg.chain_offset + seg.len - 1,
        kept_residues: seg.len,
        stage2,
        stage2_1,
        stage2_5,
        stage2_2,
        stage2_3,
        stage2_4,
        stage3_0,
        stage3_1,
        stage3_2,
        stage3_3,
        stage4_0,
        stage4_1: None,
        geometry,
        salvage_score: score,
    }))
}

fn compute_salvage_score(
    kept_residues: usize,
    target_len: usize,
    contacts_per_residue: f32,
    loop_fraction: f32,
    purity_score: f32,
    max_loop_fraction: f32,
    min_loop_fraction: f32,
) -> SalvageScore {
    let len_score = (kept_residues as f32 / target_len as f32).min(1.0);
    let contact_score = (contacts_per_residue / 4.0).clamp(0.0, 1.0);
    let denom = (max_loop_fraction - min_loop_fraction).max(1e-6);
    let loop_score = ((max_loop_fraction - loop_fraction) / denom).clamp(0.0, 1.0);
    let purity_score = purity_score.clamp(0.0, 1.0);
    let score = 0.30 * len_score + 0.30 * contact_score + 0.25 * loop_score + 0.15 * purity_score;
    SalvageScore {
        score,
        len_score,
        contact_score,
        loop_score,
        purity_score,
    }
}

enum CandidateFormat {
    Pdb,
    Mmcif,
}

fn emit_candidates(
    dir: &Path,
    input: &str,
    protein: &crate::core::Protein,
    candidates: &[SalvageCandidate],
    format: CandidateFormat,
) -> Result<()> {
    if candidates.is_empty() {
        return Ok(());
    }
    std::fs::create_dir_all(dir).context("create salvage output dir")?;
    let stem = Path::new(input)
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("input");

    let extension = match format {
        CandidateFormat::Pdb => "pdb",
        CandidateFormat::Mmcif => "cif",
    };
    for (rank, cand) in candidates.iter().enumerate() {
        let filename = format!(
            "{}_chain{}_{}_{}_rank{}.{extension}",
            stem,
            filename_component(&cand.chain),
            cand.auth_start,
            cand.auth_end,
            rank + 1
        );
        let path = dir.join(filename);
        let mut file = File::create(&path).with_context(|| format!("write {}", path.display()))?;
        match format {
            CandidateFormat::Pdb => write_candidate_pdb(&mut file, protein, cand)?,
            CandidateFormat::Mmcif => crate::core::structure_output::write_mmcif_fragment(
                &mut file,
                protein,
                cand.global_start..cand.global_start + cand.kept_residues,
            )?,
        }
    }
    Ok(())
}

fn filename_component(label: &str) -> String {
    use std::fmt::Write as _;
    let mut name = String::new();
    for byte in label.bytes() {
        if byte.is_ascii_alphanumeric() || matches!(byte, b'-' | b'_') {
            name.push(char::from(byte));
        } else {
            write!(name, "%{byte:02X}").expect("writing to a string");
        }
    }
    name
}

fn ready_summary(
    candidates: &[SalvageCandidate],
    min_len: usize,
    min_contacts: f32,
    max_loop_fraction: f32,
) -> (usize, bool) {
    let mut ready_count = 0usize;
    let mut best_ready = false;
    for (idx, cand) in candidates.iter().enumerate() {
        let ready = cand.kept_residues >= min_len
            && cand.stage2.contacts_per_residue >= min_contacts
            && cand.stage2_5.loop_fraction <= max_loop_fraction;
        if ready {
            ready_count += 1;
            if idx == 0 {
                best_ready = true;
            }
        }
    }
    (ready_count, best_ready)
}

fn write_candidate_pdb<W: Write>(
    out: &mut W,
    protein: &crate::core::Protein,
    cand: &SalvageCandidate,
) -> Result<()> {
    let mut serial = 1usize;
    let chain_id = cand
        .chain
        .chars()
        .next()
        .filter(|id| id.is_ascii_alphanumeric())
        .unwrap_or('A');
    if cand.chain != chain_id.to_string() {
        writeln!(
            out,
            "REMARK 950 CHAIN_MAP {chain_id} {}",
            serde_json::to_string(&cand.chain)?
        )?;
    }
    let [offset_x, offset_y, offset_z] = protein.center_offset;
    let first = cand.global_start;
    let last = first + cand.kept_residues;
    if last > protein.n_res {
        return Err(anyhow!("candidate range exceeds protein length"));
    }

    for idx in first..last {
        // Keep the author numbering so the fragment can be mapped back onto
        // the input structure (and onto UniProt/annotations) without a
        // lookup table.
        let res_seq = protein.auth_seq(idx);
        let ins_code = protein.ins_code_of(idx).unwrap_or(' ');
        let res_name = crate::core::residues::three_letter(protein.aa[idx]);
        write_atom(
            out,
            serial,
            "N",
            res_name,
            chain_id,
            res_seq,
            ins_code,
            protein.n_x[idx] + offset_x,
            protein.n_y[idx] + offset_y,
            protein.n_z[idx] + offset_z,
        )?;
        serial += 1;
        write_atom(
            out,
            serial,
            "CA",
            res_name,
            chain_id,
            res_seq,
            ins_code,
            protein.ca_x[idx] + offset_x,
            protein.ca_y[idx] + offset_y,
            protein.ca_z[idx] + offset_z,
        )?;
        serial += 1;
        write_atom(
            out,
            serial,
            "C",
            res_name,
            chain_id,
            res_seq,
            ins_code,
            protein.c_x[idx] + offset_x,
            protein.c_y[idx] + offset_y,
            protein.c_z[idx] + offset_z,
        )?;
        serial += 1;
        write_atom(
            out,
            serial,
            "O",
            res_name,
            chain_id,
            res_seq,
            ins_code,
            protein.o_x[idx] + offset_x,
            protein.o_y[idx] + offset_y,
            protein.o_z[idx] + offset_z,
        )?;
        serial += 1;
    }
    writeln!(out, "END")?;
    Ok(())
}

fn write_atom<W: Write>(
    out: &mut W,
    serial: usize,
    name: &str,
    res_name: &str,
    chain_id: char,
    res_seq: i32,
    ins_code: char,
    x: f32,
    y: f32,
    z: f32,
) -> Result<()> {
    if x.is_nan() || y.is_nan() || z.is_nan() {
        return Ok(());
    }
    // Atom names shorter than four characters start in column 14, so
    // the element lands in columns 13-14 as parsers expect. Serial numbers
    // past 99999 and residue numbers past 9999 use hybrid-36, which
    // PyMOL, ChimeraX, cctbx and Biopython read back.
    let padded_name = if name.len() < 4 {
        format!(" {name:<3}")
    } else {
        name.to_string()
    };
    let element = &name[..1];
    writeln!(
        out,
        "ATOM  {} {padded_name} {:>3} {}{}{}   {:>8.3}{:>8.3}{:>8.3}  1.00  0.00          {:>2}",
        hybrid36(5, serial as i64),
        res_name,
        chain_id,
        hybrid36(4, res_seq as i64),
        ins_code,
        x,
        y,
        z,
        element
    )?;
    Ok(())
}

/// Hybrid-36 encoding of `value` in a field of `width` columns: plain
/// decimal while it fits, then base 36 with an upper-case leading letter,
/// then lower-case (the cctbx scheme). Values outside all three ranges
/// are written as `*` so the file is visibly, not silently, wrong.
fn hybrid36(width: u32, value: i64) -> String {
    const UPPER: &[u8] = b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ";
    const LOWER: &[u8] = b"0123456789abcdefghijklmnopqrstuvwxyz";
    let w = width as usize;
    if value >= 1 - 10i64.pow(width - 1) && value < 10i64.pow(width) {
        return format!("{value:>w$}");
    }
    let block = 26 * 36i64.pow(width - 1);
    let mut v = value - 10i64.pow(width);
    let digits = if (0..block).contains(&v) {
        UPPER
    } else {
        v -= block;
        if (0..block).contains(&v) {
            LOWER
        } else {
            return "*".repeat(w);
        }
    };
    v += 10 * 36i64.pow(width - 1);
    let mut out = vec![b'0'; w];
    for slot in out.iter_mut().rev() {
        *slot = digits[(v % 36) as usize];
        v /= 36;
    }
    String::from_utf8(out).expect("base-36 digits are ASCII")
}

#[cfg(test)]
mod writer_tests {
    use super::hybrid36;

    /// Reference values from the cctbx hybrid-36 test vectors.
    #[test]
    fn hybrid36_matches_cctbx() {
        assert_eq!(hybrid36(4, 0), "   0");
        assert_eq!(hybrid36(4, 9999), "9999");
        assert_eq!(hybrid36(4, -999), "-999");
        assert_eq!(hybrid36(4, 10000), "A000");
        assert_eq!(hybrid36(4, 10001), "A001");
        assert_eq!(hybrid36(4, 1223055), "ZZZZ");
        assert_eq!(hybrid36(4, 1223056), "a000");
        assert_eq!(hybrid36(4, 2436111), "zzzz");
        assert_eq!(hybrid36(4, 2436112), "****");
        assert_eq!(hybrid36(5, 99999), "99999");
        assert_eq!(hybrid36(5, 100000), "A0000");
        assert_eq!(hybrid36(5, 43770015), "ZZZZZ");
        assert_eq!(hybrid36(5, 43770016), "a0000");
        assert_eq!(hybrid36(5, 87440031), "zzzzz");
    }

    /// The written line keeps every column where the PDB format puts it,
    /// including the element symbol, for a residue past 9999.
    #[test]
    fn atom_line_has_fixed_columns() {
        let mut buf = Vec::new();
        super::write_atom(
            &mut buf, 123456, "CA", "GLY", 'B', 12345, ' ', 1.0, -2.5, 300.125,
        )
        .unwrap();
        let line = String::from_utf8(buf).unwrap();
        let line = line.trim_end_matches('\n');
        assert_eq!(&line[0..6], "ATOM  ");
        assert_eq!(&line[6..11], "A0I3K");
        assert_eq!(&line[12..16], " CA ");
        assert_eq!(&line[17..20], "GLY");
        assert_eq!(&line[21..22], "B");
        assert_eq!(&line[22..26], "A1T5");
        assert_eq!(&line[30..38], "   1.000");
        assert_eq!(&line[38..46], "  -2.500");
        assert_eq!(&line[46..54], " 300.125");
        assert_eq!(&line[76..78], " C");
    }
}
