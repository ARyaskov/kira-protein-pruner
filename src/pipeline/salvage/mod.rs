use anyhow::{Context, Result, anyhow};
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
    #[serde(rename = "chain", serialize_with = "serialize_chain_id")]
    pub chain_id: u8,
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

        for idx in 0..batch.proteins.len() {
            let protein = &batch.proteins[idx];
            let mask = &batch.bad_masks[idx];
            let labels = batch
                .secondary_labels
                .get(idx)
                .and_then(|val| val.as_deref());
            let contact_graph = batch
                .contact_graph_chain
                .get(idx)
                .and_then(|val| val.as_deref());
            let emit_stats = std::env::var("KIRA_PROTEIN_PRUNER_STATS").is_ok();
            let start = std::time::Instant::now();
            let mut candidates = collect_candidates(
                protein,
                mask,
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
                contact_graph,
                self.geometry_config.as_ref(),
                self.interface_config.as_ref(),
            )?;
            if emit_stats {
                eprintln!(
                    "stage3_salvage: {:.3} ms (labels: {}, graph: {})",
                    start.elapsed().as_secs_f64() * 1000.0,
                    labels.is_some(),
                    contact_graph.is_some()
                );
            }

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
                emit_candidates(dir, &report.entries[idx].input, protein, &candidates)?;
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
    contact_graph: Option<&[Vec<usize>]>,
    geometry_config: Option<&GeometryConfig>,
    interface_config: Option<&InterfaceConfig>,
) -> Result<Vec<SalvageCandidate>> {
    if mask.len() != protein.n_res {
        return Err(anyhow!("bad mask length mismatch"));
    }
    let mut out = Vec::new();

    let mut chain_start = 0usize;
    while chain_start < protein.n_res {
        let chain_id = protein.chain_id[chain_start];
        let mut chain_end = chain_start + 1;
        while chain_end < protein.n_res && protein.chain_id[chain_end] == chain_id {
            chain_end += 1;
        }

        let mut i = chain_start;
        while i < chain_end {
            if mask[i] != 0 {
                i += 1;
                continue;
            }
            let seg_start = i;
            let mut seg_len = 1usize;
            i += 1;
            while i < chain_end && mask[i] == 0 {
                seg_len += 1;
                i += 1;
            }
            if seg_len < min_len {
                continue;
            }

            let mut seg_mask = vec![1u8; protein.n_res];
            for idx in seg_start..(seg_start + seg_len) {
                seg_mask[idx] = 0;
            }

            let mut stage2_1 = crate::pipeline::domain::compute_domain_stats(
                protein,
                seg_mask.as_slice(),
                domain_min_residues,
                domain_min_density,
            )?;
            shift_domain_stats(&mut stage2_1, seg_start - chain_start);
            if !allow_multidomain && stage2_1.domain_count > 1 {
                continue;
            }

            // Reuse contact graph when available to avoid recomputing pairwise distances.
            let (stage2, _reject_reason) = crate::pipeline::topology_basic::compute_topology_stats(
                protein,
                seg_mask.as_slice(),
                rg_min_mult,
                rg_max_mult,
                min_contacts,
                max_fragments,
                contact_graph,
            )?;

            // Reuse parent secondary-structure labels when provided.
            let (stage2_5, _reject_reason) = if let Some(labels) = labels {
                crate::pipeline::secondary::compute_secondary_stats_from_labels(
                    protein,
                    seg_mask.as_slice(),
                    labels,
                    min_helix_len,
                    min_strand_len,
                    max_loop_fraction,
                    min_hlh,
                    long_loop_min_len,
                )?
            } else {
                crate::pipeline::secondary::compute_secondary_stats(
                    protein,
                    seg_mask.as_slice(),
                    min_helix_len,
                    min_strand_len,
                    max_loop_fraction,
                    min_hlh,
                    long_loop_min_len,
                )?
            };

            let mut stage2_2 = crate::pipeline::flexible::compute_flexible_stats(
                protein,
                seg_mask.as_slice(),
                min_helix_len,
                min_strand_len,
            )?;
            shift_flexible_stats(&mut stage2_2, seg_start - chain_start);

            let stage2_3 = crate::pipeline::stability::compute_stability_stats(
                protein,
                seg_mask.as_slice(),
                &stage2,
                &stage2_5,
            )?;

            let stage2_4 = crate::pipeline::designability::compute_designability_stats(
                &stage2_1, &stage2_3, &stage2_5,
            );

            let stage3_0 = if enable_stage3_0 {
                Some(
                    crate::pipeline::interface::compute_interface_stats_with_graph(
                        protein,
                        seg_mask.as_slice(),
                        contact_graph,
                        interface_config,
                    )?,
                )
            } else {
                None
            };
            let stage3_1 = if enable_stage3_1 {
                Some(crate::pipeline::packing::compute_packing_stats(
                    protein,
                    seg_mask.as_slice(),
                )?)
            } else {
                None
            };
            let stage3_2 = if enable_stage3_2 {
                Some(crate::pipeline::symmetry::compute_symmetry_stats(
                    protein,
                    seg_mask.as_slice(),
                )?)
            } else {
                None
            };
            let stage3_3 = if enable_stage3_3 {
                Some(crate::pipeline::motif::compute_motif_stats(
                    protein,
                    seg_mask.as_slice(),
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

            let score = compute_salvage_score(
                seg_len,
                target_len,
                stage2.contacts_per_residue,
                stage2_5.loop_fraction,
                stage2.largest_fragment_fraction,
                max_loop_fraction,
                min_loop_fraction,
            );

            if let Some(min_score) = min_score {
                if score.score < min_score {
                    continue;
                }
            }

            let geometry =
                geometry_config.map(|cfg| run_geometry_stage(protein, seg_mask.as_slice(), cfg));

            out.push(SalvageCandidate {
                chain_id,
                start_res: seg_start - chain_start,
                end_res: seg_start - chain_start + seg_len - 1,
                kept_residues: seg_len,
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
            });
        }

        chain_start = chain_end;
    }

    Ok(out)
}

fn shift_domain_stats(stats: &mut Stage2DomainStats, offset: usize) {
    if offset == 0 {
        return;
    }
    for domain in &mut stats.domains {
        domain.start_res = domain.start_res.saturating_sub(offset);
        domain.end_res = domain.end_res.saturating_sub(offset);
    }
}

fn shift_flexible_stats(stats: &mut Stage2FlexibleStats, offset: usize) {
    if offset == 0 {
        return;
    }
    for region in &mut stats.flexible_regions {
        region.start_res = region.start_res.saturating_sub(offset);
        region.end_res = region.end_res.saturating_sub(offset);
    }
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

fn emit_candidates(
    dir: &Path,
    input: &str,
    protein: &crate::core::Protein,
    candidates: &[SalvageCandidate],
) -> Result<()> {
    if candidates.is_empty() {
        return Ok(());
    }
    std::fs::create_dir_all(dir).context("create salvage output dir")?;
    let stem = Path::new(input)
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("input");

    for (rank, cand) in candidates.iter().enumerate() {
        let filename = format!(
            "{}_chain{}_{}_{}_rank{}.pdb",
            stem,
            cand.chain_id as char,
            cand.start_res + 1,
            cand.end_res + 1,
            rank + 1
        );
        let path = dir.join(filename);
        let mut file = File::create(&path).with_context(|| format!("write {}", path.display()))?;
        write_candidate_pdb(&mut file, protein, cand)?;
    }
    Ok(())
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
    let chain_id = cand.chain_id as char;
    let start = cand.start_res;
    let end = cand.end_res;

    let mut chain_start = 0usize;
    while chain_start < protein.n_res {
        if protein.chain_id[chain_start] == cand.chain_id {
            break;
        }
        chain_start += 1;
    }
    if chain_start == protein.n_res {
        return Err(anyhow!("chain not found for candidate"));
    }

    for i in start..=end {
        let idx = chain_start + i;
        let res_seq = i + 1;
        let res_name = aa_to_name(protein.aa[idx]);
        write_atom(
            out,
            serial,
            "N",
            res_name,
            chain_id,
            res_seq,
            protein.n_x[idx],
            protein.n_y[idx],
            protein.n_z[idx],
        )?;
        serial += 1;
        write_atom(
            out,
            serial,
            "CA",
            res_name,
            chain_id,
            res_seq,
            protein.ca_x[idx],
            protein.ca_y[idx],
            protein.ca_z[idx],
        )?;
        serial += 1;
        write_atom(
            out,
            serial,
            "C",
            res_name,
            chain_id,
            res_seq,
            protein.c_x[idx],
            protein.c_y[idx],
            protein.c_z[idx],
        )?;
        serial += 1;
        write_atom(
            out,
            serial,
            "O",
            res_name,
            chain_id,
            res_seq,
            protein.o_x[idx],
            protein.o_y[idx],
            protein.o_z[idx],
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
    res_seq: usize,
    x: f32,
    y: f32,
    z: f32,
) -> Result<()> {
    if x.is_nan() || y.is_nan() || z.is_nan() {
        return Ok(());
    }
    writeln!(
        out,
        "ATOM  {:>5} {:<4} {:>3} {}{:>4}    {:>8.3}{:>8.3}{:>8.3}  1.00  0.00",
        serial, name, res_name, chain_id, res_seq, x, y, z
    )?;
    Ok(())
}

fn aa_to_name(aa: u8) -> &'static str {
    match aa {
        0 => "ALA",
        1 => "CYS",
        2 => "ASP",
        3 => "GLU",
        4 => "PHE",
        5 => "GLY",
        6 => "HIS",
        7 => "ILE",
        8 => "LYS",
        9 => "LEU",
        10 => "MET",
        11 => "ASN",
        12 => "PRO",
        13 => "GLN",
        14 => "ARG",
        15 => "SER",
        16 => "THR",
        17 => "VAL",
        18 => "TRP",
        19 => "TYR",
        _ => "UNK",
    }
}

fn serialize_chain_id<S>(chain_id: &u8, serializer: S) -> Result<S::Ok, S::Error>
where
    S: serde::Serializer,
{
    let c = *chain_id as char;
    let s = c.to_string();
    serializer.serialize_str(&s)
}
