use clap::{Parser, ValueEnum};
use serde::Serialize;
use std::path::PathBuf;

#[derive(Copy, Clone, Debug, ValueEnum, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum BackendArg {
    Scalar,
    Simd,
}

#[derive(Copy, Clone, Debug, ValueEnum, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum DesignMode {
    Scaffold,
    Binder,
}

#[derive(Parser, Serialize)]
pub struct RunArgs {
    #[arg(
        short,
        long,
        required_unless_present_any = ["input_list", "input_manifest"],
        help = "Input PDB or mmCIF file. Repeat the flag to process several \
                inputs as one batch."
    )]
    pub input: Vec<PathBuf>,

    #[arg(
        long,
        help = "Text file with one input path per line (`#` starts a comment). \
                Combined with any --input."
    )]
    pub input_list: Option<PathBuf>,

    #[arg(
        long,
        help = "JSON Lines input manifest with a path, optional ID and confidence files per line"
    )]
    pub input_manifest: Option<PathBuf>,

    #[arg(
        long,
        help = "Record the ID of a biological assembly supplied in pre-expanded coordinates"
    )]
    pub assembly_id: Option<String>,

    #[arg(
        long,
        default_value_t = 0,
        help = "Worker threads for the batch (0 = all cores)."
    )]
    pub threads: usize,

    #[arg(
        long,
        help = "Optional TOML config file. Replaces hard-coded defaults; \
                explicit CLI flags still override config values."
    )]
    pub config: Option<PathBuf>,

    #[arg(long, help = "Write JSON report to file (stdout if omitted)")]
    pub report: Option<PathBuf>,

    #[arg(
        long,
        help = "Write versioned JSON Lines with one result or error per input"
    )]
    pub jsonl: bool,

    #[arg(
        long,
        help = "Write per-residue feature TSV to this path. One row per residue \
                with degree_8a, neighbor_count_10a, is_core/surface, \
                phi/psi/omega, rama_zone, sap_value, chemistry neighbours, \
                and more. Use this for downstream ΔΔG / topology-vs-mutation \
                analyses (e.g. Tsuboyama-style)."
    )]
    pub per_residue_tsv: Option<PathBuf>,

    #[arg(
        long,
        default_value_t = false,
        help = "Enable topological-fragility analysis under Gaussian noise."
    )]
    pub fragility_enable: bool,

    #[arg(
        long,
        default_value = "0.25,0.5,1.0",
        help = "Comma-separated σ values (Å) for fragility perturbation."
    )]
    pub fragility_sigmas: String,

    #[arg(
        long,
        default_value_t = 32,
        help = "Replicas per σ for fragility analysis."
    )]
    pub fragility_replicas: usize,

    #[arg(long, default_value_t = 0xC0FFEE_u64, help = "Fragility PRNG seed.")]
    pub fragility_seed: u64,

    #[arg(
        long,
        default_value_t = 0.30,
        help = "Max mean Jaccard distance at any σ before the protein is rejected."
    )]
    pub fragility_max_jaccard: f32,

    #[arg(
        long,
        default_value_t = false,
        help = "Emit short design-oriented JSON report"
    )]
    pub short: bool,

    #[arg(long, default_value_t = 0, help = "Max broken CA-CA bonds allowed")]
    pub max_broken_bonds: u32,

    #[arg(long, value_enum, default_value_t = BackendArg::Scalar, help = "Backend for CA-CA distances (scalar, simd)")]
    pub backend: BackendArg,

    #[arg(long, default_value_t = 1, help = "Bad region expansion (residues)")]
    pub bad_expand: usize,

    #[arg(long, help = "Reject if a bad region exceeds this length")]
    pub bad_max_region: Option<usize>,

    #[arg(
        long,
        default_value_t = 0.7,
        help = "Stage2 minimum Rg ratio (rg / expected for a globular chain                 of the same length, evaluated per chain)"
    )]
    pub stage2_rg_min: f32,

    #[arg(
        long,
        default_value_t = 1.8,
        help = "Stage2 maximum Rg ratio, evaluated on the least compact chain"
    )]
    pub stage2_rg_max: f32,

    #[arg(long, default_value_t = 3.0, help = "Stage2 min contacts per residue")]
    pub stage2_min_contacts: f32,

    #[arg(long, default_value_t = 3, help = "Stage2 max fragment count")]
    pub stage2_max_fragments: usize,

    #[arg(long, help = "Stage2 hard reject (no further stages)")]
    pub stage2_hard_reject: bool,

    #[arg(
        long,
        default_value_t = true,
        help = "Enable Stage2.1 domain detection"
    )]
    pub stage2_1: bool,

    #[arg(long, default_value_t = 80, help = "Stage2.1 minimum domain size")]
    pub stage2_1_min_domain_residues: usize,

    #[arg(
        long,
        default_value_t = 0.02,
        help = "Stage2.1 minimum internal contact density"
    )]
    pub stage2_1_min_density: f32,

    #[arg(long, default_value_t = 4, help = "Stage2.5 min helix length")]
    pub stage2_5_min_helix: usize,

    #[arg(long, default_value_t = 3, help = "Stage2.5 min strand length")]
    pub stage2_5_min_strand: usize,

    #[arg(long, default_value_t = 0.6, help = "Stage2.5 max loop fraction")]
    pub stage2_5_max_loop_fraction: f32,

    #[arg(
        long,
        help = "Stage2.5 min helix-loop-helix patterns. Default: 1 with                 --design-mode scaffold, otherwise 0 (an all-beta or alpha/beta                 fold is not a defect)."
    )]
    pub stage2_5_min_hlh: Option<usize>,

    #[arg(long, default_value_t = 6, help = "Stage2.5 min length for long loops")]
    pub stage2_5_long_loop_min_len: usize,

    #[arg(
        long,
        default_value_t = true,
        help = "Enable Stage2.2 flexible region classifier"
    )]
    pub stage2_2: bool,

    #[arg(
        long,
        default_value_t = true,
        help = "Enable Stage2.3 stability proxy scoring"
    )]
    pub stage2_3: bool,

    #[arg(
        long,
        default_value_t = true,
        help = "Enable Stage2.4 designability class"
    )]
    pub stage2_4: bool,

    #[arg(
        long,
        default_value_t = true,
        help = "Enable structure confidence validation stage"
    )]
    pub structure_confidence: bool,

    #[arg(
        long,
        default_value_t = true,
        help = "Enable generative output sanity stage"
    )]
    pub generative_sanity: bool,

    #[arg(long, help = "Design constraints JSON for generative sanity checks")]
    pub generative_constraints_json: Option<PathBuf>,

    #[arg(long, help = "Confidence JSON (pLDDT) sidecar path")]
    pub confidence_json: Option<PathBuf>,

    #[arg(
        long,
        help = "ModelCIF file containing local confidence and residue-pair PAE tables"
    )]
    pub modelcif_metrics: Option<PathBuf>,

    #[arg(
        long,
        default_value = "auto",
        value_parser = parse_confidence_source,
        help = "How to read the temperature-factor column: auto (decide from file                 metadata and the per-residue value pattern), plddt (the column is a                 predicted confidence), b-factor (experimental structure; the column                 is never used as pLDDT)"
    )]
    pub confidence_source: crate::core::ConfidenceSource,

    #[arg(
        long,
        default_value = "auto",
        value_parser = parse_ss_method,
        help = "Secondary-structure assignment: auto (DSSP when N/C/O are present,                 else the CA heuristic), dssp, or ca-heuristic"
    )]
    pub ss_method: crate::pipeline::secondary::SsMethod,

    #[arg(
        long,
        default_value = "auto",
        value_parser = parse_mmcif_parser,
        help = "mmCIF reader: auto (full reader, atom-site reader if it rejects the                 file), full, or atom-site"
    )]
    pub mmcif_parser: crate::core::mmcif::MmcifParser,

    #[arg(
        long,
        help = "Run the design-liability filters (cysteine, terminal tails, buried                 charges, aggregation stretches, loose core, strain). These judge a                 design, not a structure, so they are on only when --design-mode is                 given; pass true/false to force"
    )]
    pub binder_filters: Option<bool>,

    #[arg(long, help = "PAE JSON sidecar path")]
    pub pae_json: Option<PathBuf>,

    #[arg(
        long,
        default_value_t = true,
        help = "Enable Stage3.0 interface analysis"
    )]
    pub stage3_0: bool,

    #[arg(
        long,
        default_value_t = true,
        help = "Enable interface filters (area, contact density, buried polar, shape, energy)"
    )]
    pub interface_enable: bool,

    #[arg(long, default_value_t = true, help = "Enable interface area filter")]
    pub interface_area: bool,

    #[arg(
        long,
        default_value_t = true,
        help = "Enable interface contact density filter"
    )]
    pub interface_contact_density: bool,

    #[arg(
        long,
        default_value_t = true,
        help = "Enable buried polar interface filter"
    )]
    pub interface_buried_polar: bool,

    #[arg(
        long,
        default_value_t = true,
        help = "Enable shape complementarity filter"
    )]
    pub interface_shape: bool,

    #[arg(
        long,
        default_value_t = true,
        help = "Enable interface energy surrogate filter"
    )]
    pub interface_energy: bool,

    #[arg(
        long,
        default_value_t = true,
        help = "Enable Stage3.1 core packing analysis"
    )]
    pub stage3_1: bool,

    #[arg(
        long,
        default_value_t = true,
        help = "Enable Stage3.2 symmetry detection"
    )]
    pub stage3_2: bool,

    #[arg(
        long,
        default_value_t = true,
        help = "Enable Stage3.3 motif contamination check"
    )]
    pub stage3_3: bool,

    #[arg(
        long,
        default_value_t = true,
        help = "Enable Stage4.0 per-mode verdicts"
    )]
    pub stage4_0: bool,

    #[arg(long, default_value_t = true, help = "Enable Stage4.1 recommendations")]
    pub stage4_1: bool,

    #[arg(long, default_value_t = true, help = "Enable geometry filters stage")]
    pub geom_enable: bool,

    #[arg(long, num_args = 0..=1, require_equals = true, default_missing_value = "true", help = "Enable steric clash filter")]
    pub geom_steric: Option<bool>,

    #[arg(long, num_args = 0..=1, require_equals = true, default_missing_value = "true", help = "Enable backbone geometry filter")]
    pub geom_backbone: Option<bool>,

    #[arg(long, num_args = 0..=1, require_equals = true, default_missing_value = "true", help = "Enable packing density filter")]
    pub geom_packing: Option<bool>,

    #[arg(long, num_args = 0..=1, require_equals = true, default_missing_value = "true", help = "Enable unsatisfied polar filter")]
    pub geom_unsat_polar: Option<bool>,

    #[arg(long, num_args = 0..=1, require_equals = true, default_missing_value = "true", help = "Enable approximate HBond filter")]
    pub geom_hbonds: Option<bool>,

    #[arg(
        long,
        default_value_t = true,
        help = "Enable structure/topology sanity stage"
    )]
    pub topo_enable: bool,

    #[arg(
        long,
        default_value_t = true,
        help = "Enable secondary composition check"
    )]
    pub topo_secondary_composition: bool,

    #[arg(
        long,
        default_value_t = true,
        help = "Enable secondary continuity check"
    )]
    pub topo_secondary_continuity: bool,

    #[arg(long, default_value_t = true, help = "Enable radius-of-gyration check")]
    pub topo_rg: bool,

    #[arg(long, default_value_t = true, help = "Enable contact map sanity check")]
    pub topo_contact_map: bool,

    #[arg(
        long,
        default_value_t = true,
        help = "Enable fold integrity graph check"
    )]
    pub topo_fold_integrity: bool,

    #[arg(long, default_value_t = 5.0, help = "Interface contact cutoff (Å)")]
    pub interface_contact_cutoff: f32,

    #[arg(long, default_value_t = 5, help = "Generative sanity max clashes")]
    pub gen_max_clashes: usize,

    #[arg(
        long,
        default_value_t = 1,
        help = "Generative sanity max severe clashes"
    )]
    pub gen_max_severe_clashes: usize,

    #[arg(
        long,
        default_value_t = 8,
        help = "Surface neighbor max for surface detection"
    )]
    pub gen_surface_neighbor_max: usize,

    #[arg(
        long,
        default_value_t = 20,
        help = "Max hydrophobic surface patch size"
    )]
    pub gen_max_hydrophobic_patch: usize,

    #[arg(
        long,
        default_value_t = 0.45,
        help = "Max hydrophobic surface fraction"
    )]
    pub gen_max_hydrophobic_fraction: f32,

    #[arg(
        long,
        default_value_t = 0.15,
        help = "Secondary structure fraction tolerance"
    )]
    pub gen_ss_tolerance: f32,

    #[arg(long, help = "Expected min length for generative output")]
    pub gen_min_len: Option<usize>,

    #[arg(long, help = "Expected max length for generative output")]
    pub gen_max_len: Option<usize>,

    #[arg(long, default_value_t = 70.0, help = "pLDDT mean minimum")]
    pub plddt_mean_min: f32,

    #[arg(long, default_value_t = 80.0, help = "pLDDT core mean minimum")]
    pub plddt_core_mean_min: f32,

    #[arg(long, default_value_t = 50.0, help = "pLDDT low threshold")]
    pub plddt_low_threshold: f32,

    #[arg(
        long,
        default_value_t = 0.20,
        help = "Core low-confidence fraction max"
    )]
    pub plddt_core_low_fraction_max: f32,

    #[arg(long, default_value_t = 12.0, help = "PAE total max")]
    pub pae_total_max: f32,

    #[arg(long, default_value_t = 8.0, help = "PAE interface max")]
    pub pae_interface_max: f32,

    #[arg(long, default_value_t = 15.0, help = "PAE high threshold")]
    pub pae_high_threshold: f32,

    #[arg(long, default_value_t = 0.30, help = "PAE high fraction max")]
    pub pae_high_fraction_max: f32,

    #[arg(
        long,
        default_value_t = false,
        help = "Enable confidence-geometry correlation gate"
    )]
    pub confidence_geometry_corr: bool,

    #[arg(long, default_value_t = 0.5, help = "Correlation gate minimum")]
    pub confidence_corr_min: f32,

    #[arg(long, default_value_t = 400.0, help = "Min interface area proxy (Å^2)")]
    pub interface_min_area: f32,

    #[arg(long, default_value_t = 0.01, help = "Min interface contact density")]
    pub interface_min_contact_density: f32,

    #[arg(
        long,
        default_value_t = 20,
        help = "Max unsatisfied buried polar count"
    )]
    pub interface_max_unsat_polar: usize,

    #[arg(long, default_value_t = 0.35, help = "Min shape complementarity score")]
    pub interface_min_shape_score: f32,

    #[arg(long, default_value_t = -1.0, help = "Min interface energy score")]
    pub interface_min_energy_score: f32,

    #[arg(long, default_value_t = 1.0, help = "Energy weight: contact density")]
    pub interface_energy_w_contact: f32,

    #[arg(
        long,
        default_value_t = 1.0,
        help = "Energy weight: shape complementarity"
    )]
    pub interface_energy_w_shape: f32,

    #[arg(long, default_value_t = -0.5, help = "Energy weight: overlap (clash proxy)")]
    pub interface_energy_w_clash: f32,

    #[arg(long, default_value_t = -0.25, help = "Energy weight: unsatisfied polar")]
    pub interface_energy_w_unsat: f32,

    #[arg(long, help = "Geometry VDW scale")]
    pub geom_vdw_scale: Option<f32>,

    #[arg(long, help = "Max allowed steric clashes")]
    pub geom_max_clashes: Option<usize>,

    #[arg(long, help = "Max allowed severe steric clashes")]
    pub geom_max_severe_clashes: Option<usize>,

    #[arg(long, help = "Backbone outlier fraction max")]
    pub geom_backbone_outlier_max: Option<f32>,

    #[arg(long, help = "Packing void fraction max")]
    pub geom_void_fraction_max: Option<f32>,

    #[arg(
        long,
        help = "Optional absolute cap on unsatisfied buried backbone polar atoms \\
                (off by default; the count scales with protein size)"
    )]
    pub geom_unsat_polar_max: Option<usize>,

    #[arg(
        long,
        help = "Reject when unsatisfied buried polar atoms exceed this fraction of \\
                all buried backbone polar atoms (natives measure 0.22-0.29)"
    )]
    pub geom_unsat_polar_fraction_max: Option<f32>,

    #[arg(long, help = "Minimum approximate HBonds")]
    pub geom_min_hbonds: Option<usize>,

    #[arg(long, value_enum, help = "Design mode (scaffold|binder)")]
    pub design_mode: Option<DesignMode>,

    #[arg(long, default_value_t = 3, help = "Salvage top-K candidates")]
    pub salvage_top_k: usize,

    #[arg(long, default_value_t = 80, help = "Salvage minimum fragment length")]
    pub salvage_min_len: usize,

    #[arg(long, help = "Emit salvaged candidate PDBs into this directory")]
    pub emit_salvaged_pdb: Option<PathBuf>,

    #[arg(long, help = "Emit salvaged candidate mmCIF files into this directory")]
    pub emit_salvaged_mmcif: Option<PathBuf>,

    #[arg(
        long,
        default_value_t = true,
        help = "Allow multi-domain salvage candidates"
    )]
    pub salvage_allow_multidomain: bool,

    #[arg(long, help = "Filter salvage candidates by minimum score")]
    pub salvage_min_score: Option<f32>,

    #[arg(
        long,
        default_value_t = 200,
        help = "Salvage target length for scoring"
    )]
    pub salvage_target_len: usize,

    #[arg(
        long,
        default_value_t = 0.6,
        help = "Salvage max loop fraction for scoring"
    )]
    pub salvage_max_loop_fraction: f32,

    #[arg(
        long,
        default_value_t = 0.35,
        help = "Salvage min loop fraction for scoring"
    )]
    pub salvage_min_loop_fraction: f32,
}

fn parse_confidence_source(s: &str) -> Result<crate::core::ConfidenceSource, String> {
    s.parse()
}

fn parse_ss_method(s: &str) -> Result<crate::pipeline::secondary::SsMethod, String> {
    s.parse()
}

fn parse_mmcif_parser(s: &str) -> Result<crate::core::mmcif::MmcifParser, String> {
    s.parse()
}
