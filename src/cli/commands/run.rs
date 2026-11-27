use anyhow::Result;
use serde_json::to_writer_pretty;
use std::fs::File;
use std::io::{self, Write};

use crate::cli::args::{BackendArg, DesignMode, RunArgs};
use crate::core::{
    Backend, Pipeline, Stage0Parse, Stage1BadRegions, Stage1Geometry, Stage1GeometryFilters,
    Stage2Designability, Stage2Domain, Stage2Flexible, Stage2GenerativeSanity, Stage2Secondary,
    Stage2Stability, Stage2StructureConfidence, Stage2StructureTopology, Stage2Topology,
    Stage3Interface, Stage3Motif, Stage3Packing, Stage3SalvageCandidates, Stage3Symmetry,
    Stage4Recommendation, Stage4Verdict, build_short_report, build_short_report_for,
};
use crate::pipeline::generative_output_sanity::GenerativeSanityConfig;
use crate::pipeline::geometry::GeometryConfig;
use crate::pipeline::interface::InterfaceConfig;
use crate::pipeline::structure_confidence::StructureConfidenceConfig;
use crate::pipeline::structure_topology::StructureTopologyConfig;

pub fn cmd_run(args: RunArgs) -> Result<()> {
    let file_cfg = if let Some(path) = args.config.as_ref() {
        crate::cli::PrunerConfig::load(path)?
    } else {
        crate::cli::PrunerConfig::default()
    };

    let inputs = collect_inputs(&args)?;
    if args.threads > 0 {
        rayon::ThreadPoolBuilder::new()
            .num_threads(args.threads)
            .build_global()
            .ok();
    }
    let backend = match args.backend {
        BackendArg::Scalar => Backend::Scalar,
        BackendArg::Simd => Backend::Simd,
    };
    let effective_loop_max = match args.design_mode {
        Some(DesignMode::Scaffold) => 0.45,
        Some(DesignMode::Binder) => 0.70,
        None => args.stage2_5_max_loop_fraction,
    };
    // A helix-loop-helix requirement describes a helical scaffold design;
    // natives with beta or alpha/beta folds must not fail it.
    let min_hlh = args.stage2_5_min_hlh.unwrap_or(match args.design_mode {
        Some(DesignMode::Scaffold) => 1,
        _ => 0,
    });
    let salvage_loop_max = match args.design_mode {
        Some(DesignMode::Scaffold) => 0.45,
        Some(DesignMode::Binder) => 0.70,
        None => args.salvage_max_loop_fraction,
    };
    let geom_cfg = if args.geom_enable {
        let mut cfg = file_cfg.geometry.clone();
        cfg.enable_steric_clashes = args.geom_steric.unwrap_or(cfg.enable_steric_clashes);
        cfg.enable_backbone_geometry = args.geom_backbone.unwrap_or(cfg.enable_backbone_geometry);
        cfg.enable_packing_density = args.geom_packing.unwrap_or(cfg.enable_packing_density);
        cfg.enable_unsatisfied_polar = args
            .geom_unsat_polar
            .unwrap_or(cfg.enable_unsatisfied_polar);
        cfg.enable_approx_hbonds = args.geom_hbonds.unwrap_or(cfg.enable_approx_hbonds);
        cfg.vdw_scale = args.geom_vdw_scale.unwrap_or(cfg.vdw_scale);
        cfg.max_clashes = args.geom_max_clashes.unwrap_or(cfg.max_clashes);
        cfg.max_severe_clashes = args
            .geom_max_severe_clashes
            .unwrap_or(cfg.max_severe_clashes);
        cfg.backbone_outlier_fraction_max = args
            .geom_backbone_outlier_max
            .unwrap_or(cfg.backbone_outlier_fraction_max);
        cfg.packing_void_fraction_max = args
            .geom_void_fraction_max
            .unwrap_or(cfg.packing_void_fraction_max);
        // The flag only overrides when given; otherwise the config file (or
        // the built-in default of "no absolute cap") applies.
        if args.geom_unsat_polar_max.is_some() {
            cfg.unsatisfied_polar_max = args.geom_unsat_polar_max;
        }
        cfg.unsatisfied_polar_fraction_max = args
            .geom_unsat_polar_fraction_max
            .unwrap_or(cfg.unsatisfied_polar_fraction_max);
        // Design-liability filters describe a design, not a structure: a
        // natural enzyme legitimately has long terminal tails and
        // hydrophobic stretches. Enable them only when the caller says what
        // is being designed, or when asked explicitly.
        // Priority: the explicit flag, then "a design mode was given", then
        // whatever the config file says (built-in default: off).
        let design_filters = args
            .binder_filters
            .or_else(|| args.design_mode.map(|_| true));
        if let Some(enable) = design_filters {
            cfg.binder.enable = enable;
            cfg.binder_risk.enable = enable;
        }
        cfg.min_hbonds = args.geom_min_hbonds.unwrap_or(cfg.min_hbonds);
        if args.fragility_enable {
            cfg.topo_fragility.enable = true;
            cfg.topo_fragility.replicas = args.fragility_replicas;
            cfg.topo_fragility.seed = args.fragility_seed;
            cfg.topo_fragility.max_mean_jaccard = args.fragility_max_jaccard;
            cfg.topo_fragility.sigmas = args
                .fragility_sigmas
                .split(',')
                .filter_map(|s| s.trim().parse::<f32>().ok())
                .filter(|v| *v > 0.0)
                .collect();
        }
        Some(cfg)
    } else {
        None
    };

    let interface_cfg = if args.interface_enable {
        Some(InterfaceConfig {
            enable_interface_stage: true,
            enable_area: args.interface_area,
            enable_contact_density: args.interface_contact_density,
            enable_buried_polar: args.interface_buried_polar,
            enable_shape: args.interface_shape,
            enable_energy: args.interface_energy,
            contact_cutoff: args.interface_contact_cutoff,
            min_interface_area: args.interface_min_area,
            min_contact_density: args.interface_min_contact_density,
            max_unsat_polar: args.interface_max_unsat_polar,
            min_shape_score: args.interface_min_shape_score,
            min_energy_score: args.interface_min_energy_score,
            energy_w_contact: args.interface_energy_w_contact,
            energy_w_shape: args.interface_energy_w_shape,
            energy_w_clash: args.interface_energy_w_clash,
            energy_w_unsat: args.interface_energy_w_unsat,
        })
    } else {
        None
    };

    let confidence_cfg = if args.structure_confidence {
        Some(StructureConfidenceConfig {
            enable_stage: true,
            mean_min: args.plddt_mean_min,
            core_mean_min: args.plddt_core_mean_min,
            low_threshold: args.plddt_low_threshold,
            core_low_fraction_max: args.plddt_core_low_fraction_max,
            pae_total_max: args.pae_total_max,
            pae_interface_max: args.pae_interface_max,
            pae_high_threshold: args.pae_high_threshold,
            pae_high_fraction_max: args.pae_high_fraction_max,
            enable_correlation_gate: args.confidence_geometry_corr,
            corr_min: args.confidence_corr_min,
            pae_domains: Default::default(),
        })
    } else {
        None
    };

    let generative_cfg = if args.generative_sanity {
        Some(GenerativeSanityConfig {
            enable_stage: true,
            max_clashes: args.gen_max_clashes,
            max_severe_clashes: args.gen_max_severe_clashes,
            surface_neighbor_max: args.gen_surface_neighbor_max,
            max_hydrophobic_patch: args.gen_max_hydrophobic_patch,
            max_hydrophobic_fraction: args.gen_max_hydrophobic_fraction,
            ss_fraction_tolerance: args.gen_ss_tolerance,
            min_len: args.gen_min_len,
            max_len: args.gen_max_len,
        })
    } else {
        None
    };

    let mut stages: Vec<Box<dyn crate::core::Stage>> = vec![
        Box::new(
            Stage0Parse::with_confidence_source(args.confidence_source)
                .with_mmcif_parser(args.mmcif_parser)
                .with_confidence_files(args.confidence_json.clone(), args.pae_json.clone())
                .with_modelcif_metrics(args.modelcif_metrics.clone()),
        ),
        Box::new(Stage1Geometry::new(args.max_broken_bonds, backend)),
        Box::new(Stage1BadRegions::new(args.bad_expand, args.bad_max_region)),
    ];
    if let Some(cfg) = geom_cfg.clone() {
        stages.push(Box::new(Stage1GeometryFilters::new(cfg)));
    }
    if let Some(cfg) = confidence_cfg.clone() {
        stages.push(Box::new(Stage2StructureConfidence::new(cfg, None, None)));
    }
    if let Some(cfg) = generative_cfg.clone() {
        stages.push(Box::new(Stage2GenerativeSanity::new(
            cfg,
            args.generative_constraints_json.clone(),
        )));
    }
    stages.push(Box::new(Stage2Topology::new(
        args.stage2_rg_min,
        args.stage2_rg_max,
        args.stage2_min_contacts,
        args.stage2_max_fragments,
        args.stage2_hard_reject,
    )));
    if args.stage2_1 {
        stages.push(Box::new(Stage2Domain::new(
            args.stage2_1_min_domain_residues,
            args.stage2_1_min_density,
        )));
    }
    stages.push(Box::new(Stage2Secondary::new(
        args.stage2_5_min_helix,
        args.stage2_5_min_strand,
        effective_loop_max,
        min_hlh,
        args.stage2_5_long_loop_min_len,
    )));
    if args.stage2_2 {
        stages.push(Box::new(Stage2Flexible::new(
            args.stage2_5_min_helix,
            args.stage2_5_min_strand,
        )));
    }
    if args.topo_enable {
        let topo_cfg = StructureTopologyConfig {
            enable_secondary_composition: args.topo_secondary_composition,
            enable_secondary_continuity: args.topo_secondary_continuity,
            enable_rg: args.topo_rg,
            enable_contact_map: args.topo_contact_map,
            enable_fold_integrity: args.topo_fold_integrity,
            ..StructureTopologyConfig::default()
        };
        stages.push(Box::new(Stage2StructureTopology::new(topo_cfg)));
    }
    if args.stage2_3 {
        stages.push(Box::new(Stage2Stability::new()));
    }
    if args.stage2_4 {
        stages.push(Box::new(Stage2Designability::new()));
    }
    if args.stage3_0 {
        if let Some(cfg) = interface_cfg.clone() {
            stages.push(Box::new(Stage3Interface::with_interface_filters(cfg)));
        } else {
            stages.push(Box::new(Stage3Interface::new()));
        }
    }
    if args.stage3_1 {
        stages.push(Box::new(Stage3Packing::new()));
    }
    if args.stage3_2 {
        stages.push(Box::new(Stage3Symmetry::new()));
    }
    if args.stage3_3 {
        stages.push(Box::new(Stage3Motif::new(
            args.stage2_5_min_helix,
            args.stage2_5_min_strand,
        )));
    }
    if args.salvage_top_k > 0 {
        stages.push(Box::new(
            Stage3SalvageCandidates::new(
                args.salvage_min_len,
                args.salvage_top_k,
                args.salvage_min_score,
                args.salvage_target_len,
                salvage_loop_max,
                args.salvage_min_loop_fraction,
                args.emit_salvaged_pdb.clone(),
                args.stage2_rg_min,
                args.stage2_rg_max,
                args.stage2_min_contacts,
                args.stage2_max_fragments,
                args.stage2_5_min_helix,
                args.stage2_5_min_strand,
                min_hlh,
                args.stage2_5_long_loop_min_len,
                args.stage2_1_min_domain_residues,
                args.stage2_1_min_density,
                args.stage3_0,
                args.stage3_1,
                args.stage3_2,
                args.stage3_3,
                args.stage4_0,
                args.salvage_allow_multidomain,
                geom_cfg.clone(),
                interface_cfg.clone(),
            )
            .with_mmcif_output(args.emit_salvaged_mmcif.clone()),
        ));
    }
    if args.stage4_0 {
        stages.push(Box::new(Stage4Verdict::new()));
    }
    if args.stage4_1 {
        let mode = args.design_mode.map(|mode| match mode {
            DesignMode::Scaffold => "scaffold".to_string(),
            DesignMode::Binder => "binder".to_string(),
        });
        stages.push(Box::new(Stage4Recommendation::new(mode)));
    }
    let pipeline = Pipeline::new(stages).with_ss_method(args.ss_method);
    if args.short {
        // The short report owns stdout; timing lines stay off whatever the
        // environment says.
        crate::core::stats::set_enabled(false);
        let (batch, mut report) = pipeline.run(&inputs)?;
        report.provenance = Some(provenance(&args, &report, geom_cfg.as_ref()));
        emit_per_residue_if_requested(&args, &batch, &report)?;
        let interface_mode = matches!(args.design_mode, Some(DesignMode::Binder));
        let stdout = io::stdout();
        let mut handle = stdout.lock();
        if inputs.len() == 1 {
            let short = build_short_report(&report, &batch, interface_mode);
            to_writer_pretty(&mut handle, &short)?;
        } else {
            // A batch gets one short report per parsed input, as a JSON array.
            let shorts: Vec<_> = (0..report.entries.len())
                .map(|idx| build_short_report_for(&report, &batch, idx, interface_mode))
                .collect();
            to_writer_pretty(&mut handle, &shorts)?;
        }
        writeln!(handle)?;
        return Ok(());
    }

    let (batch, mut report) = pipeline.run(&inputs)?;
    report.provenance = Some(provenance(&args, &report, geom_cfg.as_ref()));
    emit_per_residue_if_requested(&args, &batch, &report)?;

    match args.report {
        Some(path) => {
            let file = File::create(&path)?;
            to_writer_pretty(file, &report)?;
        }
        None => {
            let stdout = io::stdout();
            let mut handle = stdout.lock();
            to_writer_pretty(&mut handle, &report)?;
            writeln!(handle)?;
        }
    }

    Ok(())
}

/// Emit a per-residue TSV (one row per residue of every protein in the batch)
/// when `--per-residue-tsv` was passed. The protein_id is the input file stem.
fn emit_per_residue_if_requested(
    args: &RunArgs,
    batch: &crate::core::Batch,
    report: &crate::core::RunReport,
) -> Result<()> {
    let Some(tsv_path) = args.per_residue_tsv.as_ref() else {
        return Ok(());
    };
    use crate::pipeline::per_residue;
    let mut all_rows = Vec::new();
    for (idx, protein) in batch.proteins.iter().enumerate() {
        let pid = report
            .entries
            .get(idx)
            .map(|e| std::path::Path::new(&e.input))
            .and_then(|p| p.file_stem())
            .and_then(|s| s.to_str())
            .unwrap_or("protein")
            .to_string();
        let rows =
            per_residue::compute_with_method(&pid, protein, &Default::default(), batch.ss_method);
        all_rows.extend(rows);
    }
    per_residue::write_tsv(tsv_path, &all_rows, true)?;
    Ok(())
}

/// Every `--input`, then the paths listed in `--input-list`, in that order.
fn collect_inputs(args: &RunArgs) -> Result<Vec<std::path::PathBuf>> {
    use std::io::BufRead;
    let mut inputs = args.input.clone();
    if let Some(list) = &args.input_list {
        let file = File::open(list)
            .map_err(|e| anyhow::anyhow!("open input list {}: {e}", list.display()))?;
        for line in io::BufReader::new(file).lines() {
            let line = line?;
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            inputs.push(std::path::PathBuf::from(trimmed));
        }
    }
    if inputs.is_empty() {
        anyhow::bail!("no inputs: give --input or a non-empty --input-list");
    }
    Ok(inputs)
}

/// The provenance block for this run: hashes of the inputs that produced
/// entries, the arguments as parsed, and the effective geometry config.
fn provenance(
    args: &RunArgs,
    report: &crate::core::RunReport,
    geometry: Option<&GeometryConfig>,
) -> crate::core::provenance::Provenance {
    use crate::core::provenance::{InputProvenance, Provenance};
    Provenance {
        crate_name: env!("CARGO_PKG_NAME"),
        crate_version: env!("CARGO_PKG_VERSION"),
        command_line: std::env::args().collect(),
        inputs: report
            .entries
            .iter()
            .map(|e| InputProvenance::of(std::path::Path::new(&e.input)))
            .collect(),
        ss_method: args.ss_method,
        mmcif_parser: args.mmcif_parser,
        simd_enabled: crate::core::simd::cpu_features::simd_enabled(),
        threads: rayon::current_num_threads(),
        args: serde_json::to_value(args).unwrap_or(serde_json::Value::Null),
        geometry: geometry.cloned(),
    }
}
