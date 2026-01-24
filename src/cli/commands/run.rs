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
    Stage4Recommendation, Stage4Verdict, build_short_report,
};
use crate::pipeline::generative_output_sanity::GenerativeSanityConfig;
use crate::pipeline::geometry::GeometryConfig;
use crate::pipeline::interface::InterfaceConfig;
use crate::pipeline::structure_confidence::StructureConfidenceConfig;
use crate::pipeline::structure_topology::StructureTopologyConfig;

pub fn cmd_run(args: RunArgs) -> Result<()> {
    let inputs = vec![args.input];
    let backend = match args.backend {
        BackendArg::Scalar => Backend::Scalar,
        BackendArg::Simd => Backend::Simd,
        BackendArg::Cuda => Backend::Cuda,
    };
    let effective_loop_max = match args.design_mode {
        Some(DesignMode::Scaffold) => 0.45,
        Some(DesignMode::Binder) => 0.70,
        None => args.stage2_5_max_loop_fraction,
    };
    let salvage_loop_max = match args.design_mode {
        Some(DesignMode::Scaffold) => 0.45,
        Some(DesignMode::Binder) => 0.70,
        None => args.salvage_max_loop_fraction,
    };
    let geom_cfg = if args.geom_enable {
        Some(GeometryConfig {
            enable_steric_clashes: args.geom_steric,
            enable_backbone_geometry: args.geom_backbone,
            enable_packing_density: args.geom_packing,
            enable_unsatisfied_polar: args.geom_unsat_polar,
            enable_approx_hbonds: args.geom_hbonds,
            vdw_scale: args.geom_vdw_scale,
            max_clashes: args.geom_max_clashes,
            max_severe_clashes: args.geom_max_severe_clashes,
            backbone_outlier_fraction_max: args.geom_backbone_outlier_max,
            packing_void_fraction_max: args.geom_void_fraction_max,
            unsatisfied_polar_max: args.geom_unsat_polar_max,
            min_hbonds: args.geom_min_hbonds,
            ..GeometryConfig::default()
        })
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
        Box::new(Stage0Parse::new()),
        Box::new(Stage1Geometry::new(args.max_broken_bonds, backend)),
        Box::new(Stage1BadRegions::new(args.bad_expand, args.bad_max_region)),
    ];
    if let Some(cfg) = geom_cfg.clone() {
        stages.push(Box::new(Stage1GeometryFilters::new(cfg)));
    }
    if let Some(cfg) = confidence_cfg.clone() {
        stages.push(Box::new(Stage2StructureConfidence::new(
            cfg,
            args.confidence_json.clone(),
            args.pae_json.clone(),
        )));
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
        args.stage2_5_min_hlh,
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
        stages.push(Box::new(Stage3SalvageCandidates::new(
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
            args.stage2_5_min_hlh,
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
        )));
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
    if args.short {
        let prev = std::env::var("KIRA_PROTEIN_PRUNER_STATS").ok();
        // SAFETY: best-effort suppression of timing output for short reports.
        unsafe {
            std::env::remove_var("KIRA_PROTEIN_PRUNER_STATS");
        }
        let pipeline = Pipeline::new(stages);
        let (batch, report) = pipeline.run(&inputs)?;
        if let Some(val) = prev {
            // SAFETY: restore previous environment variable value.
            unsafe {
                std::env::set_var("KIRA_PROTEIN_PRUNER_STATS", val);
            }
        }
        let interface_mode = matches!(args.design_mode, Some(DesignMode::Binder));
        let short = build_short_report(&report, &batch, interface_mode);
        let stdout = io::stdout();
        let mut handle = stdout.lock();
        to_writer_pretty(&mut handle, &short)?;
        writeln!(handle)?;
        return Ok(());
    }

    let pipeline = Pipeline::new(stages);
    let (_batch, report) = pipeline.run(&inputs)?;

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
