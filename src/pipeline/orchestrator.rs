/// Canonical pipeline step ordering for kira-protein-pruner.
///
/// This is a declarative sequence used for documentation and orchestration.
/// The actual CLI may enable/disable subsets, but the ordering is stable.
#[derive(Debug, Clone, Copy)]
pub struct PipelineStep {
    pub name: &'static str,
    pub description: &'static str,
}

pub const PIPELINE_SEQUENCE: &[PipelineStep] = &[
    PipelineStep {
        name: "stage0_parse",
        description: "Parse PDB/mmCIF into internal Protein representation.",
    },
    PipelineStep {
        name: "stage1_geometry",
        description: "CA-CA bond length sanity + cache per-chain distances.",
    },
    PipelineStep {
        name: "stage1_5_bad_regions",
        description: "Extract bad regions from geometry outliers; build bad-residue mask.",
    },
    PipelineStep {
        name: "stage1_geometry_filters",
        description: "Geometry/energy-surrogate filters (clashes, backbone, packing, polar, hbonds).",
    },
    PipelineStep {
        name: "stage2_structure_confidence",
        description: "Optional confidence validation (pLDDT/PAE).",
    },
    PipelineStep {
        name: "stage2_generative_sanity",
        description: "Optional post-generation sanity checks.",
    },
    PipelineStep {
        name: "stage2_topology",
        description: "Basic topology sanity (Rg, contacts, fragments).",
    },
    PipelineStep {
        name: "stage2_1_domain",
        description: "Domain detection and labeling.",
    },
    PipelineStep {
        name: "stage2_5_secondary",
        description: "Secondary-structure heuristics and loop stats.",
    },
    PipelineStep {
        name: "stage2_2_flexible",
        description: "Flexible region classification (linker/hinge/disordered).",
    },
    PipelineStep {
        name: "stage2_structure_topology",
        description: "Structure/topology sanity suite (composition, continuity, Rg, contacts, integrity).",
    },
    PipelineStep {
        name: "stage2_3_stability",
        description: "Stability proxy scores (contact density, compactness, SS balance).",
    },
    PipelineStep {
        name: "stage2_4_designability",
        description: "Designability class based on stability/domain/loops.",
    },
    PipelineStep {
        name: "stage3_0_interface",
        description: "Surface/interface analysis + optional interface filters.",
    },
    PipelineStep {
        name: "stage3_1_packing",
        description: "Core packing & cavity detection.",
    },
    PipelineStep {
        name: "stage3_2_symmetry",
        description: "Repeat/symmetry detection.",
    },
    PipelineStep {
        name: "stage3_3_motif",
        description: "Motif contamination checks.",
    },
    PipelineStep {
        name: "stage3_salvage_candidates",
        description: "Salvage extraction and scoring.",
    },
    PipelineStep {
        name: "stage4_0_verdict",
        description: "Mode-specific verdicts.",
    },
    PipelineStep {
        name: "stage4_1_recommendation",
        description: "Actionable recommendation.",
    },
];
