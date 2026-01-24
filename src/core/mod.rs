pub mod contact_graph;
pub mod input;
pub mod mmcif;
pub mod pdb;
pub mod pipeline;
pub mod protein;
pub mod short_report;
pub mod simd;

pub use crate::pipeline::designability::{
    DesignabilityClass, Stage2Designability, Stage2DesignabilityStats,
};
pub use crate::pipeline::domain::{DomainClass, DomainSpan, Stage2Domain, Stage2DomainStats};
pub use crate::pipeline::flexible::{
    FlexibleClass, FlexibleRegion, Stage2Flexible, Stage2FlexibleStats,
};
pub use crate::pipeline::generative_output_sanity::stage::{
    Stage2GenerativeSanity, Stage2GenerativeSanityStats,
};
pub use crate::pipeline::geometry::bad_regions::{BadRegion, BadRegionStats, Stage1BadRegions};
pub use crate::pipeline::geometry::ca_geometry::{
    Backend, ChainDistances, Stage1Cache, Stage1Geometry, Stage1Stats,
};
pub use crate::pipeline::geometry::stage_filters::{
    Stage1GeometryFilters, Stage1GeometryFiltersStats,
};
pub use crate::pipeline::ingest::parse::Stage0Parse;
pub use crate::pipeline::interface::surface_analysis::{
    InterfacePatch, Stage3Interface, Stage3InterfaceStats,
};
pub use crate::pipeline::motif::{MotifFlag, Stage3Motif, Stage3MotifStats};
pub use crate::pipeline::packing::{Stage3Packing, Stage3PackingStats};
pub use crate::pipeline::recommendation::{
    RecommendedCandidate, Stage4Recommendation, Stage4RecommendationStats,
};
pub use crate::pipeline::salvage::{SalvageCandidate, SalvageScore, Stage3SalvageCandidates};
pub use crate::pipeline::secondary::{Stage2Secondary, Stage2SecondaryStats};
pub use crate::pipeline::stability::{Stage2Stability, Stage2StabilityStats};
pub use crate::pipeline::structure_confidence::stage::{
    Stage2StructureConfidence, Stage2StructureConfidenceStats,
};
pub use crate::pipeline::structure_topology::stage::{
    Stage2StructureTopology, Stage2StructureTopologyStats,
};
pub use crate::pipeline::symmetry::{Stage3Symmetry, Stage3SymmetryStats, SymmetryHint};
pub use crate::pipeline::topology_basic::{Stage2Stats, Stage2Topology};
pub use crate::pipeline::verdict::{ModeVerdict, Stage4ModeVerdicts, Stage4Verdict};
pub use input::load_structure;
pub use pdb::{ParseStats, load_pdb};
pub use pipeline::{Batch, Pipeline, RunEntry, RunReport, Stage};
pub use protein::Protein;
pub use short_report::{ShortReport, build_short_report};

#[cfg(test)]
mod tests;
