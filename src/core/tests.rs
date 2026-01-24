#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    use crate::core::load_pdb;
    use crate::pipeline::flexible::compute_flexible_stats;
    use crate::pipeline::secondary::compute_secondary_stats;
    use crate::pipeline::stability::compute_stability_stats;
    use crate::pipeline::topology_basic::compute_topology_stats;

    fn load_1aki() -> (crate::core::Protein, Vec<u8>) {
        let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("1AKI.pdb");
        let (protein, _stats) = load_pdb(path).expect("load 1AKI");
        let mask = vec![0u8; protein.n_res];
        (protein, mask)
    }

    #[test]
    fn test_flexible_regions_counts() {
        let (protein, mask) = load_1aki();
        let stats = compute_flexible_stats(&protein, mask.as_slice(), 4, 3).expect("flexible");
        let total = stats.linker_like + stats.hinge + stats.disordered_like;
        assert_eq!(stats.flexible_regions.len(), total);
    }

    #[test]
    fn test_stability_score_range() {
        let (protein, mask) = load_1aki();
        let (stage2, _reject) =
            compute_topology_stats(&protein, mask.as_slice(), 1.5, 3.0, 3.0, 3, None)
                .expect("stage2");
        let (stage2_5, _reject) =
            compute_secondary_stats(&protein, mask.as_slice(), 4, 3, 0.6, 1, 6).expect("stage2_5");
        let stability = compute_stability_stats(&protein, mask.as_slice(), &stage2, &stage2_5)
            .expect("stability");
        assert!((0.0..=1.0).contains(&stability.stability_score));
    }
}
