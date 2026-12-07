//! Vector kernels against the scalar code they replace, on real structures,
//! plus the cell-list scans that replaced the old gather kernels.
//!
//! Run with `cargo bench --bench simd_kernels`. On a hybrid CPU pin the
//! process to performance cores first (`start /affinity FF` on Windows,
//! `taskset` on Linux); efficiency cores make single-thread numbers swing
//! several-fold. A `simd`/`scalar` pair runs the same entry point with the
//! vector paths on and off through `cpu_features::set_simd_enabled`, so the
//! two measurements differ only in the kernel that was dispatched.

use std::hint::black_box;
use std::path::Path;

use criterion::{BenchmarkId, Criterion, criterion_group, criterion_main};

use kira_protein_pruner::core::Protein;
use kira_protein_pruner::core::contact_graph::build_contact_graph_with_chains;
use kira_protein_pruner::core::input::load_structure;
use kira_protein_pruner::core::neighbors::ca_neighbor_counts;
use kira_protein_pruner::core::simd::cpu_features::set_simd_enabled;
use kira_protein_pruner::pipeline::geometry::GeometryConfig;
use kira_protein_pruner::pipeline::geometry::steric_clashes::compute_steric_clashes;
use kira_protein_pruner::pipeline::structure_confidence::StructureConfidenceConfig;
use kira_protein_pruner::pipeline::structure_confidence::plddt_thresholding::compute_plddt_thresholding;
use kira_protein_pruner::pipeline::structure_topology::StructureTopologyConfig;
use kira_protein_pruner::pipeline::structure_topology::radius_of_gyration::compute_radius_of_gyration;

const INPUTS: &[&str] = &["1AKI.pdb", "6VSB.pdb", "4V6X.cif"];

fn load_inputs() -> Vec<(String, Protein)> {
    INPUTS
        .iter()
        .filter(|name| Path::new(name).exists())
        .map(|name| {
            let (protein, _) = load_structure(name).expect("load input");
            let label = name.split('.').next().unwrap_or(name).to_string();
            (label, protein)
        })
        .collect()
}

/// Runs `f` once per iteration with the vector paths on, then off.
fn both_ways<F: FnMut()>(c: &mut Criterion, group: &str, label: &str, mut f: F) {
    let mut g = c.benchmark_group(group);
    g.bench_with_input(BenchmarkId::new("simd", label), &(), |b, _| {
        set_simd_enabled(true);
        b.iter(&mut f);
    });
    g.bench_with_input(BenchmarkId::new("scalar", label), &(), |b, _| {
        set_simd_enabled(false);
        b.iter(&mut f);
        set_simd_enabled(true);
    });
    g.finish();
}

/// Scalar scans over the cell list; there is no vector variant to compare.
fn bench_cell_list_scans(c: &mut Criterion) {
    let cfg = GeometryConfig::default();
    let mut g = c.benchmark_group("cell_list");
    for (label, protein) in load_inputs() {
        let mask = vec![0u8; protein.n_res];
        g.bench_with_input(BenchmarkId::new("contact_graph", &label), &(), |b, _| {
            b.iter(|| {
                black_box(build_contact_graph_with_chains(
                    black_box(&protein),
                    black_box(&mask),
                    8.0,
                    true,
                ))
            });
        });
        g.bench_with_input(BenchmarkId::new("steric_clashes", &label), &(), |b, _| {
            b.iter(|| {
                black_box(compute_steric_clashes(
                    black_box(&protein),
                    black_box(&mask),
                    &cfg,
                ))
            });
        });
        g.bench_with_input(
            BenchmarkId::new("neighbor_counts_10A", &label),
            &(),
            |b, _| {
                b.iter(|| {
                    black_box(ca_neighbor_counts(
                        black_box(&protein),
                        black_box(&mask),
                        10.0,
                        true,
                    ))
                });
            },
        );
    }
    g.finish();
}

fn bench_radius_of_gyration(c: &mut Criterion) {
    let cfg = StructureTopologyConfig::default();
    for (label, protein) in load_inputs() {
        let mask = vec![0u8; protein.n_res];
        both_ways(c, "radius_of_gyration", &label, || {
            black_box(compute_radius_of_gyration(
                black_box(&protein),
                black_box(&mask),
                &cfg,
            ));
        });
    }
}

fn bench_plddt_thresholding(c: &mut Criterion) {
    let cfg = StructureConfidenceConfig::default();
    for (label, protein) in load_inputs() {
        let mask = vec![0u8; protein.n_res];
        // A synthetic confidence column: the kernel only sums and counts.
        let plddt: Vec<f32> = (0..protein.n_res)
            .map(|i| 40.0 + ((i * 37) % 60) as f32)
            .collect();
        both_ways(c, "plddt_thresholding", &label, || {
            black_box(compute_plddt_thresholding(
                black_box(&protein),
                black_box(&mask),
                black_box(&plddt),
                &cfg,
            ));
        });
    }
}

fn scalar_ca_distances(ca_x: &[f32], ca_y: &[f32], ca_z: &[f32]) -> Vec<f32> {
    let len = ca_x.len().saturating_sub(1);
    let mut out = Vec::with_capacity(len);
    for i in 0..len {
        let dx = ca_x[i + 1] - ca_x[i];
        let dy = ca_y[i + 1] - ca_y[i];
        let dz = ca_z[i + 1] - ca_z[i];
        out.push((dx * dx + dy * dy + dz * dz).sqrt());
    }
    out
}

fn bench_ca_distances(c: &mut Criterion) {
    let mut g = c.benchmark_group("ca_distances");
    for (label, protein) in load_inputs() {
        #[cfg(target_arch = "x86_64")]
        if kira_protein_pruner::core::simd::cpu_features::has_avx2() {
            g.bench_with_input(BenchmarkId::new("avx2", &label), &(), |b, _| {
                b.iter(|| {
                    // SAFETY: AVX2 checked above.
                    black_box(unsafe {
                        kira_protein_pruner::core::simd::avx2::ca_distances(
                            black_box(&protein.ca_x),
                            black_box(&protein.ca_y),
                            black_box(&protein.ca_z),
                        )
                    })
                });
            });
        }
        g.bench_with_input(BenchmarkId::new("scalar", &label), &(), |b, _| {
            b.iter(|| {
                black_box(scalar_ca_distances(
                    black_box(&protein.ca_x),
                    black_box(&protein.ca_y),
                    black_box(&protein.ca_z),
                ))
            });
        });
    }
    g.finish();
}

criterion_group!(
    benches,
    bench_cell_list_scans,
    bench_radius_of_gyration,
    bench_plddt_thresholding,
    bench_ca_distances,
);
criterion_main!(benches);
