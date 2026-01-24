use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::geometry::GeometryConfig;

#[derive(Debug, Serialize, Clone)]
pub struct StericClashReport {
    pub total_clashes: usize,
    pub severe_clashes: usize,
    pub worst_overlap: f32,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
    pub worst_pairs: Vec<(usize, usize)>,
}

#[derive(Clone, Copy)]
struct Atom {
    res_idx: usize,
    chain_id: u8,
    element: Element,
    x: f32,
    y: f32,
    z: f32,
}

#[derive(Clone, Copy)]
enum Element {
    C,
    N,
    O,
}

pub fn compute_steric_clashes(
    protein: &Protein,
    mask: &[u8],
    cfg: &GeometryConfig,
) -> StericClashReport {
    let atoms = collect_backbone_atoms(protein, mask);
    if atoms.len() < 2 {
        return StericClashReport {
            total_clashes: 0,
            severe_clashes: 0,
            worst_overlap: 0.0,
            passes_thresholds: true,
            reject_reason: None,
            worst_pairs: Vec::new(),
        };
    }

    let cell_size = 4.5f32;
    let mut grid: std::collections::HashMap<(i32, i32, i32), Vec<usize>> =
        std::collections::HashMap::new();
    for (idx, atom) in atoms.iter().enumerate() {
        let key = cell_key(atom.x, atom.y, atom.z, cell_size);
        grid.entry(key).or_default().push(idx);
    }

    let mut total_clashes = 0usize;
    let mut severe_clashes = 0usize;
    let mut worst_overlap = 0.0f32;
    let mut worst_pairs = Vec::new();

    for i in 0..atoms.len() {
        let atom = atoms[i];
        let base = cell_key(atom.x, atom.y, atom.z, cell_size);
        for (dx, dy, dz) in neighbor_cells() {
            let key = (base.0 + dx, base.1 + dy, base.2 + dz);
            if let Some(indices) = grid.get(&key) {
                let mut k = 0usize;
                while k + 8 <= indices.len() {
                    let chunk = &indices[k..k + 8];
                    #[cfg(target_arch = "x86_64")]
                    {
                        if std::arch::is_x86_feature_detected!("avx2") {
                            unsafe {
                                process_chunk_avx2(
                                    &atoms,
                                    atom,
                                    chunk,
                                    cfg,
                                    &mut total_clashes,
                                    &mut severe_clashes,
                                    &mut worst_overlap,
                                    &mut worst_pairs,
                                );
                            }
                            k += 8;
                            continue;
                        }
                    }
                    #[cfg(target_arch = "aarch64")]
                    {
                        if std::arch::is_aarch64_feature_detected!("neon") {
                            unsafe {
                                process_chunk_neon(
                                    &atoms,
                                    atom,
                                    chunk,
                                    cfg,
                                    &mut total_clashes,
                                    &mut severe_clashes,
                                    &mut worst_overlap,
                                    &mut worst_pairs,
                                );
                            }
                            k += 8;
                            continue;
                        }
                    }
                    for &j in chunk {
                        process_pair(
                            atom,
                            atoms[j],
                            cfg,
                            &mut total_clashes,
                            &mut severe_clashes,
                            &mut worst_overlap,
                            &mut worst_pairs,
                        );
                    }
                    k += 8;
                }
                while k < indices.len() {
                    let j = indices[k];
                    process_pair(
                        atom,
                        atoms[j],
                        cfg,
                        &mut total_clashes,
                        &mut severe_clashes,
                        &mut worst_overlap,
                        &mut worst_pairs,
                    );
                    k += 1;
                }
            }
        }
    }

    let mut passes = true;
    let mut reject_reason = None;
    if total_clashes > cfg.max_clashes {
        passes = false;
        reject_reason = Some("steric_clashes:too_many".to_string());
    } else if severe_clashes > cfg.max_severe_clashes {
        passes = false;
        reject_reason = Some("steric_clashes:too_many_severe".to_string());
    }

    StericClashReport {
        total_clashes,
        severe_clashes,
        worst_overlap,
        passes_thresholds: passes,
        reject_reason,
        worst_pairs,
    }
}

fn process_pair(
    atom: Atom,
    other: Atom,
    cfg: &GeometryConfig,
    total_clashes: &mut usize,
    severe_clashes: &mut usize,
    worst_overlap: &mut f32,
    worst_pairs: &mut Vec<(usize, usize)>,
) {
    if other.res_idx <= atom.res_idx {
        return;
    }
    if atom.chain_id != other.chain_id {
        return;
    }
    let res_delta = atom.res_idx.max(other.res_idx) - atom.res_idx.min(other.res_idx);
    if res_delta <= 1 {
        return;
    }
    let dx = atom.x - other.x;
    let dy = atom.y - other.y;
    let dz = atom.z - other.z;
    let dist2 = dx * dx + dy * dy + dz * dz;
    let dist = dist2.sqrt();
    let allowed = (vdw_radius(atom.element) + vdw_radius(other.element)) * cfg.vdw_scale;
    let overlap = allowed - dist;
    if overlap > cfg.clash_tolerance {
        *total_clashes += 1;
        if overlap > cfg.severe_clash_tolerance {
            *severe_clashes += 1;
        }
        if overlap > *worst_overlap {
            *worst_overlap = overlap;
        }
        if worst_pairs.len() < 5 {
            worst_pairs.push((atom.res_idx, other.res_idx));
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(unsafe_op_in_unsafe_fn)]
unsafe fn process_chunk_avx2(
    atoms: &[Atom],
    atom: Atom,
    chunk: &[usize],
    cfg: &GeometryConfig,
    total_clashes: &mut usize,
    severe_clashes: &mut usize,
    worst_overlap: &mut f32,
    worst_pairs: &mut Vec<(usize, usize)>,
) {
    use std::arch::x86_64::*;
    let mut xs = [0.0f32; 8];
    let mut ys = [0.0f32; 8];
    let mut zs = [0.0f32; 8];
    for (lane, &idx) in chunk.iter().enumerate() {
        let a = atoms[idx];
        xs[lane] = a.x;
        ys[lane] = a.y;
        zs[lane] = a.z;
    }
    let ax = _mm256_set1_ps(atom.x);
    let ay = _mm256_set1_ps(atom.y);
    let az = _mm256_set1_ps(atom.z);
    let x = _mm256_loadu_ps(xs.as_ptr());
    let y = _mm256_loadu_ps(ys.as_ptr());
    let z = _mm256_loadu_ps(zs.as_ptr());
    let dx = _mm256_sub_ps(ax, x);
    let dy = _mm256_sub_ps(ay, y);
    let dz = _mm256_sub_ps(az, z);
    let dist2 = _mm256_add_ps(
        _mm256_mul_ps(dx, dx),
        _mm256_add_ps(_mm256_mul_ps(dy, dy), _mm256_mul_ps(dz, dz)),
    );
    let mut dist2_buf = [0.0f32; 8];
    _mm256_storeu_ps(dist2_buf.as_mut_ptr(), dist2);
    for (lane, &idx) in chunk.iter().enumerate() {
        let other = atoms[idx];
        process_pair_with_dist2(
            atom,
            other,
            dist2_buf[lane],
            cfg,
            total_clashes,
            severe_clashes,
            worst_overlap,
            worst_pairs,
        );
    }
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
#[allow(unsafe_op_in_unsafe_fn)]
unsafe fn process_chunk_neon(
    atoms: &[Atom],
    atom: Atom,
    chunk: &[usize],
    cfg: &GeometryConfig,
    total_clashes: &mut usize,
    severe_clashes: &mut usize,
    worst_overlap: &mut f32,
    worst_pairs: &mut Vec<(usize, usize)>,
) {
    use std::arch::aarch64::*;
    let mut xs = [0.0f32; 4];
    let mut ys = [0.0f32; 4];
    let mut zs = [0.0f32; 4];
    let ax = vdupq_n_f32(atom.x);
    let ay = vdupq_n_f32(atom.y);
    let az = vdupq_n_f32(atom.z);
    let mut offset = 0usize;
    while offset < chunk.len() {
        for lane in 0..4 {
            let idx = chunk.get(offset + lane).copied().unwrap_or(chunk[0]);
            let a = atoms[idx];
            xs[lane] = a.x;
            ys[lane] = a.y;
            zs[lane] = a.z;
        }
        let x = vld1q_f32(xs.as_ptr());
        let y = vld1q_f32(ys.as_ptr());
        let z = vld1q_f32(zs.as_ptr());
        let dx = vsubq_f32(ax, x);
        let dy = vsubq_f32(ay, y);
        let dz = vsubq_f32(az, z);
        let dist2 = vaddq_f32(
            vmulq_f32(dx, dx),
            vaddq_f32(vmulq_f32(dy, dy), vmulq_f32(dz, dz)),
        );
        let mut dist2_buf = [0.0f32; 4];
        vst1q_f32(dist2_buf.as_mut_ptr(), dist2);
        for lane in 0..4 {
            if let Some(&idx) = chunk.get(offset + lane) {
                let other = atoms[idx];
                process_pair_with_dist2(
                    atom,
                    other,
                    dist2_buf[lane],
                    cfg,
                    total_clashes,
                    severe_clashes,
                    worst_overlap,
                    worst_pairs,
                );
            }
        }
        offset += 4;
    }
}

fn process_pair_with_dist2(
    atom: Atom,
    other: Atom,
    dist2: f32,
    cfg: &GeometryConfig,
    total_clashes: &mut usize,
    severe_clashes: &mut usize,
    worst_overlap: &mut f32,
    worst_pairs: &mut Vec<(usize, usize)>,
) {
    if other.res_idx <= atom.res_idx {
        return;
    }
    if atom.chain_id != other.chain_id {
        return;
    }
    let res_delta = atom.res_idx.max(other.res_idx) - atom.res_idx.min(other.res_idx);
    if res_delta <= 1 {
        return;
    }
    let dist = dist2.sqrt();
    let allowed = (vdw_radius(atom.element) + vdw_radius(other.element)) * cfg.vdw_scale;
    let overlap = allowed - dist;
    if overlap > cfg.clash_tolerance {
        *total_clashes += 1;
        if overlap > cfg.severe_clash_tolerance {
            *severe_clashes += 1;
        }
        if overlap > *worst_overlap {
            *worst_overlap = overlap;
        }
        if worst_pairs.len() < 5 {
            worst_pairs.push((atom.res_idx, other.res_idx));
        }
    }
}

fn collect_backbone_atoms(protein: &Protein, mask: &[u8]) -> Vec<Atom> {
    let mut atoms = Vec::new();
    for i in 0..protein.n_res {
        if mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        let chain_id = protein.chain_id[i];
        if !protein.ca_x[i].is_nan() {
            atoms.push(Atom {
                res_idx: i,
                chain_id,
                element: Element::C,
                x: protein.ca_x[i],
                y: protein.ca_y[i],
                z: protein.ca_z[i],
            });
        }
        if !protein.n_x[i].is_nan() {
            atoms.push(Atom {
                res_idx: i,
                chain_id,
                element: Element::N,
                x: protein.n_x[i],
                y: protein.n_y[i],
                z: protein.n_z[i],
            });
        }
        if !protein.c_x[i].is_nan() {
            atoms.push(Atom {
                res_idx: i,
                chain_id,
                element: Element::C,
                x: protein.c_x[i],
                y: protein.c_y[i],
                z: protein.c_z[i],
            });
        }
        if !protein.o_x[i].is_nan() {
            atoms.push(Atom {
                res_idx: i,
                chain_id,
                element: Element::O,
                x: protein.o_x[i],
                y: protein.o_y[i],
                z: protein.o_z[i],
            });
        }
    }
    atoms
}

fn vdw_radius(element: Element) -> f32 {
    match element {
        Element::C => 1.7,
        Element::N => 1.55,
        Element::O => 1.52,
    }
}

fn cell_key(x: f32, y: f32, z: f32, cell: f32) -> (i32, i32, i32) {
    (
        (x / cell).floor() as i32,
        (y / cell).floor() as i32,
        (z / cell).floor() as i32,
    )
}

fn neighbor_cells() -> [(i32, i32, i32); 27] {
    let mut cells = [(0, 0, 0); 27];
    let mut idx = 0usize;
    for dx in -1..=1 {
        for dy in -1..=1 {
            for dz in -1..=1 {
                cells[idx] = (dx, dy, dz);
                idx += 1;
            }
        }
    }
    cells
}
