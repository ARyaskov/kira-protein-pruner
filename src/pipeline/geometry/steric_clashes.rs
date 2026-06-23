use serde::Serialize;

use crate::core::Protein;
use crate::pipeline::geometry::GeometryConfig;

#[derive(Debug, Serialize, Clone)]
pub struct StericClashReport {
    pub total_clashes: usize,
    pub severe_clashes: usize,
    /// Cross-chain clashes are tracked separately — for multimers (AF-Multimer,
    /// RFdiffusion oligomers, Rosetta docking) these are the dominant artefact mode.
    pub inter_chain_clashes: usize,
    pub inter_chain_severe_clashes: usize,
    pub worst_overlap: f32,
    /// Number of sliding 5-residue windows in which more than `CLASH_WINDOW_MAX`
    /// (default 3) clashes occur, indicating a collapsed / over-packed local
    /// region. This is a known AF/Rosetta artefact mode that aggregate clash
    /// counts miss.
    pub collapsed_window_count: usize,
    pub passes_thresholds: bool,
    pub reject_reason: Option<String>,
    /// Top-K clashing residue pairs ordered by overlap (descending).
    pub worst_pairs: Vec<(usize, usize)>,
}

/// Sliding window length (residues) used for `collapsed_window_count`.
const CLASH_WINDOW_LEN: usize = 5;
/// Maximum clashes allowed inside a single window before it is flagged.
const CLASH_WINDOW_MAX: usize = 3;

/// Maximum pairs retained in the top-K worst-overlap heap.
const WORST_PAIRS_K: usize = 5;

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
            inter_chain_clashes: 0,
            inter_chain_severe_clashes: 0,
            worst_overlap: 0.0,
            collapsed_window_count: 0,
            passes_thresholds: true,
            reject_reason: None,
            worst_pairs: Vec::new(),
        };
    }

    let cell_size = 4.5f32;
    let mut grid: rustc_hash::FxHashMap<(i32, i32, i32), Vec<usize>> =
        rustc_hash::FxHashMap::default();
    for (idx, atom) in atoms.iter().enumerate() {
        let key = cell_key(atom.x, atom.y, atom.z, cell_size);
        grid.entry(key).or_default().push(idx);
    }

    let mut state = ClashState::default();
    state.per_residue_clashes = vec![0u32; protein.n_res];
    let dispatch = SimdDispatch::detect();

    for i in 0..atoms.len() {
        let atom = atoms[i];
        let base = cell_key(atom.x, atom.y, atom.z, cell_size);
        for (dx, dy, dz) in NEIGHBOR_CELLS {
            let key = (base.0 + dx, base.1 + dy, base.2 + dz);
            let Some(indices) = grid.get(&key) else {
                continue;
            };
            process_indices(&atoms, atom, indices.as_slice(), cfg, &mut state, dispatch);
        }
    }

    let collapsed_window_count = count_collapsed_windows(&state.per_residue_clashes);

    let mut passes = true;
    let mut reject_reason = None;
    if state.total_clashes > cfg.max_clashes {
        passes = false;
        reject_reason = Some("steric_clashes:too_many".to_string());
    } else if state.severe_clashes > cfg.max_severe_clashes {
        passes = false;
        reject_reason = Some("steric_clashes:too_many_severe".to_string());
    } else if state.inter_chain_clashes > cfg.max_inter_chain_clashes {
        passes = false;
        reject_reason = Some("steric_clashes:inter_chain".to_string());
    } else if collapsed_window_count > 0 {
        passes = false;
        reject_reason = Some("steric_clashes:collapsed_region".to_string());
    }

    state
        .worst_pairs_heap
        .sort_by(|a, b| b.overlap.partial_cmp(&a.overlap).unwrap_or(std::cmp::Ordering::Equal));
    let worst_pairs: Vec<(usize, usize)> = state
        .worst_pairs_heap
        .iter()
        .map(|p| (p.res_a, p.res_b))
        .collect();

    StericClashReport {
        total_clashes: state.total_clashes,
        severe_clashes: state.severe_clashes,
        inter_chain_clashes: state.inter_chain_clashes,
        inter_chain_severe_clashes: state.inter_chain_severe_clashes,
        worst_overlap: state.worst_overlap,
        collapsed_window_count,
        passes_thresholds: passes,
        reject_reason,
        worst_pairs,
    }
}

#[derive(Default)]
struct ClashState {
    total_clashes: usize,
    severe_clashes: usize,
    inter_chain_clashes: usize,
    inter_chain_severe_clashes: usize,
    worst_overlap: f32,
    /// Per-residue clash count, indexed by `Protein` residue index. Used at
    /// the end to compute `collapsed_window_count` via sliding window.
    per_residue_clashes: Vec<u32>,
    /// Bounded min-heap (logical) capped at WORST_PAIRS_K.
    /// We keep top-K by overlap; we use a Vec + linear scan since K is tiny (5).
    worst_pairs_heap: Vec<WorstPair>,
}

#[derive(Clone, Copy)]
struct WorstPair {
    res_a: usize,
    res_b: usize,
    overlap: f32,
}

#[derive(Clone, Copy)]
#[allow(dead_code)]
struct SimdDispatch {
    avx2: bool,
    neon: bool,
}

impl SimdDispatch {
    fn detect() -> Self {
        Self {
            avx2: crate::core::simd::cpu_features::has_avx2(),
            neon: crate::core::simd::cpu_features::has_neon(),
        }
    }
}

#[inline]
fn process_indices(
    atoms: &[Atom],
    atom: Atom,
    indices: &[usize],
    cfg: &GeometryConfig,
    state: &mut ClashState,
    dispatch: SimdDispatch,
) {
    let mut k = 0usize;
    while k + 8 <= indices.len() {
        let chunk = &indices[k..k + 8];
        #[cfg(target_arch = "x86_64")]
        if dispatch.avx2 {
            // SAFETY: dispatch.avx2 was set via cached `is_x86_feature_detected!`.
            unsafe { process_chunk_avx2(atoms, atom, chunk, cfg, state) };
            k += 8;
            continue;
        }
        #[cfg(target_arch = "aarch64")]
        if dispatch.neon {
            // SAFETY: dispatch.neon was set via cached `is_aarch64_feature_detected!`.
            unsafe { process_chunk_neon(atoms, atom, chunk, cfg, state) };
            k += 8;
            continue;
        }
        let _ = dispatch;
        for &j in chunk {
            process_pair(atom, atoms[j], cfg, state);
        }
        k += 8;
    }
    while k < indices.len() {
        process_pair(atom, atoms[indices[k]], cfg, state);
        k += 1;
    }
}

/// Decide whether a candidate pair should be skipped from clash analysis.
/// Rules:
///   * Symmetry: enforce other.res_idx > atom.res_idx so each unordered pair
///     is visited once.
///   * 1-2 exclusion: bonded peptide neighbours (res_delta == 1) within the
///     same chain are skipped (C(i)-N(i+1) is a real bond, not a clash).
///   * **NOT** skipped: cross-chain pairs (multimer interface clashes ARE
///     real clashes and the dominant artefact mode for AF-Multimer / docking).
#[inline(always)]
fn skip_pair(atom: Atom, other: Atom) -> bool {
    if other.res_idx <= atom.res_idx {
        return true;
    }
    if atom.chain_id == other.chain_id {
        let res_delta = other.res_idx - atom.res_idx;
        if res_delta <= 1 {
            return true;
        }
    }
    false
}

#[inline(always)]
fn record_clash(state: &mut ClashState, atom: Atom, other: Atom, overlap: f32, cfg: &GeometryConfig) {
    let inter_chain = atom.chain_id != other.chain_id;
    state.total_clashes += 1;
    if inter_chain {
        state.inter_chain_clashes += 1;
    }
    if overlap > cfg.severe_clash_tolerance {
        state.severe_clashes += 1;
        if inter_chain {
            state.inter_chain_severe_clashes += 1;
        }
    }
    if overlap > state.worst_overlap {
        state.worst_overlap = overlap;
    }
    if let Some(c) = state.per_residue_clashes.get_mut(atom.res_idx) {
        *c = c.saturating_add(1);
    }
    if let Some(c) = state.per_residue_clashes.get_mut(other.res_idx) {
        *c = c.saturating_add(1);
    }
    insert_worst_pair(
        &mut state.worst_pairs_heap,
        WorstPair {
            res_a: atom.res_idx,
            res_b: other.res_idx,
            overlap,
        },
    );
}

/// Count sliding 5-residue windows with `> CLASH_WINDOW_MAX` clashes.
/// O(n) over residues using a running sum.
fn count_collapsed_windows(per_residue: &[u32]) -> usize {
    let n = per_residue.len();
    if n < CLASH_WINDOW_LEN {
        return 0;
    }
    let mut count = 0usize;
    let mut window_sum: u32 = per_residue[..CLASH_WINDOW_LEN].iter().sum();
    if window_sum as usize > CLASH_WINDOW_MAX {
        count += 1;
    }
    for i in CLASH_WINDOW_LEN..n {
        window_sum = window_sum + per_residue[i] - per_residue[i - CLASH_WINDOW_LEN];
        if window_sum as usize > CLASH_WINDOW_MAX {
            count += 1;
        }
    }
    count
}

#[inline]
fn insert_worst_pair(heap: &mut Vec<WorstPair>, candidate: WorstPair) {
    if heap.len() < WORST_PAIRS_K {
        heap.push(candidate);
        return;
    }
    let (mut min_idx, mut min_overlap) = (0, heap[0].overlap);
    for (i, p) in heap.iter().enumerate().skip(1) {
        if p.overlap < min_overlap {
            min_idx = i;
            min_overlap = p.overlap;
        }
    }
    if candidate.overlap > min_overlap {
        heap[min_idx] = candidate;
    }
}

fn process_pair(atom: Atom, other: Atom, cfg: &GeometryConfig, state: &mut ClashState) {
    if skip_pair(atom, other) {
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
        record_clash(state, atom, other, overlap, cfg);
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn process_chunk_avx2(atoms: &[Atom], atom: Atom, chunk: &[usize], cfg: &GeometryConfig, state: &mut ClashState) {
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
    // SAFETY: caller checked AVX2 is available via cached detect.
    let dist2_buf = unsafe {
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
        let mut out = [0.0f32; 8];
        _mm256_storeu_ps(out.as_mut_ptr(), dist2);
        out
    };
    for (lane, &idx) in chunk.iter().enumerate() {
        let other = atoms[idx];
        process_pair_with_dist2(atom, other, dist2_buf[lane], cfg, state);
    }
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn process_chunk_neon(atoms: &[Atom], atom: Atom, chunk: &[usize], cfg: &GeometryConfig, state: &mut ClashState) {
    use std::arch::aarch64::*;
    debug_assert!(chunk.len() == 8);
    let mut xs = [0.0f32; 8];
    let mut ys = [0.0f32; 8];
    let mut zs = [0.0f32; 8];
    for (lane, &idx) in chunk.iter().enumerate() {
        let a = atoms[idx];
        xs[lane] = a.x;
        ys[lane] = a.y;
        zs[lane] = a.z;
    }
    // SAFETY: caller checked NEON is available via cached detect.
    let mut dist2_buf = [0.0f32; 8];
    unsafe {
        let ax = vdupq_n_f32(atom.x);
        let ay = vdupq_n_f32(atom.y);
        let az = vdupq_n_f32(atom.z);
        for off in [0usize, 4] {
            let x = vld1q_f32(xs.as_ptr().add(off));
            let y = vld1q_f32(ys.as_ptr().add(off));
            let z = vld1q_f32(zs.as_ptr().add(off));
            let dx = vsubq_f32(ax, x);
            let dy = vsubq_f32(ay, y);
            let dz = vsubq_f32(az, z);
            let dist2 = vaddq_f32(
                vmulq_f32(dx, dx),
                vaddq_f32(vmulq_f32(dy, dy), vmulq_f32(dz, dz)),
            );
            vst1q_f32(dist2_buf.as_mut_ptr().add(off), dist2);
        }
    }
    for (lane, &idx) in chunk.iter().enumerate() {
        let other = atoms[idx];
        process_pair_with_dist2(atom, other, dist2_buf[lane], cfg, state);
    }
}

fn process_pair_with_dist2(atom: Atom, other: Atom, dist2: f32, cfg: &GeometryConfig, state: &mut ClashState) {
    if skip_pair(atom, other) {
        return;
    }
    let dist = dist2.sqrt();
    let allowed = (vdw_radius(atom.element) + vdw_radius(other.element)) * cfg.vdw_scale;
    let overlap = allowed - dist;
    if overlap > cfg.clash_tolerance {
        record_clash(state, atom, other, overlap, cfg);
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

/// 3×3×3 neighbour-cell offsets for spatial-grid lookup.
/// Computed at compile time so the hot loop iterates over a static array.
const NEIGHBOR_CELLS: [(i32, i32, i32); 27] = {
    let mut cells = [(0i32, 0i32, 0i32); 27];
    let mut idx = 0usize;
    let mut dx = -1i32;
    while dx <= 1 {
        let mut dy = -1i32;
        while dy <= 1 {
            let mut dz = -1i32;
            while dz <= 1 {
                cells[idx] = (dx, dy, dz);
                idx += 1;
                dz += 1;
            }
            dy += 1;
        }
        dx += 1;
    }
    cells
};
