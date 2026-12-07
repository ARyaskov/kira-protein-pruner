use serde::Serialize;

use crate::core::Protein;
use crate::core::cell_list::CellList;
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
    /// Top-K clashing residue pairs ordered by overlap (descending); equal
    /// overlaps are ordered by residue index so the list does not depend on
    /// the order in which pairs were found.
    pub worst_pairs: Vec<(usize, usize)>,
}

/// Sliding window length (residues) used for `collapsed_window_count`.
const CLASH_WINDOW_LEN: usize = 5;
/// Maximum clashes allowed inside a single window before it is flagged.
const CLASH_WINDOW_MAX: usize = 3;

/// Maximum pairs retained in the top-K worst-overlap list.
const WORST_PAIRS_K: usize = 5;

/// Largest van der Waals radius among backbone elements; bounds the
/// distance at which any pair can still clash.
const MAX_VDW_RADIUS: f32 = 1.7;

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

/// Backbone atoms sorted by cell, with the per-atom fields the kernels test.
struct SortedAtoms {
    cells: CellList,
    res_idx: Vec<u32>,
    chain: Vec<u32>,
    element: Vec<Element>,
}

pub fn compute_steric_clashes(
    protein: &Protein,
    mask: &[u8],
    cfg: &GeometryConfig,
) -> StericClashReport {
    let atoms = collect_backbone_atoms(protein, mask);
    let mut state = ClashState {
        per_residue_clashes: vec![0u32; protein.n_res],
        ..ClashState::default()
    };

    // A pair clashes when `allowed - dist > clash_tolerance`, and `allowed`
    // is at most `2 * MAX_VDW_RADIUS * vdw_scale`, so no pair further apart
    // than `horizon` can clash. The margin keeps the squared-distance
    // prefilter conservative against rounding; every survivor still goes
    // through the exact test.
    let horizon = 2.0 * MAX_VDW_RADIUS * cfg.vdw_scale - cfg.clash_tolerance;
    if atoms.len() >= 2 && horizon > 0.0 {
        let horizon2 = (horizon + 1e-3) * (horizon + 1e-3);
        // Cells of side `horizon` keep every possible partner inside the
        // 3x3x3 block. The scan is scalar on purpose: a rod of three such
        // cells holds two or three atoms, too few for an eight-wide lane
        // loop to ever run, and its setup cost was measurable.
        let sorted = sort_atoms(&atoms, horizon);
        for atom in &atoms {
            sorted
                .cells
                .for_each_neighbor_range(atom.x, atom.y, atom.z, |range| {
                    scan_range(&sorted, range, *atom, horizon2, cfg, &mut state);
                });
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

    state.worst_pairs.sort_by(worst_first);
    let worst_pairs: Vec<(usize, usize)> = state
        .worst_pairs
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

fn sort_atoms(atoms: &[Atom], cell: f32) -> SortedAtoms {
    let xs: Vec<f32> = atoms.iter().map(|a| a.x).collect();
    let ys: Vec<f32> = atoms.iter().map(|a| a.y).collect();
    let zs: Vec<f32> = atoms.iter().map(|a| a.z).collect();
    let cells = CellList::build(&xs, &ys, &zs, |_| true, cell);
    let res_idx = cells
        .idx
        .iter()
        .map(|&k| atoms[k as usize].res_idx as u32)
        .collect();
    let chain = cells
        .idx
        .iter()
        .map(|&k| atoms[k as usize].chain_id as u32)
        .collect();
    let element = cells
        .idx
        .iter()
        .map(|&k| atoms[k as usize].element)
        .collect();
    SortedAtoms {
        cells,
        res_idx,
        chain,
        element,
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
    /// The `WORST_PAIRS_K` worst pairs seen so far, unordered.
    worst_pairs: Vec<WorstPair>,
}

#[derive(Clone, Copy)]
struct WorstPair {
    res_a: usize,
    res_b: usize,
    overlap: f32,
}

/// Larger overlap first; among equal overlaps the lower residue pair first.
fn worst_first(a: &WorstPair, b: &WorstPair) -> std::cmp::Ordering {
    b.overlap
        .partial_cmp(&a.overlap)
        .unwrap_or(std::cmp::Ordering::Equal)
        .then((a.res_a, a.res_b).cmp(&(b.res_a, b.res_b)))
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
fn skip_pair(atom: Atom, other_res: usize, other_chain: u8) -> bool {
    other_res <= atom.res_idx || (atom.chain_id == other_chain && other_res - atom.res_idx <= 1)
}

#[inline(always)]
fn record_clash(
    state: &mut ClashState,
    atom: Atom,
    other_res: usize,
    other_chain: u8,
    overlap: f32,
    cfg: &GeometryConfig,
) {
    let inter_chain = atom.chain_id != other_chain;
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
    if let Some(c) = state.per_residue_clashes.get_mut(other_res) {
        *c = c.saturating_add(1);
    }
    insert_worst_pair(
        &mut state.worst_pairs,
        WorstPair {
            res_a: atom.res_idx,
            res_b: other_res,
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

/// Keeps the `WORST_PAIRS_K` pairs that sort first under [`worst_first`].
#[inline]
fn insert_worst_pair(kept: &mut Vec<WorstPair>, candidate: WorstPair) {
    if kept.len() < WORST_PAIRS_K {
        kept.push(candidate);
        return;
    }
    let (mut last_idx, mut last) = (0usize, kept[0]);
    for (i, p) in kept.iter().enumerate().skip(1) {
        if worst_first(p, &last) == std::cmp::Ordering::Greater {
            last_idx = i;
            last = *p;
        }
    }
    if worst_first(&candidate, &last) == std::cmp::Ordering::Less {
        kept[last_idx] = candidate;
    }
}

/// Exact test for one candidate that passed the distance prefilter.
#[inline(always)]
fn test_pair(
    sorted: &SortedAtoms,
    p: usize,
    atom: Atom,
    dist2: f32,
    cfg: &GeometryConfig,
    state: &mut ClashState,
) {
    let other_res = sorted.res_idx[p] as usize;
    let other_chain = sorted.chain[p] as u8;
    let dist = dist2.sqrt();
    let allowed = (vdw_radius(atom.element) + vdw_radius(sorted.element[p])) * cfg.vdw_scale;
    let overlap = allowed - dist;
    if overlap > cfg.clash_tolerance {
        record_clash(state, atom, other_res, other_chain, overlap, cfg);
    }
}

fn scan_range(
    sorted: &SortedAtoms,
    range: std::ops::Range<usize>,
    atom: Atom,
    horizon2: f32,
    cfg: &GeometryConfig,
    state: &mut ClashState,
) {
    let c = &sorted.cells;
    for p in range {
        if skip_pair(atom, sorted.res_idx[p] as usize, sorted.chain[p] as u8) {
            continue;
        }
        let dx = atom.x - c.xs[p];
        let dy = atom.y - c.ys[p];
        let dz = atom.z - c.zs[p];
        let dist2 = dx * dx + dy * dy + dz * dz;
        if dist2 < horizon2 {
            test_pair(sorted, p, atom, dist2, cfg, state);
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
        let mut push = |element: Element, x: f32, y: f32, z: f32| {
            if !x.is_nan() {
                atoms.push(Atom {
                    res_idx: i,
                    chain_id,
                    element,
                    x,
                    y,
                    z,
                });
            }
        };
        push(
            Element::C,
            protein.ca_x[i],
            protein.ca_y[i],
            protein.ca_z[i],
        );
        push(Element::N, protein.n_x[i], protein.n_y[i], protein.n_z[i]);
        push(Element::C, protein.c_x[i], protein.c_y[i], protein.c_z[i]);
        push(Element::O, protein.o_x[i], protein.o_y[i], protein.o_z[i]);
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
