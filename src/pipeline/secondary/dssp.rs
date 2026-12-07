//! Secondary-structure assignment by the Kabsch & Sander algorithm (DSSP).
//!
//! Reference: Kabsch W., Sander C., *Dictionary of protein secondary
//! structure*, Biopolymers 1983, 22:2577-2637.
//!
//! ## The hydrogen bond
//!
//! A backbone H-bond is scored by the electrostatic energy between the
//! N–H of the donor and the C=O of the acceptor:
//!
//! ```text
//! E = Q · ( 1/r_ON + 1/r_CH − 1/r_OH − 1/r_CN )   kcal/mol,  Q = 0.084 · 332
//! ```
//!
//! A bond exists when `E < −0.5` kcal/mol. The amide hydrogen is placed
//! analytically from the previous residue's C and O (the N–H points opposite
//! to the preceding C=O), which is exact for a planar trans peptide. Proline
//! has no amide hydrogen and therefore never donates.
//!
//! Each residue keeps its **two lowest-energy** acceptors, as in the original
//! algorithm. Keeping the first two encountered instead — which this module
//! used to do — silently changes the bond graph and with it every downstream
//! pattern.
//!
//! ## Patterns
//!
//! With `Hbond(i, j)` meaning "N–H of `j` donates to C=O of `i`":
//!
//! * **n-turn at `i`**: `Hbond(i, i+n)` for n ∈ {3, 4, 5}.
//! * **α-helix (H)**: 4-turns at both `i−1` and `i` mark `i … i+3`. A single
//!   4-turn is *not* a helix; requiring two consecutive turns is what keeps
//!   the algorithm from over-assigning α (the previous code marked five
//!   residues per isolated bond).
//! * **3₁₀-helix (G)** and **π-helix (I)**: the same rule on 3- and 5-turns.
//! * **Parallel bridge** `i, j`: `Hbond(i−1, j) ∧ Hbond(j, i+1)` or
//!   `Hbond(j−1, i) ∧ Hbond(i, j+1)`.
//! * **Antiparallel bridge** `i, j`: `Hbond(i, j) ∧ Hbond(j, i)` or
//!   `Hbond(i−1, j+1) ∧ Hbond(j−1, i+1)`.
//! * **Ladder**: a run of consecutive bridges of one type. A residue in a
//!   ladder of length ≥ 2 is **E** (extended strand); an isolated bridge is
//!   **B**.
//! * **Turn (T)**: any n-turn not already helical.
//! * **Bend (S)**: `κ`, the angle between CA(i)−CA(i−2) and CA(i+2)−CA(i),
//!   exceeds 70°.
//!
//! Overlaps resolve in the DSSP priority order H, B, E, G, I, T, S.
//!
//! ## Output
//!
//! [`compute_dssp_labels`] returns the pipeline's three-state encoding
//! (0 = coil, 1 = helix, 2 = strand) with H/G/I folded into helix and E/B
//! into strand. [`compute_dssp_codes`] returns the full eight-state
//! assignment for callers that need it.
//!
//! Chain boundaries are respected where the patterns need sequence
//! neighbours: turns and helices stay within one chain, a bridge requires
//! each of its two residues to have both peptide neighbours in its own
//! chain, and the amide hydrogen is not reconstructed across a break in the
//! author numbering. Hydrogen bonds themselves may cross chains, which is how
//! inter-chain β-sheets are found.

use crate::core::Protein;
use crate::core::cell_list::CellList;

const Q_FACTOR: f32 = 27.888;
const HBOND_ENERGY_CUTOFF: f32 = -0.5;
/// Maximum N–O distance worth computing an energy for. DSSP's quick filter.
const HBOND_MAX_DIST: f32 = 5.2;
/// N–H bond length used to reconstruct H from N and the previous C=O.
const NH_BOND_LENGTH: f32 = 1.01;
/// Bend threshold for the κ angle, degrees.
const BEND_KAPPA: f32 = 70.0;
/// Smallest interatomic distance accepted in the energy term, guarding
/// against a division blow-up on degenerate coordinates.
const MIN_RADIUS: f32 = 0.5;

/// Eight-state DSSP assignment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DsspCode {
    /// α-helix.
    H,
    /// Isolated β-bridge.
    B,
    /// Extended strand in a β-ladder.
    E,
    /// 3₁₀-helix.
    G,
    /// π-helix.
    I,
    /// Hydrogen-bonded turn.
    T,
    /// Bend.
    S,
    /// Loop or irregular.
    Coil,
}

impl DsspCode {
    /// Single-letter code, blank for coil (DSSP's own convention).
    pub fn as_char(self) -> char {
        match self {
            DsspCode::H => 'H',
            DsspCode::B => 'B',
            DsspCode::E => 'E',
            DsspCode::G => 'G',
            DsspCode::I => 'I',
            DsspCode::T => 'T',
            DsspCode::S => 'S',
            DsspCode::Coil => ' ',
        }
    }

    /// The pipeline's three-state encoding: 0 = coil, 1 = helix, 2 = strand.
    pub fn as_three_state(self) -> u8 {
        match self {
            DsspCode::H | DsspCode::G | DsspCode::I => 1,
            DsspCode::E | DsspCode::B => 2,
            DsspCode::T | DsspCode::S | DsspCode::Coil => 0,
        }
    }
}

/// DSSP labels in the pipeline's three-state encoding (0 = coil, 1 = helix,
/// 2 = strand). Masked residues are coil.
pub fn compute_dssp_labels(protein: &Protein, mask: &[u8]) -> Vec<u8> {
    compute_dssp_codes(protein, mask)
        .into_iter()
        .map(|c| c.as_three_state())
        .collect()
}

/// Full eight-state DSSP assignment, one entry per residue.
pub fn compute_dssp_codes(protein: &Protein, mask: &[u8]) -> Vec<DsspCode> {
    let n = protein.n_res;
    if n == 0 {
        return Vec::new();
    }
    if mask.len() != n {
        return vec![DsspCode::Coil; n];
    }

    let hydrogens = place_amide_hydrogens(protein, mask);
    let bonds = find_hbonds(protein, mask, &hydrogens);
    assign_codes(protein, mask, &bonds)
}

/// The backbone hydrogen-bond network as DSSP sees it: for every residue,
/// the (at most two) C=O acceptors its N–H donates to, and the number of
/// N–H donors its own C=O receives. This is the single H-bond engine of the
/// pipeline; the geometry filters read it rather than keeping a separate
/// distance-and-angle approximation.
#[derive(Debug, Clone, Default)]
pub struct HBondSet {
    donors: BondTable,
    accepted: Vec<u8>,
    /// True where the residue's N–H exists and was probed (not proline, not
    /// the first residue of a chain, backbone present).
    can_donate: Vec<bool>,
}

impl HBondSet {
    pub fn len(&self) -> usize {
        self.donors.len()
    }

    pub fn is_empty(&self) -> bool {
        self.donors.is_empty()
    }

    /// Residue `j` donates at least one bond from its N–H.
    #[inline]
    pub fn donates(&self, j: usize) -> bool {
        self.donors
            .get(j)
            .map(|b| b.partners[0] != usize::MAX)
            .unwrap_or(false)
    }

    /// Residue `i`'s C=O accepts at least one bond.
    #[inline]
    pub fn accepts(&self, i: usize) -> bool {
        self.accepted.get(i).copied().unwrap_or(0) > 0
    }

    /// Residue `j` has an amide hydrogen that could donate.
    #[inline]
    pub fn can_donate(&self, j: usize) -> bool {
        self.can_donate.get(j).copied().unwrap_or(false)
    }

    /// Acceptor residues of `j`'s N–H, best energy first.
    pub fn acceptors_of(&self, j: usize) -> impl Iterator<Item = (usize, f32)> + '_ {
        let b = self.donors.get(j).copied().unwrap_or_default();
        (0..2)
            .filter(move |&k| b.partners[k] != usize::MAX)
            .map(move |k| (b.partners[k], b.energies[k]))
    }

    /// Total number of bonds (each donor counts its bonds separately).
    pub fn total(&self) -> usize {
        self.donors
            .iter()
            .map(|b| b.partners.iter().filter(|&&p| p != usize::MAX).count())
            .sum()
    }
}

/// Computes the backbone H-bond network with the Kabsch–Sander energy.
pub fn compute_hbonds(protein: &Protein, mask: &[u8]) -> HBondSet {
    let n = protein.n_res;
    if n == 0 || mask.len() != n {
        return HBondSet::default();
    }
    let hydrogens = place_amide_hydrogens(protein, mask);
    let donors = find_hbonds(protein, mask, &hydrogens);
    let mut accepted = vec![0u8; n];
    for b in &donors {
        for &p in &b.partners {
            if p != usize::MAX {
                accepted[p] = accepted[p].saturating_add(1);
            }
        }
    }
    let can_donate = hydrogens.iter().map(|h| h[0].is_finite()).collect();
    HBondSet {
        donors,
        accepted,
        can_donate,
    }
}

/// Amide hydrogen positions, NaN where the residue cannot donate (first
/// residue of a chain, proline, missing atoms, or a break in the numbering
/// which means the preceding residue is not actually bonded).
fn place_amide_hydrogens(protein: &Protein, mask: &[u8]) -> Vec<[f32; 3]> {
    let n = protein.n_res;
    let mut out = vec![[f32::NAN; 3]; n];
    for i in 1..n {
        if mask[i] != 0 || mask[i - 1] != 0 {
            continue;
        }
        // Proline's ring nitrogen carries no hydrogen.
        if protein.aa[i] == 12 {
            continue;
        }
        // The previous residue must be the actual peptide predecessor.
        if !protein.is_sequential(i - 1) {
            continue;
        }
        let nx = protein.n_x[i];
        let ny = protein.n_y[i];
        let nz = protein.n_z[i];
        let cx = protein.c_x[i - 1];
        let ox = protein.o_x[i - 1];
        if nx.is_nan() || cx.is_nan() || ox.is_nan() {
            continue;
        }
        // N–H points opposite to the preceding C=O.
        let v = [
            cx - protein.o_x[i - 1],
            protein.c_y[i - 1] - protein.o_y[i - 1],
            protein.c_z[i - 1] - protein.o_z[i - 1],
        ];
        let len = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        if len.partial_cmp(&1e-3) != Some(std::cmp::Ordering::Greater) {
            continue;
        }
        let s = NH_BOND_LENGTH / len;
        out[i] = [nx + v[0] * s, ny + v[1] * s, nz + v[2] * s];
    }
    out
}

/// The two lowest-energy acceptors of each donor residue.
#[derive(Debug, Clone, Copy)]
struct DonorBonds {
    /// Acceptor residue indices, best first. `usize::MAX` when unused.
    partners: [usize; 2],
    energies: [f32; 2],
}

impl Default for DonorBonds {
    fn default() -> Self {
        Self {
            partners: [usize::MAX; 2],
            energies: [0.0; 2],
        }
    }
}

impl DonorBonds {
    /// Keeps the candidate if it is among the two best seen so far.
    fn offer(&mut self, acceptor: usize, energy: f32) {
        if energy < self.energies[0] || self.partners[0] == usize::MAX {
            self.partners[1] = self.partners[0];
            self.energies[1] = self.energies[0];
            self.partners[0] = acceptor;
            self.energies[0] = energy;
        } else if energy < self.energies[1] || self.partners[1] == usize::MAX {
            self.partners[1] = acceptor;
            self.energies[1] = energy;
        }
    }

    fn has(&self, acceptor: usize) -> bool {
        self.partners[0] == acceptor || self.partners[1] == acceptor
    }
}

/// `bonds[j]` holds the acceptors that the N–H of residue `j` donates to.
type BondTable = Vec<DonorBonds>;

/// `hbond(bonds, acceptor, donor)`: is there an H-bond from the N–H of
/// `donor` to the C=O of `acceptor`? This is DSSP's `Hbond(acceptor, donor)`.
#[inline]
fn hbond(bonds: &BondTable, acceptor: usize, donor: usize) -> bool {
    match bonds.get(donor) {
        Some(b) => b.has(acceptor),
        None => false,
    }
}

/// Grid-accelerated search for backbone H-bonds.
///
/// The naive form is a double loop over donors and acceptors, which is
/// O(N²): 8.4 million pairs on a 2900-residue trimer. Binning the acceptor
/// carbonyls into cells of the cutoff size makes it linear in the number of
/// residues.
fn find_hbonds(protein: &Protein, mask: &[u8], hydrogens: &[[f32; 3]]) -> BondTable {
    let n = protein.n_res;
    let mut bonds: BondTable = vec![DonorBonds::default(); n];

    // Acceptor carbonyl oxygens, binned at the H-bond cutoff.
    let acceptors = CellList::build(
        &protein.o_x,
        &protein.o_y,
        &protein.o_z,
        |i| mask[i] == 0 && !protein.c_x[i].is_nan(),
        HBOND_MAX_DIST,
    );

    let max_dist2 = HBOND_MAX_DIST * HBOND_MAX_DIST;
    for j in 0..n {
        if mask[j] != 0 {
            continue;
        }
        let h = hydrogens[j];
        if h[0].is_nan() {
            continue;
        }
        let nx = protein.n_x[j];
        let ny = protein.n_y[j];
        let nz = protein.n_z[j];
        acceptors.for_each_candidate(nx, ny, nz, |p, d2| {
            // A residue does not bond to itself or to its immediate
            // peptide neighbours. Bonds across chains are allowed:
            // that is how inter-chain β-sheets are found.
            let i = acceptors.idx[p] as usize;
            if d2 > max_dist2 || i == j {
                return;
            }
            if protein.chain_id[i] == protein.chain_id[j] && i.abs_diff(j) < 2 {
                return;
            }
            let energy = hbond_energy(protein, h, j, i);
            if energy < HBOND_ENERGY_CUTOFF {
                bonds[j].offer(i, energy);
            }
        });
    }
    bonds
}

/// Kabsch–Sander electrostatic energy, kcal/mol, for the bond from the N–H
/// of `donor` (hydrogen at `h`) to the C=O of `acceptor`.
fn hbond_energy(protein: &Protein, h: [f32; 3], donor: usize, acceptor: usize) -> f32 {
    let nn = [protein.n_x[donor], protein.n_y[donor], protein.n_z[donor]];
    let c = [
        protein.c_x[acceptor],
        protein.c_y[acceptor],
        protein.c_z[acceptor],
    ];
    let o = [
        protein.o_x[acceptor],
        protein.o_y[acceptor],
        protein.o_z[acceptor],
    ];

    let r_on = dist(o, nn);
    let r_ch = dist(c, h);
    let r_oh = dist(o, h);
    let r_cn = dist(c, nn);
    if r_on < MIN_RADIUS || r_ch < MIN_RADIUS || r_oh < MIN_RADIUS || r_cn < MIN_RADIUS {
        // Degenerate geometry: refuse to invent a bond rather than return
        // an energy dominated by a near-zero denominator.
        return 0.0;
    }
    Q_FACTOR * (1.0 / r_on + 1.0 / r_ch - 1.0 / r_oh - 1.0 / r_cn)
}

/// Bridge type between two residues.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Bridge {
    Parallel,
    Antiparallel,
}

fn assign_codes(protein: &Protein, mask: &[u8], bonds: &BondTable) -> Vec<DsspCode> {
    let n = protein.n_res;

    // ---- n-turns -------------------------------------------------------
    // turn[k][i] is true when there is an (k+3)-turn at i.
    let mut turn = [vec![false; n], vec![false; n], vec![false; n]];
    for (k, len) in [3usize, 4, 5].iter().enumerate() {
        for i in 0..n {
            let j = i + len;
            if j >= n || mask[i] != 0 || mask[j] != 0 {
                continue;
            }
            if protein.chain_id[i] != protein.chain_id[j] {
                continue;
            }
            if hbond(bonds, i, j) {
                turn[k][i] = true;
            }
        }
    }

    // ---- helices -------------------------------------------------------
    // Two consecutive n-turns are required; a lone turn is only T.
    let mut helix = [vec![false; n], vec![false; n], vec![false; n]];
    for (k, len) in [3usize, 4, 5].iter().enumerate() {
        for i in 1..n {
            if !(turn[k][i - 1] && turn[k][i]) {
                continue;
            }
            let end = (i + len - 1).min(n - 1);
            for r in i..=end {
                if mask[r] == 0 && protein.chain_id[r] == protein.chain_id[i] {
                    helix[k][r] = true;
                }
            }
        }
    }

    // ---- bridges and ladders -------------------------------------------
    // bridge_partners[i] collects (partner, type) for every bridge at i.
    let mut bridge_partners: Vec<smallvec::SmallVec<[(usize, Bridge); 2]>> =
        vec![Default::default(); n];
    // Every bridge pattern contains an H-bond between one of i−1, i, i+1
    // and one of j−1, j, j+1, so the partners of a residue's neighbourhood
    // are the only j worth testing. Walking those instead of every j > i
    // takes the search from O(N²) to O(N·bonds); the test itself and the
    // order in which bridges are recorded (ascending j for each i) are
    // unchanged.
    let donors_to = donors_by_acceptor(bonds, n);
    let mut candidates: Vec<usize> = Vec::with_capacity(32);
    for i in 1..n.saturating_sub(1) {
        if mask[i] != 0 {
            continue;
        }
        candidates.clear();
        for k in (i - 1)..=(i + 1) {
            if let Some(b) = bonds.get(k) {
                for &a in &b.partners {
                    if a != usize::MAX {
                        candidates.extend((a.saturating_sub(1))..=(a + 1));
                    }
                }
            }
            if let Some(list) = donors_to.get(k) {
                for &d in list {
                    candidates.extend((d.saturating_sub(1))..=(d + 1));
                }
            }
        }
        candidates.sort_unstable();
        candidates.dedup();
        for &j in &candidates {
            if j < i + 3 || j + 1 >= n {
                continue;
            }
            if mask[j] != 0 {
                continue;
            }
            // The patterns index i−1/i+1 and j−1/j+1, so each residue needs
            // both peptide neighbours in its own chain. The two residues
            // themselves may sit in different chains: inter-chain β-sheets
            // are real and DSSP scores them.
            if !same_chain_neighbourhood(protein, i) || !same_chain_neighbourhood(protein, j) {
                continue;
            }
            let parallel = (hbond(bonds, i - 1, j) && hbond(bonds, j, i + 1))
                || (hbond(bonds, j - 1, i) && hbond(bonds, i, j + 1));
            let antiparallel = (hbond(bonds, i, j) && hbond(bonds, j, i))
                || (hbond(bonds, i - 1, j + 1) && hbond(bonds, j - 1, i + 1));
            let kind = if antiparallel {
                Some(Bridge::Antiparallel)
            } else if parallel {
                Some(Bridge::Parallel)
            } else {
                None
            };
            if let Some(kind) = kind {
                bridge_partners[i].push((j, kind));
                bridge_partners[j].push((i, kind));
            }
        }
    }

    // A residue is E when one of its bridges continues into a ladder, i.e.
    // the neighbouring residue bridges with the partner's neighbour in the
    // matching direction. Otherwise the bridge is isolated: B.
    let mut extended = vec![false; n];
    let mut isolated = vec![false; n];
    for i in 0..n {
        for &(j, kind) in bridge_partners[i].iter() {
            let continues = match kind {
                Bridge::Parallel => {
                    has_bridge(&bridge_partners, i + 1, j + 1, kind)
                        || (i > 0 && j > 0 && has_bridge(&bridge_partners, i - 1, j - 1, kind))
                }
                Bridge::Antiparallel => {
                    (j > 0 && has_bridge(&bridge_partners, i + 1, j - 1, kind))
                        || (i > 0 && has_bridge(&bridge_partners, i - 1, j + 1, kind))
                }
            };
            if continues {
                extended[i] = true;
            } else {
                isolated[i] = true;
            }
        }
    }

    // ---- bends ---------------------------------------------------------
    let mut bend = vec![false; n];
    for i in 2..n.saturating_sub(2) {
        if mask[i] != 0 || mask[i - 2] != 0 || mask[i + 2] != 0 {
            continue;
        }
        let c = protein.chain_id[i];
        if protein.chain_id[i - 2] != c || protein.chain_id[i + 2] != c {
            continue;
        }
        if let Some(kappa) = kappa_angle(protein, i)
            && kappa > BEND_KAPPA
        {
            bend[i] = true;
        }
    }

    // ---- priority resolution -------------------------------------------
    let mut out = vec![DsspCode::Coil; n];
    for i in 0..n {
        if mask[i] != 0 {
            continue;
        }
        out[i] = if helix[1][i] {
            DsspCode::H
        } else if isolated[i] && !extended[i] {
            DsspCode::B
        } else if extended[i] {
            DsspCode::E
        } else if helix[0][i] {
            DsspCode::G
        } else if helix[2][i] {
            DsspCode::I
        } else if turn_at_or_inside(&turn, protein, mask, i) {
            DsspCode::T
        } else if bend[i] {
            DsspCode::S
        } else {
            DsspCode::Coil
        };
    }
    out
}

/// For each acceptor residue, the donors whose N–H bonds to its C=O; the
/// transpose of the bond table.
fn donors_by_acceptor(bonds: &BondTable, n: usize) -> Vec<smallvec::SmallVec<[usize; 4]>> {
    let mut out: Vec<smallvec::SmallVec<[usize; 4]>> = vec![Default::default(); n];
    for (donor, b) in bonds.iter().enumerate() {
        for &a in &b.partners {
            if a != usize::MAX && a < n {
                out[a].push(donor);
            }
        }
    }
    out
}

/// True when residue `i` has both peptide neighbours in the same chain, so
/// the bridge patterns that reference `i−1` and `i+1` are meaningful.
#[inline]
fn same_chain_neighbourhood(protein: &Protein, i: usize) -> bool {
    if i == 0 || i + 1 >= protein.n_res {
        return false;
    }
    let c = protein.chain_id[i];
    protein.chain_id[i - 1] == c && protein.chain_id[i + 1] == c
}

#[inline]
fn has_bridge(
    partners: &[smallvec::SmallVec<[(usize, Bridge); 2]>],
    i: usize,
    j: usize,
    kind: Bridge,
) -> bool {
    match partners.get(i) {
        Some(list) => list.iter().any(|&(p, k)| p == j && k == kind),
        None => false,
    }
}

/// A residue is in a turn when it lies strictly inside an n-turn: for a
/// turn starting at `s` (H-bond from `s+n` back to `s`), the residues
/// `s+1 … s+n−1` are turn residues. The two bonded ends are not.
fn turn_at_or_inside(turn: &[Vec<bool>; 3], protein: &Protein, mask: &[u8], i: usize) -> bool {
    for (k, len) in [3usize, 4, 5].iter().enumerate() {
        for back in 1..*len {
            let Some(start) = i.checked_sub(back) else {
                break;
            };
            if !turn[k][start] {
                continue;
            }
            if start + len < protein.n_res
                && mask[start] == 0
                && protein.chain_id[start] == protein.chain_id[i]
            {
                return true;
            }
        }
    }
    false
}

/// DSSP's κ: the angle between CA(i)−CA(i−2) and CA(i+2)−CA(i), degrees.
fn kappa_angle(protein: &Protein, i: usize) -> Option<f32> {
    let a = [
        protein.ca_x[i] - protein.ca_x[i - 2],
        protein.ca_y[i] - protein.ca_y[i - 2],
        protein.ca_z[i] - protein.ca_z[i - 2],
    ];
    let b = [
        protein.ca_x[i + 2] - protein.ca_x[i],
        protein.ca_y[i + 2] - protein.ca_y[i],
        protein.ca_z[i + 2] - protein.ca_z[i],
    ];
    let na = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
    let nb = (b[0] * b[0] + b[1] * b[1] + b[2] * b[2]).sqrt();
    if na.partial_cmp(&1e-3) != Some(std::cmp::Ordering::Greater)
        || nb.partial_cmp(&1e-3) != Some(std::cmp::Ordering::Greater)
    {
        return None;
    }
    let cos = ((a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) / (na * nb)).clamp(-1.0, 1.0);
    Some(cos.acos().to_degrees())
}

#[inline]
fn dist(a: [f32; 3], b: [f32; 3]) -> f32 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    let dz = a[2] - b[2];
    (dx * dx + dy * dy + dz * dz).sqrt()
}

#[cfg(test)]
#[path = "dssp_tests.rs"]
mod tests;
