#[derive(Debug, Clone, Default)]
pub struct Protein {
    pub n_res: usize,
    pub ca_x: Vec<f32>,
    pub ca_y: Vec<f32>,
    pub ca_z: Vec<f32>,
    pub n_x: Vec<f32>,
    pub n_y: Vec<f32>,
    pub n_z: Vec<f32>,
    pub c_x: Vec<f32>,
    pub c_y: Vec<f32>,
    pub c_z: Vec<f32>,
    pub o_x: Vec<f32>,
    pub o_y: Vec<f32>,
    pub o_z: Vec<f32>,
    /// Virtual CB pseudo-atom placed from N, CA and C with the standard
    /// ideal-geometry construction (see [`Protein::populate_cb`]). NaN if any
    /// of N/CA/C is missing or for glycine. Populated after parsing.
    pub cb_x: Vec<f32>,
    pub cb_y: Vec<f32>,
    pub cb_z: Vec<f32>,
    pub aa: Vec<u8>,
    /// Flat 0..=255 chain index. Use `chain_label()` to render to a human
    /// label like `"A"`, `"AB"`, etc. — chains are NOT ASCII-encoded so
    /// large assemblies (4V6X with 192 chains, viral capsids, ribosomes…)
    /// do not alias as they did with the old `(idx % 26)` scheme.
    pub chain_id: Vec<u8>,
    /// Author chain label per `chain_id`, indexed by that id: `auth_asym_id`
    /// for mmCIF, the `chainID` column for PDB. This is the label PyMOL,
    /// ChimeraX, DSSP and SIFTS use, so it is what every report must show.
    /// Empty when the input carried no labels (synthetic test structures).
    pub chain_labels: Vec<String>,
    /// mmCIF label_asym_id per internal chain id.
    pub label_chains: Vec<String>,
    /// mmCIF label_seq_id per retained residue.
    pub label_seq: Vec<Option<i32>>,
    /// Translation removed from the input atom coordinates during centering.
    pub center_offset: [f32; 3],
    /// Author residue number (`auth_seq_id` / PDB `resSeq`) — the numbering
    /// used in the literature and in every external annotation. Kept so that
    /// a result can be joined back to the input file, and so that a gap in
    /// the numbering can be told apart from a broken bond.
    pub res_seq: Vec<i32>,
    /// Insertion code (`pdbx_PDB_ins_code` / PDB `iCode`), `b' '` when none.
    /// Antibody numbering schemes rely on these.
    pub ins_code: Vec<u8>,
    /// Raw temperature-factor column (PDB columns 61–66, mmCIF
    /// `B_iso_or_equiv`) of the CA atom, exactly as written in the file.
    /// NaN when the atom carried no value. What this number *means* depends
    /// on the file's origin — see `core::confidence`.
    pub b_factor: Vec<f32>,
    /// Per-residue predicted confidence on the 0–100 scale. `Some` only when
    /// the input was recognised as a predicted model (or the user forced it
    /// with `--confidence-source plddt`). Experimental structures get `None`
    /// so that a crystallographic B-factor is never mistaken for pLDDT.
    pub plddt: Option<Vec<f32>>,
}

impl Protein {
    pub fn new() -> Self {
        Self::default()
    }

    /// Per-residue pLDDT if the structure is a predicted model, else `None`.
    /// Consumers that gate on confidence must go through this accessor (or
    /// the field) and never read `b_factor`.
    #[inline]
    pub fn plddt_slice(&self) -> Option<&[f32]> {
        match &self.plddt {
            Some(v) if v.len() == self.n_res => Some(v.as_slice()),
            _ => None,
        }
    }

    /// The author chain label of residue `i` — what belongs in a report.
    /// Falls back to the synthetic base-26 label when the input carried no
    /// chain labels.
    pub fn auth_chain(&self, i: usize) -> String {
        let id = self.chain_id.get(i).copied().unwrap_or(0);
        self.chain_label_of(id)
    }

    /// The author label of chain `id`, or the synthetic base-26 label when
    /// the input carried none.
    pub fn chain_label_of(&self, id: u8) -> String {
        match self.chain_labels.get(id as usize) {
            Some(label) if !label.is_empty() => label.clone(),
            _ => Self::chain_label(id),
        }
    }

    pub fn label_chain(&self, i: usize) -> Option<&str> {
        self.label_chains
            .get(usize::from(*self.chain_id.get(i)?))
            .map(String::as_str)
    }

    pub fn label_seq(&self, i: usize) -> Option<i32> {
        self.label_seq.get(i).copied().flatten()
    }

    pub fn original_position(&self, coordinates: [f32; 3]) -> [f32; 3] {
        std::array::from_fn(|axis| coordinates[axis] + self.center_offset[axis])
    }

    /// Author residue number of residue `i`. Falls back to the 1-based
    /// internal index for inputs that carried no numbering.
    #[inline]
    pub fn auth_seq(&self, i: usize) -> i32 {
        match self.res_seq.get(i) {
            Some(&v) => v,
            None => i as i32 + 1,
        }
    }

    /// Insertion code of residue `i`, or `None` when blank.
    #[inline]
    pub fn ins_code_of(&self, i: usize) -> Option<char> {
        match self.ins_code.get(i).copied() {
            Some(c) if c != b' ' && c != 0 => Some(c as char),
            _ => None,
        }
    }

    /// Author residue number with its insertion code, e.g. `45` or `52A`.
    /// This is the value to print next to a chain label in reports.
    pub fn auth_residue(&self, i: usize) -> String {
        match self.ins_code_of(i) {
            Some(code) => format!("{}{}", self.auth_seq(i), code),
            None => self.auth_seq(i).to_string(),
        }
    }

    /// Residue identifier the way a user writes it: `A:45`, or `A:52A` when
    /// an insertion code is present. Use this in messages and reports.
    pub fn residue_label(&self, i: usize) -> String {
        format!("{}:{}", self.auth_chain(i), self.auth_residue(i))
    }

    /// Whether the peptide bond between residues `i` and `i + 1` is expected.
    /// Prefer polymer positions where available and use author numbering otherwise.
    ///
    /// A `false` here means the deposition simply does not model the residues
    /// in between (a disordered loop), so the long CA–CA distance across the
    /// gap is not a modelling error. Residues sharing a number but differing
    /// in insertion code (`52`, `52A`, `52B`) are consecutive.
    pub fn is_sequential(&self, i: usize) -> bool {
        if i + 1 >= self.n_res {
            return false;
        }
        if self.chain_id.get(i) != self.chain_id.get(i + 1) {
            return false;
        }
        if let (Some(a), Some(b)) = (self.label_seq(i), self.label_seq(i + 1)) {
            return a.checked_add(1) == Some(b);
        }
        if self.res_seq.len() != self.n_res {
            // No numbering available: assume the file is contiguous, which
            // reproduces the behaviour from before numbering was kept.
            return true;
        }
        let (a, b) = (self.res_seq[i], self.res_seq[i + 1]);
        if a.checked_add(1) == Some(b) {
            return true;
        }
        // Same number with a rising insertion code is still consecutive.
        b == a && self.ins_code.get(i) < self.ins_code.get(i + 1)
    }

    /// A copy of residues `start .. start + len` as a stand-alone protein.
    ///
    /// Every per-residue array is sliced, including the author numbering
    /// and the temperature-factor column, so `auth_residue(0)` of the slice
    /// equals `auth_residue(start)` of the parent and chain labels still
    /// resolve. Coordinates are copied as they are, not recentred.
    ///
    /// The salvage stage analyses each candidate segment on such a slice.
    /// It used to build a full-length mask instead and rerun every stage on
    /// the whole protein, so the cost per candidate was O(N²) in the size of
    /// the *input* rather than of the segment: 135 s on the 80S ribosome.
    pub fn slice(&self, start: usize, len: usize) -> Protein {
        let end = start.saturating_add(len).min(self.n_res);
        let start = start.min(end);
        let take = |v: &Vec<f32>| -> Vec<f32> {
            if v.len() == self.n_res {
                v[start..end].to_vec()
            } else {
                Vec::new()
            }
        };
        let take_u8 = |v: &Vec<u8>| -> Vec<u8> {
            if v.len() == self.n_res {
                v[start..end].to_vec()
            } else {
                Vec::new()
            }
        };
        Protein {
            n_res: end - start,
            ca_x: take(&self.ca_x),
            ca_y: take(&self.ca_y),
            ca_z: take(&self.ca_z),
            n_x: take(&self.n_x),
            n_y: take(&self.n_y),
            n_z: take(&self.n_z),
            c_x: take(&self.c_x),
            c_y: take(&self.c_y),
            c_z: take(&self.c_z),
            o_x: take(&self.o_x),
            o_y: take(&self.o_y),
            o_z: take(&self.o_z),
            cb_x: take(&self.cb_x),
            cb_y: take(&self.cb_y),
            cb_z: take(&self.cb_z),
            aa: take_u8(&self.aa),
            chain_id: take_u8(&self.chain_id),
            chain_labels: self.chain_labels.clone(),
            label_chains: self.label_chains.clone(),
            label_seq: self.label_seq.get(start..end).unwrap_or_default().to_vec(),
            center_offset: self.center_offset,
            res_seq: if self.res_seq.len() == self.n_res {
                self.res_seq[start..end].to_vec()
            } else {
                Vec::new()
            },
            ins_code: take_u8(&self.ins_code),
            b_factor: take(&self.b_factor),
            plddt: self.plddt.as_ref().map(|p| take(p)),
        }
    }

    /// The invariant every stage relies on: each per-residue vector has
    /// exactly `n_res` entries, and chain ids point into `chain_labels`
    /// when labels exist. Readers call this before handing a protein to
    /// the pipeline, so a malformed file becomes an error for that input
    /// instead of an index panic in some later stage.
    pub fn check_invariants(&self) -> anyhow::Result<()> {
        let n = self.n_res;
        let coords: [(&str, &[f32]); 15] = [
            ("ca_x", &self.ca_x),
            ("ca_y", &self.ca_y),
            ("ca_z", &self.ca_z),
            ("n_x", &self.n_x),
            ("n_y", &self.n_y),
            ("n_z", &self.n_z),
            ("c_x", &self.c_x),
            ("c_y", &self.c_y),
            ("c_z", &self.c_z),
            ("o_x", &self.o_x),
            ("o_y", &self.o_y),
            ("o_z", &self.o_z),
            ("cb_x", &self.cb_x),
            ("cb_y", &self.cb_y),
            ("cb_z", &self.cb_z),
        ];
        for (name, v) in coords {
            if v.len() != n {
                anyhow::bail!(
                    "protein invariant: {name} has {} entries for {n} residues",
                    v.len()
                );
            }
        }
        let per_res: [(&str, usize); 5] = [
            ("aa", self.aa.len()),
            ("chain_id", self.chain_id.len()),
            ("res_seq", self.res_seq.len()),
            ("ins_code", self.ins_code.len()),
            ("b_factor", self.b_factor.len()),
        ];
        for (name, len) in per_res {
            if len != n {
                anyhow::bail!("protein invariant: {name} has {len} entries for {n} residues");
            }
        }
        if !self.label_seq.is_empty() && self.label_seq.len() != n {
            anyhow::bail!(
                "protein invariant: label_seq has {} entries for {n} residues",
                self.label_seq.len()
            );
        }
        if !self.label_chains.is_empty() && self.label_chains.len() != self.chain_labels.len() {
            anyhow::bail!("protein invariant: author and label chain tables differ in length");
        }
        if let Some(p) = &self.plddt
            && p.len() != n
        {
            anyhow::bail!(
                "protein invariant: plddt has {} entries for {n} residues",
                p.len()
            );
        }
        if !self.chain_labels.is_empty()
            && let Some(&bad) = self
                .chain_id
                .iter()
                .find(|&&c| c as usize >= self.chain_labels.len())
        {
            anyhow::bail!(
                "protein invariant: chain id {bad} has no label ({} labels)",
                self.chain_labels.len()
            );
        }
        Ok(())
    }

    /// Render a chain id to a human-readable label via bijective base-26:
    /// 0→"A", 25→"Z", 26→"AA", 27→"AB", … 255→"IV".
    ///
    /// This is the *synthetic* label, used only when the input carried no
    /// chain labels of its own. Prefer [`Protein::auth_chain`].
    pub fn chain_label(id: u8) -> String {
        let mut n = id as u32 + 1;
        let mut buf = Vec::with_capacity(2);
        while n > 0 {
            n -= 1;
            buf.push(b'A' + (n % 26) as u8);
            n /= 26;
        }
        buf.reverse();
        String::from_utf8(buf).expect("base-26 digits are ASCII letters")
    }

    /// Populate the virtual `cb_*` arrays from N, CA and C.
    ///
    /// Uses the ideal-geometry construction shared by trRosetta, AlphaFold's
    /// data pipeline and ProteinMPNN:
    ///
    /// ```text
    /// b  = CA − N
    /// c  = C  − CA
    /// a  = b × c
    /// CB = CA − 0.58273431·a + 0.56802827·b − 0.54067466·c
    /// ```
    ///
    /// The coefficients encode the L-amino-acid tetrahedral geometry
    /// (∠N–CA–CB ≈ 110.5°, CA–CB ≈ 1.53 Å). The cross-product term is what
    /// puts CB on the correct side of the N–CA–C plane: flipping its sign
    /// yields the D-enantiomer, which is why the sign is pinned by a test
    /// against real CB atoms rather than left to inspection.
    ///
    /// Checked on the 117 non-glycine residues of 1AKI, which carry real CB
    /// atoms: RMSD 0.178 Å to the deposited coordinates, mean ∠N–CA–CB 110.1°. The previous
    /// bisector construction with hand-derived constants placed CB at
    /// ∠N–CA–CB ≈ 100° and an RMSD of 0.59 Å — a systematic error of the same
    /// order as the CB–CB clash thresholds that consume this atom.
    ///
    /// Glycine residues (aa == 5) get NaN. Residues missing any backbone
    /// atom also get NaN.
    pub fn populate_cb(&mut self) {
        let n = self.n_res;
        self.cb_x = vec![f32::NAN; n];
        self.cb_y = vec![f32::NAN; n];
        self.cb_z = vec![f32::NAN; n];
        for i in 0..n {
            if self.aa[i] == 5 {
                continue;
            }
            let nx = self.n_x[i];
            let cx = self.c_x[i];
            let ax = self.ca_x[i];
            if nx.is_nan() || cx.is_nan() || ax.is_nan() {
                continue;
            }
            let ny = self.n_y[i];
            let nz = self.n_z[i];
            let cy = self.c_y[i];
            let cz = self.c_z[i];
            let ay = self.ca_y[i];
            let az = self.ca_z[i];

            let cb = virtual_cb([nx, ny, nz], [ax, ay, az], [cx, cy, cz]);
            self.cb_x[i] = cb[0];
            self.cb_y[i] = cb[1];
            self.cb_z[i] = cb[2];
        }
    }
}

/// Coefficients of the ideal-geometry CB construction (trRosetta / AlphaFold
/// / ProteinMPNN convention), applied to `a = b × c`, `b = CA − N`,
/// `c = C − CA`.
pub const CB_COEF_CROSS: f32 = -0.58273431;
pub const CB_COEF_B: f32 = 0.56802827;
pub const CB_COEF_C: f32 = -0.54067466;

/// Virtual CB position for one residue from its N, CA and C coordinates.
/// See [`Protein::populate_cb`] for the construction and its validation.
#[inline]
pub fn virtual_cb(n: [f32; 3], ca: [f32; 3], c: [f32; 3]) -> [f32; 3] {
    let b = [ca[0] - n[0], ca[1] - n[1], ca[2] - n[2]];
    let cc = [c[0] - ca[0], c[1] - ca[1], c[2] - ca[2]];
    let a = cross(b, cc);
    [
        ca[0] + CB_COEF_CROSS * a[0] + CB_COEF_B * b[0] + CB_COEF_C * cc[0],
        ca[1] + CB_COEF_CROSS * a[1] + CB_COEF_B * b[1] + CB_COEF_C * cc[1],
        ca[2] + CB_COEF_CROSS * a[2] + CB_COEF_B * b[2] + CB_COEF_C * cc[2],
    ]
}

#[inline]
fn cross(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[cfg(test)]
#[path = "protein_tests.rs"]
mod tests;
