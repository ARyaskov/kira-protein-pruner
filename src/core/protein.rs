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
    /// Virtual CB pseudo-atom (Engh & Huber). NaN if any of N/CA/C is missing
    /// or for glycine. Populated by `Protein::populate_cb()` after parsing.
    pub cb_x: Vec<f32>,
    pub cb_y: Vec<f32>,
    pub cb_z: Vec<f32>,
    pub aa: Vec<u8>,
    /// Flat 0..=255 chain index. Use `chain_label()` to render to a human
    /// label like `"A"`, `"AB"`, etc. — chains are NOT ASCII-encoded so
    /// large assemblies (4V6X with 192 chains, viral capsids, ribosomes…)
    /// do not alias as they did with the old `(idx % 26)` scheme.
    pub chain_id: Vec<u8>,
    pub plddt: Vec<f32>,
}

impl Protein {
    pub fn new() -> Self {
        Self::default()
    }

    /// Render a chain id to a human-readable label via bijective base-26:
    /// 0→"A", 25→"Z", 26→"AA", 27→"AB", … 255→"IV".
    /// Use this whenever a chain id is exposed to users (JSON reports,
    /// log messages, PDB output).
    pub fn chain_label(id: u8) -> String {
        let mut n = id as u32 + 1;
        let mut buf = Vec::with_capacity(2);
        while n > 0 {
            n -= 1;
            buf.push(b'A' + (n % 26) as u8);
            n /= 26;
        }
        buf.reverse();
        // SAFETY: bytes are guaranteed ASCII uppercase letters.
        unsafe { String::from_utf8_unchecked(buf) }
    }

    /// Populate the virtual `cb_*` arrays from N/CA/C using the Engh & Huber
    /// geometry (CA–CB = 1.521 Å, ∠N–CA–CB = 110.5°, ∠C–CA–CB = 110.1°).
    /// Glycine residues (aa == 5) get NaN. Residues missing any backbone
    /// atom also get NaN.
    ///
    /// This single trick recovers ~50 % of the discriminative power of
    /// full side-chain analysis for downstream filters (CB-CB clashes,
    /// CB-based packing density, buried fraction) at near-zero cost.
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

            let v1 = [nx - ax, ny - ay, nz - az];
            let v2 = [cx - ax, cy - ay, cz - az];
            let bis = normalise([v1[0] + v2[0], v1[1] + v2[1], v1[2] + v2[2]]);
            let perp = normalise(cross(v1, v2));
            const CB_BOND: f32 = 1.521;
            const COS_BIS: f32 = -0.34020;
            const SIN_PERP: f32 = 0.94040;
            let dir = [
                COS_BIS * bis[0] + SIN_PERP * perp[0],
                COS_BIS * bis[1] + SIN_PERP * perp[1],
                COS_BIS * bis[2] + SIN_PERP * perp[2],
            ];
            self.cb_x[i] = ax + CB_BOND * dir[0];
            self.cb_y[i] = ay + CB_BOND * dir[1];
            self.cb_z[i] = az + CB_BOND * dir[2];
        }
    }
}

#[inline]
fn cross(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
fn normalise(v: [f32; 3]) -> [f32; 3] {
    let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    if n == 0.0 || !n.is_finite() {
        [0.0, 0.0, 0.0]
    } else {
        [v[0] / n, v[1] / n, v[2] / n]
    }
}

#[cfg(test)]
#[path = "protein_tests.rs"]
mod tests;
