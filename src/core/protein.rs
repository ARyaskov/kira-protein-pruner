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
    pub aa: Vec<u8>,
    pub chain_id: Vec<u8>,
    pub plddt: Vec<f32>,
}

impl Protein {
    pub fn new() -> Self {
        Self::default()
    }
}
