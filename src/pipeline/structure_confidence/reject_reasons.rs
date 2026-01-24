use crate::core::Protein;
use crate::pipeline::structure_confidence::StructureConfidenceReport;

pub struct DerivedReject {
    pub codes: Vec<String>,
    pub summary: Option<String>,
}

pub fn derive_reject_reasons(
    protein: &Protein,
    mask: &[u8],
    plddt: Option<&[f32]>,
    report: &StructureConfidenceReport,
) -> DerivedReject {
    let mut codes = Vec::new();
    let mut summary = None;

    if let Some(plddt_report) = report.plddt.as_ref() {
        if let Some(code) = plddt_report.reject_code.as_deref() {
            match code {
                "confidence:core_low" => {
                    codes.push("reject:unstable_core".to_string());
                    summary = Some("Low-confidence core residues (unstable core).".to_string());
                }
                "confidence:mean_low" => {
                    codes.push("reject:global_low_confidence".to_string());
                    summary = Some("Overall confidence is low.".to_string());
                }
                "confidence:too_many_low_regions" => {
                    if tail_low_confidence(protein, mask, plddt) {
                        codes.push("reject:flexible_tail".to_string());
                        summary =
                            Some("Low-confidence signal concentrated at termini.".to_string());
                    } else {
                        codes.push("reject:global_low_confidence".to_string());
                        summary =
                            Some("Many low-confidence regions across the structure.".to_string());
                    }
                }
                _ => {}
            }
        }
    }

    if let Some(pae_report) = report.pae.as_ref() {
        if let Some(code) = pae_report.reject_code.as_deref() {
            if code == "pae:interface_uncertain" {
                codes.push("reject:uncertain_interface".to_string());
                if summary.is_none() {
                    summary =
                        Some("Uncertain inter-chain geometry (high interface PAE).".to_string());
                }
            } else if code == "pae:global_uncertain" && summary.is_none() {
                codes.push("reject:global_low_confidence".to_string());
                summary = Some("Global confidence is low or inconsistent.".to_string());
            }
        }
    }

    if let Some(corr) = report.correlation.as_ref() {
        if let Some(code) = corr.reject_code.as_deref() {
            if code == "confidence_geometry:aligned_failures" {
                codes.push("reject:aligned_failures".to_string());
                if summary.is_none() {
                    summary =
                        Some("Geometry anomalies align with low-confidence regions.".to_string());
                }
            }
        }
    }

    codes.sort();
    codes.dedup();

    DerivedReject { codes, summary }
}

fn tail_low_confidence(protein: &Protein, mask: &[u8], plddt: Option<&[f32]>) -> bool {
    let plddt = match plddt {
        Some(v) => v,
        None => return false,
    };
    let n = protein.n_res;
    if n < 20 {
        return false;
    }
    let window = (n as f32 * 0.1).ceil() as usize;
    let head_range = 0..window;
    let tail_range = (n - window)..n;

    let (head_low, head_total) = low_fraction_range(plddt, mask, head_range);
    let (tail_low, tail_total) = low_fraction_range(plddt, mask, tail_range);
    let (mid_low, mid_total) = low_fraction_range(plddt, mask, window..(n - window));

    let head_frac = if head_total == 0 {
        0.0
    } else {
        head_low as f32 / head_total as f32
    };
    let tail_frac = if tail_total == 0 {
        0.0
    } else {
        tail_low as f32 / tail_total as f32
    };
    let mid_frac = if mid_total == 0 {
        0.0
    } else {
        mid_low as f32 / mid_total as f32
    };

    (head_frac > 0.5 || tail_frac > 0.5) && mid_frac < 0.3
}

fn low_fraction_range(plddt: &[f32], mask: &[u8], range: std::ops::Range<usize>) -> (usize, usize) {
    let mut low = 0usize;
    let mut total = 0usize;
    for i in range {
        if i >= plddt.len() || mask.get(i).copied().unwrap_or(1) != 0 {
            continue;
        }
        let v = plddt[i];
        if v.is_nan() {
            continue;
        }
        total += 1;
        if v < 50.0 {
            low += 1;
        }
    }
    (low, total)
}
