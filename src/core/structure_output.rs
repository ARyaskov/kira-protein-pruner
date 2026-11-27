use std::io::Write;
use std::ops::Range;

use anyhow::{Result, bail};

use crate::core::Protein;
use crate::core::residues::three_letter;

/// Write backbone atoms for a contiguous range in the input coordinate frame.
pub fn write_mmcif_fragment(
    out: &mut impl Write,
    protein: &Protein,
    range: Range<usize>,
) -> Result<()> {
    protein.check_invariants()?;
    if range.is_empty() || range.end > protein.n_res {
        bail!("invalid mmCIF fragment range");
    }
    writeln!(
        out,
        "data_fragment\n#\nloop_\n\
         _atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n\
         _atom_site.label_atom_id\n_atom_site.label_alt_id\n_atom_site.label_comp_id\n\
         _atom_site.label_asym_id\n_atom_site.label_entity_id\n_atom_site.label_seq_id\n\
         _atom_site.pdbx_PDB_ins_code\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n\
         _atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n\
         _atom_site.auth_seq_id\n_atom_site.auth_comp_id\n_atom_site.auth_asym_id\n\
         _atom_site.auth_atom_id\n_atom_site.pdbx_PDB_model_num"
    )?;
    let mut serial = 0;
    for i in range {
        let auth_chain = protein.auth_chain(i);
        let chain_id = protein.chain_id[i];
        let fallback_label = Protein::chain_label(chain_id);
        let label_chain = cif_text(protein.label_chain(i).unwrap_or(&fallback_label))?;
        let auth_chain = cif_text(&auth_chain)?;
        let label_seq = protein.label_seq(i).unwrap_or(i32::try_from(i + 1)?);
        let auth_seq = protein.auth_seq(i);
        let ins = protein.ins_code_of(i).unwrap_or('?').to_string();
        let ins = if ins == "?" { ins } else { cif_text(&ins)? };
        let comp = three_letter(protein.aa[i]);
        let entity = usize::from(chain_id) + 1;
        let temperature = protein.b_factor[i];
        let temperature = if temperature.is_finite() {
            format!("{temperature:.3}")
        } else {
            "?".to_owned()
        };
        for (atom, centered) in [
            ("N", [protein.n_x[i], protein.n_y[i], protein.n_z[i]]),
            ("CA", [protein.ca_x[i], protein.ca_y[i], protein.ca_z[i]]),
            ("C", [protein.c_x[i], protein.c_y[i], protein.c_z[i]]),
            ("O", [protein.o_x[i], protein.o_y[i], protein.o_z[i]]),
        ] {
            let [x, y, z] = protein.original_position(centered);
            if ![x, y, z].into_iter().all(f32::is_finite) {
                continue;
            }
            serial += 1;
            let element = &atom[..1];
            writeln!(
                out,
                "ATOM {serial} {element} {atom} . {comp} {label_chain} {entity} {label_seq} \
                 {ins} {x:.6} {y:.6} {z:.6} 1.00 {temperature} {auth_seq} {comp} \
                 {auth_chain} {atom} 1"
            )?;
        }
    }
    writeln!(out, "#")?;
    Ok(())
}

fn cif_text(value: &str) -> Result<String> {
    let lower = value.to_ascii_lowercase();
    if !value.is_empty()
        && !value.as_bytes()[0].is_ascii_whitespace()
        && !value.starts_with(['#', '_', ';', '$', '[', ']', '\'', '"'])
        && !matches!(value, "." | "?")
        && !matches!(lower.as_str(), "loop_" | "global_" | "stop_")
        && !lower.starts_with("data_")
        && !lower.starts_with("save_")
        && !value.bytes().any(|byte| byte.is_ascii_whitespace())
    {
        return Ok(value.to_owned());
    }
    if !value.contains(['\r', '\n']) {
        for quote in ['\'', '"'] {
            if !value.contains(quote) {
                return Ok(format!("{quote}{value}{quote}"));
            }
        }
    }
    bail!("cannot write mmCIF identifier {value:?}")
}
