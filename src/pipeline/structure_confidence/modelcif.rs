use std::collections::HashMap;
use std::path::Path;

use anyhow::{Context, Result, ensure};

use crate::core::{Protein, cif_tables::visit_category};
use crate::pipeline::structure_confidence::PAE;

pub(crate) fn read_modelcif(
    path: &Path,
    protein: &Protein,
    model: i32,
) -> Result<(Option<Vec<f32>>, Option<PAE>)> {
    let document = crate::core::input::read_source_text(path)?;
    let mut local = None;
    let mut pairwise = None;
    visit_category(&document, "_ma_qa_metric.", |columns, row| {
        let get = |name| field(columns, row, name);
        let kind = get("_ma_qa_metric.type")?;
        let mode = get("_ma_qa_metric.mode")?;
        let destination = if kind.to_ascii_lowercase().starts_with("plddt") && mode == "local" {
            &mut local
        } else if kind.eq_ignore_ascii_case("PAE") && mode == "local-pairwise" {
            &mut pairwise
        } else {
            return Ok(());
        };
        ensure!(
            destination.is_none(),
            "ambiguous ModelCIF metric of type {kind}"
        );
        *destination = Some(get("_ma_qa_metric.id")?);
        Ok(())
    })?;
    ensure!(
        local.is_some() || pairwise.is_some(),
        "no local pLDDT or residue-pair PAE metric in ModelCIF"
    );

    let ixs = label_indices(protein)?;
    let plddt = if let Some(id) = local {
        let mut values = vec![f32::NAN; protein.n_res];
        visit_category(&document, "_ma_qa_metric_local.", |columns, row| {
            let get = |name| field(columns, row, name);
            if get("_ma_qa_metric_local.metric_id")? != id
                || get("_ma_qa_metric_local.model_id")?.parse::<i32>()? != model
            {
                return Ok(());
            }
            let key = (
                get("_ma_qa_metric_local.label_asym_id")?,
                get("_ma_qa_metric_local.label_seq_id")?.parse()?,
            );
            if let Some(&i) = ixs.get(&key) {
                let value = get("_ma_qa_metric_local.metric_value")?.parse()?;
                ensure!(
                    (0.0..=100.0).contains(&value) && values[i].is_nan(),
                    "invalid or duplicate ModelCIF pLDDT for {key:?}"
                );
                values[i] = value;
            }
            Ok(())
        })?;
        ensure!(
            values.iter().any(|v| v.is_finite()),
            "no ModelCIF pLDDT entries matched model {model}"
        );
        Some(values)
    } else {
        None
    };
    let pae = if let Some(id) = pairwise {
        let n = protein.n_res;
        let mut values = vec![f32::NAN; n.checked_mul(n).context("ModelCIF PAE size overflow")?];
        visit_category(
            &document,
            "_ma_qa_metric_local_pairwise.",
            |columns, row| {
                let get = |name| field(columns, row, name);
                if get("_ma_qa_metric_local_pairwise.metric_id")? != id
                    || get("_ma_qa_metric_local_pairwise.model_id")?.parse::<i32>()? != model
                {
                    return Ok(());
                }
                let first = (
                    get("_ma_qa_metric_local_pairwise.label_asym_id_1")?,
                    get("_ma_qa_metric_local_pairwise.label_seq_id_1")?.parse()?,
                );
                let second = (
                    get("_ma_qa_metric_local_pairwise.label_asym_id_2")?,
                    get("_ma_qa_metric_local_pairwise.label_seq_id_2")?.parse()?,
                );
                if let (Some(&i), Some(&j)) = (ixs.get(&first), ixs.get(&second)) {
                    let value: f32 = get("_ma_qa_metric_local_pairwise.metric_value")?.parse()?;
                    let slot = &mut values[i * n + j];
                    ensure!(
                        value.is_finite() && value >= 0.0 && slot.is_nan(),
                        "invalid or duplicate ModelCIF PAE for {first:?} and {second:?}"
                    );
                    *slot = value;
                }
                Ok(())
            },
        )?;
        ensure!(
            values.iter().all(|v| v.is_finite()),
            "incomplete ModelCIF PAE for model {model}"
        );
        Some(PAE { n, values })
    } else {
        None
    };
    Ok((plddt, pae))
}

pub(super) fn field<'a>(columns: &[&str], row: &[&'a str], name: &str) -> Result<&'a str> {
    columns
        .iter()
        .position(|&column| column.eq_ignore_ascii_case(name))
        .map(|i| row[i])
        .with_context(|| format!("missing {name}"))
}

pub(super) fn label_indices(protein: &Protein) -> Result<HashMap<(&str, i32), usize>> {
    let mut indices = HashMap::with_capacity(protein.n_res);
    for i in 0..protein.n_res {
        let key = protein
            .label_chain(i)
            .zip(protein.label_seq(i))
            .with_context(|| format!("missing mmCIF label IDs for {}", protein.residue_label(i)))?;
        ensure!(
            indices.insert(key, i).is_none(),
            "duplicate mmCIF residue label {key:?}"
        );
    }
    Ok(indices)
}
