use std::collections::HashMap;
use std::path::Path;

use anyhow::{Context, Result, bail, ensure};
use serde::{
    Deserialize, Deserializer,
    de::{DeserializeSeed, Error, SeqAccess, Visitor},
};
use serde_json::{Value, value::RawValue};

use super::modelcif::{field, label_indices};
use crate::core::{Protein, cif_tables::visit_category};
use crate::pipeline::structure_confidence::PAE;

pub(crate) fn read_plddt(
    path: &Path,
    protein: &Protein,
    input: &Path,
    model: i32,
) -> Result<Vec<f32>> {
    let mut json = read_json(path)?;
    let values: Vec<f32> = if json.is_array() {
        serde_json::from_value(json).context("pLDDT must be a numeric vector")?
    } else if let Some((_, value)) = take_field(
        &mut json,
        &["plddt", "confidence", "predicted_lddt", "per_residue_plddt"],
    ) {
        serde_json::from_value(value).context("pLDDT must be a numeric vector")?
    } else if let Some((_, value)) = take_field(&mut json, &["atom_plddts"]) {
        let scores: Vec<f32> =
            serde_json::from_value(value).context("atom_plddts must be numeric")?;
        let chains = json
            .get("atom_chain_ids")
            .and_then(Value::as_array)
            .context("AlphaFold 3 pLDDT requires atom_chain_ids")?;
        project_atom_scores(input, model, protein, &scores, chains)?
    } else {
        bail!("unsupported pLDDT JSON; expected a per-residue or AlphaFold 3 pLDDT field");
    };
    ensure!(
        values.len() == protein.n_res,
        "pLDDT length {} does not match {} retained residues",
        values.len(),
        protein.n_res
    );
    ensure!(
        values.iter().all(|&x| (0.0..=100.0).contains(&x)),
        "pLDDT must be finite and within 0–100"
    );
    Ok(values)
}

fn project_atom_scores(
    input: &Path,
    model: i32,
    protein: &Protein,
    scores: &[f32],
    chains: &[Value],
) -> Result<Vec<f32>> {
    ensure!(
        scores.len() == chains.len(),
        "AlphaFold 3 atom arrays have different lengths"
    );
    ensure!(
        scores.iter().all(|&x| (0.0..=100.0).contains(&x)),
        "invalid AlphaFold 3 atom pLDDT"
    );
    let document = crate::core::input::read_source_text(input)
        .with_context(|| format!("read AlphaFold 3 coordinates {}", input.display()))?;
    let indices = label_indices(protein)?;
    let mut values = vec![f32::NAN; protein.n_res];
    let mut atom = 0;
    visit_category(&document, "_atom_site.", |columns, row| {
        let get = |name| field(columns, row, name);
        let atom_model = get("_atom_site.pdbx_PDB_model_num").map_or(Ok(1), str::parse)?;
        if atom_model != model {
            return Ok(());
        }
        let label = get("_atom_site.label_asym_id")?;
        let author = get("_atom_site.auth_asym_id").unwrap_or(label);
        let chain = chains
            .get(atom)
            .and_then(Value::as_str)
            .with_context(|| format!("missing AlphaFold 3 atom chain ID at index {atom}"))?;
        ensure!(
            chain == label || chain == author,
            "AlphaFold 3 atom order disagrees with input at index {atom}"
        );
        let score = scores[atom];
        if let Some(b) = get("_atom_site.B_iso_or_equiv")
            .ok()
            .and_then(|v| v.parse::<f32>().ok())
        {
            ensure!(
                (b - score).abs() <= 0.051,
                "AlphaFold 3 atom pLDDT disagrees with the model at index {atom}"
            );
        }
        atom += 1;
        if get("_atom_site.label_atom_id")? == "CA"
            && let Ok(seq) = get("_atom_site.label_seq_id")?.parse::<i32>()
            && let Some(&i) = indices.get(&(label, seq))
        {
            ensure!(
                values[i].is_nan(),
                "multiple Cα atoms for AlphaFold 3 residue {label}:{seq}"
            );
            values[i] = score;
        }
        Ok(())
    })?;
    ensure!(
        atom == chains.len(),
        "AlphaFold 3 coordinates contain {atom} atoms for {} confidence values",
        chains.len()
    );
    ensure!(
        values.iter().all(|v| v.is_finite()),
        "AlphaFold 3 atom data do not cover all retained Cα atoms"
    );
    Ok(values)
}

pub(crate) fn read_pae(path: &Path, protein: &Protein) -> Result<PAE> {
    let start = crate::core::stats::enabled().then(std::time::Instant::now);
    let document = crate::core::input::read_source_text(path)?;
    let text = document.trim_start();
    let (matrix, projection) = match text.strip_prefix('[') {
        Some(inner) if inner.trim_start().starts_with('{') => {
            let [wrapper]: [PaeEnvelope<'_>; 1] = serde_json::from_str(text)?;
            wrapper.matrix(protein)?
        }
        Some(_) => (text, None),
        None => serde_json::from_str::<PaeEnvelope<'_>>(text)?.matrix(protein)?,
    };

    let mut lookup = Vec::new();
    let source_size = if let Some((size, indices)) = projection {
        lookup.resize(size, None);
        for (retained, source) in indices.into_iter().enumerate() {
            lookup[source] = Some(retained);
        }
        size
    } else {
        protein.n_res
    };
    let mut decoder = serde_json::Deserializer::from_str(matrix);
    let pae = PaeMatrix {
        source_size,
        retained_size: protein.n_res,
        projection: (!lookup.is_empty()).then_some(lookup.as_slice()),
    }
    .deserialize(&mut decoder)?;
    decoder.end()?;
    if let Some(start) = start {
        eprintln!(
            "pae_import: {:.3} ms ({source_size} source positions, {} retained)",
            start.elapsed().as_secs_f64() * 1000.0,
            pae.n
        );
    }
    Ok(pae)
}

type TokenProjection = (usize, Vec<usize>);

#[derive(Deserialize)]
struct PaeEnvelope<'a> {
    #[serde(borrow)]
    pae: Option<&'a RawValue>,
    #[serde(borrow)]
    predicted_aligned_error: Option<&'a RawValue>,
    token_chain_ids: Option<Value>,
    token_res_ids: Option<Value>,
}

impl<'a> PaeEnvelope<'a> {
    fn matrix(self, protein: &Protein) -> Result<(&'a str, Option<TokenProjection>)> {
        let raw = self
            .pae
            .or(self.predicted_aligned_error)
            .context("unsupported PAE JSON; expected pae or predicted_aligned_error")?;
        let projection = match (self.token_chain_ids, self.token_res_ids) {
            (Some(chains), Some(sequences)) => {
                Some(token_projection(&chains, &sequences, protein)?)
            }
            (None, None) => None,
            _ => bail!("PAE token mapping requires both token_chain_ids and token_res_ids"),
        };
        Ok((raw.get(), projection))
    }
}

/// Decode one source row at a time, retaining only the requested matrix.
struct PaeMatrix<'a> {
    source_size: usize,
    retained_size: usize,
    projection: Option<&'a [Option<usize>]>,
}

impl<'de> DeserializeSeed<'de> for PaeMatrix<'_> {
    type Value = PAE;

    fn deserialize<D: Deserializer<'de>>(self, decoder: D) -> Result<PAE, D::Error> {
        decoder.deserialize_seq(self)
    }
}

impl<'de> Visitor<'de> for PaeMatrix<'_> {
    type Value = PAE;

    fn expecting(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            formatter,
            "a square {} by {} PAE matrix",
            self.source_size, self.source_size
        )
    }

    fn visit_seq<S: SeqAccess<'de>>(self, mut rows: S) -> Result<PAE, S::Error> {
        let n = self.retained_size;
        let capacity = n
            .checked_mul(n)
            .ok_or_else(|| S::Error::custom("PAE size overflow"))?;
        let mut values = Vec::new();
        if self.projection.is_some() {
            values
                .try_reserve_exact(capacity)
                .map_err(S::Error::custom)?;
            values.resize(capacity, 0.0);
        }

        let mut i = 0;
        while let Some(row) = rows.next_element::<Vec<f32>>()? {
            if i >= self.source_size || row.len() != self.source_size {
                return Err(S::Error::custom(format!(
                    "PAE expected {} rows and columns",
                    self.source_size
                )));
            }
            if !row.iter().all(|&value| value.is_finite() && value >= 0.0) {
                return Err(S::Error::custom(
                    "PAE must contain finite nonnegative values",
                ));
            }
            if let Some(projection) = self.projection {
                if let Some(target) = projection[i] {
                    for (&column, value) in projection.iter().zip(row) {
                        if let Some(column) = column {
                            values[target * n + column] = value;
                        }
                    }
                }
            } else {
                values.try_reserve(row.len()).map_err(S::Error::custom)?;
                values.extend(row);
            }
            i += 1;
        }
        if i == 0 || i != self.source_size {
            return Err(S::Error::custom(format!(
                "PAE expected {} rows, got {i}",
                self.source_size
            )));
        }
        Ok(PAE { n, values })
    }
}

fn token_projection(
    chains: &Value,
    sequences: &Value,
    protein: &Protein,
) -> Result<(usize, Vec<usize>)> {
    let chains = chains
        .as_array()
        .context("token_chain_ids must be an array")?;
    let sequences = sequences
        .as_array()
        .context("token_res_ids must be an array")?;
    ensure!(
        chains.len() == sequences.len(),
        "PAE token ID arrays have different lengths"
    );

    let mut tokens: HashMap<(&str, i32), Option<usize>> = HashMap::with_capacity(chains.len());
    for (index, (chain, sequence)) in chains.iter().zip(sequences).enumerate() {
        let chain = chain.as_str().context("invalid PAE token chain ID")?;
        let sequence = sequence
            .as_i64()
            .and_then(|s| i32::try_from(s).ok())
            .context("invalid PAE token residue ID")?;
        tokens
            .entry((chain, sequence))
            .and_modify(|previous| *previous = None)
            .or_insert(Some(index));
    }

    let mut used = std::collections::HashSet::with_capacity(protein.n_res);
    let mut indices = Vec::with_capacity(protein.n_res);
    for i in 0..protein.n_res {
        let author = protein.auth_chain(i);
        let by_author = tokens.get(&(author.as_str(), protein.auth_seq(i)));
        let by_label = protein
            .label_chain(i)
            .zip(protein.label_seq(i))
            .and_then(|key| tokens.get(&key));
        let match_token = match (by_label, by_author) {
            (Some(label), Some(author)) if label != author => bail!(
                "ambiguous PAE token namespace for {}",
                protein.residue_label(i)
            ),
            (a, b) => a.or(b).copied().flatten(),
        };
        let index = match_token
            .with_context(|| format!("no unique PAE token for {}", protein.residue_label(i)))?;
        ensure!(
            used.insert(index),
            "PAE token {index} maps to multiple residues"
        );
        indices.push(index);
    }
    Ok((chains.len(), indices))
}

fn read_json(path: &Path) -> Result<Value> {
    let reader = crate::core::input::open_source(path)?;
    serde_json::from_reader(reader).with_context(|| format!("read JSON {}", path.display()))
}

fn take_field(json: &mut Value, keys: &[&'static str]) -> Option<(&'static str, Value)> {
    let object = json.as_object_mut()?;
    keys.iter()
        .find_map(|&key| object.remove(key).map(|value| (key, value)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn projected_matrix_keeps_direction_and_checks_discarded_rows() {
        let parse = |json: &str| {
            PaeMatrix {
                source_size: 3,
                retained_size: 2,
                projection: Some(&[Some(1), None, Some(0)]),
            }
            .deserialize(&mut serde_json::Deserializer::from_str(json))
        };
        let projected = parse("[[0,1,2],[3,4,5],[6,7,8]]").unwrap();
        assert_eq!(projected.values, [8.0, 6.0, 2.0, 0.0]);
        assert!(parse("[[0,1,2],[3,-4,5],[6,7,8]]").is_err());
        assert!(parse("[[0,1,2],[3,4],[6,7,8]]").is_err());
    }
}
