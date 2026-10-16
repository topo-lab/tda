//! The `getPersistentPairs` test hook (not part of the package API): the
//! glue's `rawSimplexList`, `closeSimplexList` and `diagramOfSimplexList`,
//! check for check and message for message.

use super::{field, payload, status, Failure, Out};
use std::collections::HashMap;
use tda_core::complex::{Complex, Monotonicity};
use tda_core::persistence::{persistence_diagram_auto, FlatComplex};

/// The result: `[dimension, birth, death] * m`, and per pair its birth then
/// its death simplex as ranges of `vertices` (`simplex_offsets`, `2m + 1`
/// entries; an essential class's death simplex is empty), ids ascending.
#[derive(Debug, Clone, PartialEq)]
pub struct SimplexPairs {
    /// `[dimension, birth, death] * m`.
    pub pairs: Vec<f64>,
    /// `2m + 1` offsets into `vertices`.
    pub simplex_offsets: Vec<u32>,
    /// The simplices' vertex ids.
    pub vertices: Vec<i32>,
}

/// `rustcore::SimplexList` of the glue: CSR arrays of the closed list.
#[derive(Default)]
struct SimplexList {
    vertices: Vec<i32>,
    offsets: Vec<u32>,
    values: Vec<f64>,
}

impl SimplexList {
    fn add(&mut self, face: &[i32], value: f64) -> Out<()> {
        self.vertices.extend_from_slice(face);
        if self.vertices.len() >= u32::MAX as usize {
            return Err(Failure::error(
                "the complex has more than 2^32 - 1 vertex entries",
            ));
        }
        self.offsets.push(self.vertices.len() as u32);
        self.values.push(value);
        Ok(())
    }
}

/// `closeSimplexList`: every listed simplex brings all its faces, each face
/// valued at the smallest value of the listed simplices containing it (the
/// first listing's bits on a tie); repeated ids count once, an empty simplex
/// is ignored.
fn close(vertices: &[i32], offsets: &[u32], filtrations: &[f64]) -> Out<SimplexList> {
    let mut out = SimplexList {
        offsets: vec![0],
        ..SimplexList::default()
    };
    let mut index: HashMap<Vec<i32>, usize> = HashMap::new();
    let mut face = Vec::new();
    for (i, &value) in filtrations.iter().enumerate() {
        let mut ids = vertices[offsets[i] as usize..offsets[i + 1] as usize].to_vec();
        ids.sort_unstable();
        ids.dedup();
        if ids.is_empty() {
            continue;
        }
        if value.is_nan() {
            return Err(Failure::range(format!("the value of simplex {i} is NaN")));
        }
        if ids.len() > 24 {
            let n = ids.len();
            return Err(Failure::range(format!(
                "simplex {i} has {n} vertices; its 2^{n} - 1 faces are too many to list"
            )));
        }
        for mask in 1u32..(1u32 << ids.len()) {
            face.clear();
            face.extend(
                ids.iter()
                    .enumerate()
                    .filter(|(j, _)| mask & (1 << j) != 0)
                    .map(|(_, &v)| v),
            );
            match index.get(&face) {
                None => {
                    index.insert(face.clone(), out.values.len());
                    out.add(&face, value)?;
                }
                Some(&at) => {
                    if value < out.values[at] {
                        out.values[at] = value;
                    }
                }
            }
        }
    }
    Ok(out)
}

/// `getPersistentPairs(vertices, offsets, filtrations, coeff_field)`.
pub fn persistent_pairs(
    vertices: &[i32],
    offsets: &[u32],
    filtrations: &[f64],
    coeff_field: i32,
) -> Out<SimplexPairs> {
    if offsets.len() != filtrations.len() + 1 {
        return Err(Failure::range(
            "getPersistentPairs: offsets must have one entry more than filtrations",
        ));
    }
    let rising = offsets[0] == 0
        && offsets[offsets.len() - 1] as usize == vertices.len()
        && offsets.windows(2).all(|w| w[0] <= w[1]);
    if !rising {
        return Err(Failure::range(
            "getPersistentPairs: offsets must rise from 0 to the number of vertex ids",
        ));
    }
    let mut out = SimplexPairs {
        pairs: Vec::new(),
        simplex_offsets: vec![0],
        vertices: Vec::new(),
    };
    if filtrations.is_empty() {
        return Ok(out);
    }
    let list = close(vertices, offsets, filtrations)?;
    field(coeff_field)?;
    if list.values.is_empty() {
        return Ok(out);
    }
    let mut c = Complex::from_flat_with(
        &list.vertices,
        &list.offsets,
        &list.values,
        Monotonicity::Require,
    )
    .map_err(status)?;
    c.prepare(true, true).map_err(status)?;
    let dg = {
        let view = FlatComplex::from_complex(&mut c).map_err(status)?;
        persistence_diagram_auto(&view, coeff_field).map_err(payload)?
    };
    let (ids, starts) = (c.vertices(), c.offsets());
    let mut add = |k: Option<u32>| {
        if let Some(k) = k {
            let at = out.vertices.len();
            let k = k as usize;
            out.vertices
                .extend_from_slice(&ids[starts[k] as usize..starts[k + 1] as usize]);
            out.vertices[at..].sort_unstable();
        }
        out.simplex_offsets.push(out.vertices.len() as u32);
    };
    let mut pairs = Vec::with_capacity(3 * dg.len());
    for p in dg.pairs() {
        pairs.extend_from_slice(&[f64::from(p.dimension), p.birth, p.death]);
        add(Some(p.birth_cell));
        add(p.death_cell);
    }
    out.pairs = pairs;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_listed_triangle_brings_its_faces() {
        let r = persistent_pairs(&[0, 1, 2], &[0, 3], &[1.0], 2).unwrap();
        // Three vertices born at 1, two edges kill two of them; the
        // triangle kills the loop the third edge makes, at length zero
        // (left out).
        assert_eq!(r.pairs, vec![0.0, 1.0, f64::INFINITY]);
        assert_eq!(r.simplex_offsets.len(), 3);
        assert_eq!(r.vertices, vec![0]);
    }

    #[test]
    fn refusals_keep_the_glue_s_texts() {
        let e = persistent_pairs(&[0, 1, 2], &[0, 3], &[f64::NAN], 2).unwrap_err();
        assert_eq!(e, Failure::range("the value of simplex 0 is NaN"));
        let e = persistent_pairs(&[0, 1, 2], &[0, 3], &[1.0], 4).unwrap_err();
        assert_eq!(
            e,
            Failure::range("coefficient field must be a prime, got 4")
        );
        // Empty input: no field check, as the glue.
        assert!(persistent_pairs(&[], &[0], &[], 4)
            .unwrap()
            .pairs
            .is_empty());
        let e = persistent_pairs(&[0, 1, 2], &[0, 2], &[1.0], 2).unwrap_err();
        assert!(e.range && e.message.contains("rise from 0"));
    }
}
