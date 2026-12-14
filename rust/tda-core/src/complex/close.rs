//! The closure of a list of simplices: every face of every listed simplex.

use crate::Error;
use std::collections::HashMap;

/// Simplices as CSR arrays: simplex `k` has the vertex ids
/// `vertices[offsets[k]..offsets[k + 1]]` and the value `values[k]`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SimplexList {
    /// Vertex ids, concatenated.
    pub vertices: Vec<i32>,
    /// `len + 1` offsets into `vertices`, starting at 0.
    pub offsets: Vec<u32>,
    /// One value per simplex.
    pub values: Vec<f64>,
}

impl SimplexList {
    /// Number of simplices.
    pub fn len(&self) -> usize {
        self.values.len()
    }

    /// Whether there is no simplex.
    pub fn is_empty(&self) -> bool {
        self.values.is_empty()
    }

    fn add(&mut self, face: &[i32], value: f64) -> Result<(), Error> {
        super::check_vertex_entries(self.vertices.len().saturating_add(face.len()))?;
        self.vertices.extend_from_slice(face);
        self.offsets.push(self.vertices.len() as u32);
        self.values.push(value);
        Ok(())
    }
}

/// `offsets` of a list of `count` simplices over `vertices`: `count + 1`
/// entries rising from 0 to `vertices.len()`.
pub(crate) fn check_list_offsets(
    vertices: &[i32],
    offsets: &[u32],
    count: usize,
) -> Result<(), Error> {
    if offsets.len() != count + 1 {
        return Err(Error::InvalidInput(
            "offsets must have one entry more than filtrations".into(),
        ));
    }
    let rising = offsets[0] == 0
        && offsets[offsets.len() - 1] as usize == vertices.len()
        && offsets.windows(2).all(|w| w[0] <= w[1]);
    if !rising {
        return Err(Error::InvalidInput(
            "offsets must rise from 0 to the number of vertex ids".into(),
        ));
    }
    Ok(())
}

/// The closure of the simplices `vertices[offsets[k]..offsets[k + 1]]`
/// valued `values[k]`: every listed simplex brings all its faces, each face
/// valued at the smallest value of the listed simplices containing it (the
/// first listing's bits on a tie). Repeated ids in a simplex count once; an
/// empty simplex is ignored. The faces come in the order they are first
/// met: the listed simplices in turn, the faces of each by the bits of a
/// counter over its increasing ids (ids increasing within a face). The
/// result is closed and monotone, as [`crate::complex::Complex::from_flat`]
/// requires.
///
/// # Errors
///
/// [`Error::InvalidInput`]: "offsets must have one entry more than
/// filtrations", "offsets must rise from 0 to the number of vertex ids",
/// "the value of simplex {k} is NaN", "simplex {k} has {n} vertices; its
/// 2^{n} - 1 faces are too many to list" (more than 24 distinct ids).
/// [`Error::TooLarge`]: "the complex has more than 2^32 - 1 vertex entries".
pub fn close_simplices(
    vertices: &[i32],
    offsets: &[u32],
    values: &[f64],
) -> Result<SimplexList, Error> {
    check_list_offsets(vertices, offsets, values.len())?;
    let mut out = SimplexList {
        offsets: vec![0],
        ..SimplexList::default()
    };
    append_faces(&mut out, vertices, offsets, values).map(|()| out)
}

// Append the closure of this batch. The public constructor starts with
// an empty list, and the index deduplicates within the batch.
fn append_faces(
    out: &mut SimplexList,
    vertices: &[i32],
    offsets: &[u32],
    values: &[f64],
) -> Result<(), Error> {
    let mut index: HashMap<Vec<i32>, usize> = HashMap::new();
    let mut face = Vec::new();
    for (i, &value) in values.iter().enumerate() {
        let mut ids = vertices[offsets[i] as usize..offsets[i + 1] as usize].to_vec();
        ids.sort_unstable();
        ids.dedup();
        if ids.is_empty() {
            continue;
        }
        if value.is_nan() {
            return Err(Error::InvalidInput(format!(
                "the value of simplex {i} is NaN"
            )));
        }
        if ids.len() > 24 {
            let n = ids.len();
            return Err(Error::InvalidInput(format!(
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
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn faces_take_the_smallest_value() {
        let l = close_simplices(&[0, 1, 1, 2, 2], &[0, 2, 4, 5], &[3.0, 1.0, 0.5]).unwrap();
        assert_eq!(l.vertices, vec![0, 1, 0, 1, 2, 1, 2]);
        assert_eq!(l.offsets, vec![0, 1, 2, 4, 5, 7]);
        assert_eq!(l.values, vec![3.0, 1.0, 3.0, 0.5, 1.0]);
        assert_eq!(
            close_simplices(&[0, 1], &[0, 2], &[f64::NAN]).unwrap_err(),
            Error::InvalidInput("the value of simplex 0 is NaN".into())
        );
        assert!(close_simplices(&[0, 1], &[0, 1], &[1.0]).is_err());
        assert!(close_simplices(&[0, 1], &[0, 2, 2], &[1.0]).is_err());
    }
}

#[test]
fn closure_contracts() {
    let s = close_simplices(&[1, 1], &[0, 0, 2], &[f64::NAN, 0.5]).unwrap();
    assert_eq!(s.len(), 1);
    assert_eq!(s.vertices, [1]);
    assert_eq!(s.values, [0.5]);
    let row: Vec<i32> = (0..25).collect();
    assert!(
        matches!(close_simplices(&row,&[0,25],&[1.]),Err(Error::InvalidInput(m)) if m.contains("2^25"))
    );
}

#[cfg(all(test, target_pointer_width = "64"))]
#[test]
fn closure_contracts_reject_the_reserved_endpoint_before_any_write() {
    // A demand-paged prefix. The first vertex in the next batch
    // would require writing the reserved offset, even for a singleton.
    let end = u32::MAX - 1;
    let mut out = SimplexList {
        vertices: vec![0; end as usize],
        offsets: vec![0, end],
        values: vec![0.],
    };
    assert_eq!(
        append_faces(&mut out, &[7], &[0, 1], &[2.]),
        Err(Error::TooLarge(
            "the complex has more than 2^32 - 1 vertex entries".into()
        ))
    );
    assert_eq!(out.vertices.len(), end as usize);
    assert_eq!(out.offsets, [0, end]);
    assert_eq!(out.values, [0.]);
}
