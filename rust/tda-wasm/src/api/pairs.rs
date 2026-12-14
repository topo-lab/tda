//! The `getPersistentPairs` test hook (not part of the package API): the
//! glue's `rawSimplexList`, `closeSimplexList` and `diagramOfSimplexList`,
//! check for check and message for message, over
//! `tda_core::complex::close_simplices` and
//! `tda_core::complex::Complex::persistence_with_simplices`.

use super::{diagram_values, field, status, Failure, Out};
use tda_core::complex::{close_simplices, Complex};
use tda_core::Error;

fn closure_failure(error: Error) -> Failure {
    error.map_message(Failure::range, Failure::error)
}

#[test]
fn closure_limit_keeps_the_raw_message_and_the_error_class() {
    let text = "the complex has more than 2^32 - 1 vertex entries";
    assert_eq!(
        closure_failure(Error::TooLarge(text.into())),
        Failure::error(text)
    );
    assert_eq!(
        closure_failure(Error::InvalidInput(text.into())),
        Failure::range(text)
    );
}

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

/// `getPersistentPairs(vertices, offsets, filtrations, coeff_field)`:
/// `tda_core::persistence::persistent_pairs` step by step, with the glue's
/// texts: its offset checks, the closure's refusals without a prefix (its
/// vertex-entry limit an `Error`), the field, then the explicit complex and
/// its persistence with the core's prefix.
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
    let empty = || SimplexPairs {
        pairs: Vec::new(),
        simplex_offsets: vec![0],
        vertices: Vec::new(),
    };
    if filtrations.is_empty() {
        return Ok(empty());
    }
    let list = close_simplices(vertices, offsets, filtrations).map_err(closure_failure)?;
    field(coeff_field)?;
    if list.is_empty() {
        return Ok(empty());
    }
    let mut c = Complex::from_flat(&list.vertices, &list.offsets, &list.values).map_err(status)?;
    c.prepare(true, true).map_err(status)?;
    let r = c.persistence_with_simplices(coeff_field).map_err(status)?;
    Ok(SimplexPairs {
        pairs: diagram_values(&r.diagram),
        simplex_offsets: r.simplex_offsets,
        vertices: r.vertices,
    })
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

    /// `tda_core::persistence::persistent_pairs` gives the binding's result.
    #[test]
    fn the_crate_s_one_call_is_the_binding() {
        let vertices = [0, 1, 2, 1, 2, 3, 3, 4, 4, 0, 5];
        let offsets = [0, 3, 6, 8, 10, 11];
        let values = [2.0, 3.0, 1.0, 1.5, 0.5];
        let r = persistent_pairs(&vertices, &offsets, &values, 3).unwrap();
        let one = tda_core::persistence::persistent_pairs(&vertices, &offsets, &values, 3).unwrap();
        assert_eq!(r.pairs, diagram_values(&one.diagram));
        assert_eq!(r.simplex_offsets, one.simplex_offsets);
        assert_eq!(r.vertices, one.vertices);
        assert!(r.pairs.len() > 3);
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

#[cfg(test)]
#[test]
fn empty_faces_and_bad_offset_contracts() {
    assert_eq!(
        persistent_pairs(&[], &[], &[], 2).err().unwrap(),
        Failure::range("getPersistentPairs: offsets must have one entry more than filtrations")
    );
    let empty = persistent_pairs(&[], &[0, 0], &[0.], 2).unwrap();
    assert!(empty.vertices.is_empty() && empty.pairs.is_empty());
    assert_eq!(empty.simplex_offsets, [0]);
    assert_eq!(
        persistent_pairs(&[], &[0, 0], &[0.], 4).err(),
        field(4).err()
    );
}
