//! The full Čech complex, its fused persistence (for points in dimension 1
//! to 3 through the Delaunay–Čech complex), the witness complex and the
//! fused result shape every builder shares: the bindings `cechComplexFlat`,
//! `cechPipeline` and `euclideanWitnessComplexFlat`.

use super::{complex_persistence, simplices_of, status, too_large, Failure, Out, Simplices};
use tda_core::complex::Complex;
use tda_core::geometry::{cech, witness};
use tda_core::Error;

/// An invalid input's message alone and a size limit with its prefix, both
/// a `RangeError`.
fn verbatim(e: Error) -> Failure {
    match e {
        Error::InvalidInput(m) => Failure::range(m),
        Error::TooLarge(m) => too_large(m),
        // A refusal this binding does not know yet: an engine failure.
        e => Failure::error(e.to_string()),
    }
}

/// The fused result of a builder (`flatabi::pipelineResult` of the glue,
/// for a complex without extras): the simplices when asked for, then the
/// pairs, or `pairs: None` for an empty complex (`empty: true`).
#[derive(Debug, PartialEq)]
pub struct Pipeline {
    /// The complex in the flat layout, when asked for.
    pub simplices: Option<Simplices>,
    /// `[dimension, birth, death] * m`; `None` when the complex is empty.
    pub pairs: Option<Vec<f64>>,
}

/// `pipelineResult` with `pairsOfBuilder`: [`Complex::persistence`] (the
/// complex with every face lowered to its smallest coface when one is
/// valued above it) over Z/`coeff_field` (checked by the reducer, so not
/// for an empty complex), and the complex itself when asked for. The vertex
/// lists are made first, so a failure there comes first. The complex is
/// handed back after reduction, with no copy kept meanwhile.
pub(crate) fn pipeline(mut c: Complex, coeff_field: i32, with_simplices: bool) -> Out<Pipeline> {
    if with_simplices {
        c.prepare(true, false).map_err(status)?;
    }
    let pairs = if c.is_empty() {
        None
    } else {
        Some(complex_persistence(&mut c, coeff_field)?)
    };
    let simplices = if with_simplices {
        Some(Simplices::of_complex(c)?)
    } else {
        None
    };
    Ok(Pipeline { simplices, pairs })
}

/// `cechComplexFlat`.
pub fn cech_complex(
    points: &[f64],
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
) -> Out<Simplices> {
    let c = cech::cech_complex_checked(points, dimension, max_radius, max_simplex_dimension)
        .map_err(verbatim)?;
    simplices_of(c)
}

/// `cechPipeline`: the complex of [`cech::persistence_complex`] (for points
/// in dimension 1 to 3 the Delaunay–Čech complex, the same diagram from a
/// far smaller complex; in every other dimension the full Čech complex),
/// then its fused result.
pub fn cech_pipeline(
    points: &[f64],
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
    coeff_field: i32,
    with_simplices: bool,
) -> Out<Pipeline> {
    match cech::persistence_complex(points, dimension, max_radius, max_simplex_dimension)
        .map_err(verbatim)?
    {
        cech::PersistenceComplex::DelaunayCech(b) => {
            super::alpha::pipeline(b, coeff_field, with_simplices)
        }
        cech::PersistenceComplex::Cech(c) => pipeline(c, coeff_field, with_simplices),
    }
}

/// `euclideanWitnessComplexFlat`.
pub fn witness_complex(
    points: &[f64],
    dimension: i32,
    num_landmarks: i32,
    max_alpha_square: f64,
    max_simplex_dimension: i32,
) -> Out<Simplices> {
    let c = witness::witness_complex_checked(
        points,
        dimension,
        num_landmarks,
        max_alpha_square,
        max_simplex_dimension,
    )
    .map_err(verbatim)?;
    simplices_of(c)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn refusals_are_verbatim() {
        let e = cech_complex(&[0.0, 0.0], 0, 1.0, 1).unwrap_err();
        assert!(e.range && !e.message.starts_with("invalid input"), "{e:?}");
        // Dimension 1 to 3: the Čech checks first (two points at least).
        let e = cech_pipeline(&[0.0, 0.0], 2, 1.0, 1, 2, false).unwrap_err();
        assert_eq!(
            e,
            Failure::range("Need at least 2 points for Čech complex, got 1")
        );
    }

    #[test]
    fn dimensions_1_to_3_go_through_the_delaunay_cech_complex() {
        let pts = [0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let p = cech_pipeline(&pts, 2, 2.0, 2, 2, true).unwrap();
        let (s, _) = super::super::alpha::delaunay_cech_complex(&pts, 2, 2.0, 2, f64::NAN).unwrap();
        assert_eq!(p.simplices, Some(s));
    }

    /// `tda_core::geometry::cech::cech_persistence` gives the binding's pairs
    /// in dimension 1 to 3 (the Delaunay–Čech complex) and above.
    #[test]
    fn the_crate_s_one_call_is_the_binding() {
        let pts2 = [0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 1.0, 0.5, 0.4];
        let mut pts4 = [0.0; 24];
        for i in 0..4 {
            pts4[4 * (i + 1) + i] = 1.0;
        }
        pts4[20..].copy_from_slice(&[0.3, 0.3, 0.2, 0.1]);
        for (pts, d) in [(&pts2[..], 2), (&pts4[..], 4)] {
            let p = cech_pipeline(pts, d, 2.0, 3, 3, false).unwrap();
            let one = cech::cech_persistence(pts, d, 2.0, 3, 3).unwrap();
            assert_eq!(p.pairs, Some(tda_core::flatten_pairs(&one)), "{d}");
        }
    }

    #[test]
    fn the_pipeline_is_the_complex_and_its_persistence() {
        // Five points in R^4: a 4-simplex's vertices.
        let mut pts = vec![0.0; 20];
        for i in 0..4 {
            pts[4 * (i + 1) + i] = 1.0;
        }
        let s = cech_complex(&pts, 4, 1.0, 2).unwrap();
        let p = cech_pipeline(&pts, 4, 1.0, 2, 2, true).unwrap();
        assert_eq!(p.simplices.as_ref(), Some(&s));
        let flat =
            super::super::persistence(s.vertices(), s.offsets(), s.filtrations(), 2).unwrap();
        assert_eq!(p.pairs, Some(flat));
        // The field is checked by the reducer, after the build.
        let e = cech_pipeline(&pts, 4, 1.0, 2, 4, false).unwrap_err();
        assert_eq!(
            e,
            Failure::range("coefficient field must be a prime, got 4")
        );
    }
}
