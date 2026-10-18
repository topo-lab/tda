//! The full Čech complex, its fused persistence (for points in dimension 1
//! to 3 through the Delaunay–Čech complex), the witness complex and the
//! fused result shape every builder shares: the bindings `cechComplexFlat`,
//! `cechPipeline` and `euclideanWitnessComplexFlat` (the Embind entry points
//! of the same names until 2026-10-16, with
//! `archive/cpp:rust/tda-core-c/src/geometry.rs` under them).

use super::{complex_persistence, simplices_of, status, Failure, Out, Simplices};
use tda_core::complex::Complex;
use tda_core::geometry::{cech, witness};
use tda_core::Error;

/// `complex_verbatim` of tda-core-c's geometry module: an invalid input's
/// message alone (a `RangeError`), a size limit with its prefix (an `Error`).
fn verbatim(e: Error) -> Failure {
    match e {
        e @ Error::Allocation(_) => super::status(e),
        Error::InvalidInput(m) => Failure::range(m),
        e @ Error::TooLarge(_) => Failure::error(e.to_string()),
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

/// `pipelineResult` with `pairsOfBuilder`: the persistence of the complex
/// with every face lowered to its smallest coface (the lowering is a guard;
/// see the glue), over Z/`coeff_field` (checked by the reducer, so not for
/// an empty complex), and the complex itself when asked for. The glue copied
/// the simplices into JavaScript before the reduction; here the vertex lists
/// are made first too (so a failure there comes first, as it did), and the
/// complex is handed back after the reduction, with no copy of it kept
/// meanwhile.
pub(crate) fn pipeline(mut c: Complex, coeff_field: i32, with_simplices: bool) -> Out<Pipeline> {
    if with_simplices {
        c.prepare(true, false).map_err(status)?;
    }
    let pairs = if c.is_empty() {
        None
    } else {
        Some(match c.lowered().map_err(status)? {
            Some(mut low) => complex_persistence(&mut low, coeff_field)?,
            None => complex_persistence(&mut c, coeff_field)?,
        })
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

/// `cechPipeline`: for points in dimension 1 to 3 the Delaunay–Čech complex
/// (the same diagram, a far smaller complex; [`super::alpha`]), in every
/// other dimension the full Čech complex.
pub fn cech_pipeline(
    points: &[f64],
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
    coeff_field: i32,
    with_simplices: bool,
) -> Out<Pipeline> {
    if (1..=3).contains(&dimension) {
        return super::alpha::cech_as_delaunay_cech_pipeline(
            points,
            dimension,
            max_radius,
            max_simplex_dimension,
            coeff_field,
            with_simplices,
        );
    }
    let c = cech::cech_complex_checked(points, dimension, max_radius, max_simplex_dimension)
        .map_err(verbatim)?;
    pipeline(c, coeff_field, with_simplices)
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
