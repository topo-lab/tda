//! The planar coupled alpha complex: the binding `coupledAlphaComplex2DFlat`.

use super::{simplices_of, status, Failure, Out, Simplices};
use tda_core::coupled_alpha::{coupled_alpha_complex_2d, CoupledAlphaError};

/// `coupledAlphaComplex2DFlat`: malformed arguments and unrepresentable
/// squared radii give a `RangeError`, coordinate span overflow an `Error`.
/// On success return the explicit complex
/// (`tda_core::coupled_alpha::CoupledAlphaSimplices::complex`) in the
/// documented order.
pub fn coupled_alpha_complex(
    coords: &[f64],
    colors: &[f64],
    max_squared_radius: f64,
    max_simplex_dimension: i32,
) -> Out<Simplices> {
    let s = coupled_alpha_complex_2d(coords, colors, max_squared_radius, max_simplex_dimension)
        .map_err(coupled_failure)?;
    unpack(s)
}

fn coupled_failure(e: CoupledAlphaError) -> Failure {
    match e {
        CoupledAlphaError::InvalidArgument(_) => Failure::range(e.to_string()),
        _ => Failure::error(e.to_string()),
    }
}

fn unpack(s: tda_core::coupled_alpha::CoupledAlphaSimplices) -> Out<Simplices> {
    let c = s.complex().map_err(status)?;
    simplices_of(c)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn refusals_are_verbatim_range_errors() {
        let e = coupled_alpha_complex(&[0.0, 0.0, 1.0, 0.0], &[0.0, 2.0], f64::INFINITY, 2)
            .unwrap_err();
        assert!(
            e.range && e.message.starts_with("coupled_alpha_complex_2d: "),
            "{e:?}"
        );
        let s = coupled_alpha_complex(
            &[0.0, 0.0, 1.0, 0.0, 0.0, 1.0],
            &[0.0, 1.0, 0.0],
            f64::INFINITY,
            2,
        )
        .unwrap();
        assert_eq!(s.offsets().len(), s.filtrations().len() + 1);
    }
}

#[test]
fn coupled_contracts_preserve_the_overflow_and_complex_error_kinds() {
    let points = [-f64::MAX, 0., f64::MAX, 0.];
    let run = |limit| coupled_alpha_complex(&points, &[0., 1.], limit, 1);
    // The range-checked builder validates each radius before filtering.
    for limit in [f64::INFINITY, f64::MAX, 0.] {
        assert_eq!(run(limit).unwrap_err(), Failure::range("coupled_alpha_complex_2d: a squared radius overflows double precision; rescale the points"));
    }
    let points = [0., 0., f64::MIN_POSITIVE, 0.];
    assert_eq!(coupled_alpha_complex(&points,&[0.,1.],f64::INFINITY,1).unwrap_err(),
        Failure::range("coupled_alpha_complex_2d: a nonzero squared radius rounds to zero in double precision; rescale the points"));
    // Representable radii are still subject to the cutoff. For points
    // two units apart the edge has squared radius one.
    let bounded = coupled_alpha_complex(&[0., 0., 2., 0.], &[0., 1.], 0.5, 1).unwrap();
    assert_eq!(bounded.filtrations(), [0., 0.]);
    assert_eq!(
        coupled_failure(CoupledAlphaError::Overflow("span overflow".into())),
        Failure::error("span overflow")
    );
    let bad = tda_core::coupled_alpha::CoupledAlphaSimplices {
        vertices: vec![0, 1],
        offsets: vec![0, 2],
        values: vec![1.],
    };
    let failure = unpack(bad).unwrap_err();
    assert!(failure.range && failure.message.contains("not closed"));
}
