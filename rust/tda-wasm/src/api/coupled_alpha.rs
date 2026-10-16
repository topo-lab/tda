//! The planar coupled alpha complex: the binding `coupledAlphaComplex2DFlat`
//! (the Embind entry point of the same name until 2026-10-16, with
//! `archive/cpp:rust/tda-core-c/src/coupled_alpha.rs` under it).

use super::{simplices_of, status, Failure, Out, Simplices};
use tda_core::complex::{Complex, Monotonicity};
use tda_core::coupled_alpha::{coupled_alpha_complex_2d, CoupledAlphaError};

/// `coupledAlphaComplex2DFlat`: the builder's refusals verbatim (a malformed
/// argument a `RangeError`, an overflow an `Error`, as the C ABI's statuses 1
/// and 3), then the explicit complex (`Keep`: the builder raised every value
/// to its facets') in the documented order.
pub fn coupled_alpha_complex(
    coords: &[f64],
    colors: &[f64],
    max_squared_radius: f64,
    max_simplex_dimension: i32,
) -> Out<Simplices> {
    let s = coupled_alpha_complex_2d(coords, colors, max_squared_radius, max_simplex_dimension)
        .map_err(|e| match e {
            CoupledAlphaError::InvalidArgument(_) => Failure::range(e.to_string()),
            CoupledAlphaError::Overflow(_) => Failure::error(e.to_string()),
        })?;
    let c = Complex::from_flat_with(&s.vertices, &s.offsets, &s.values, Monotonicity::Keep)
        .map_err(status)?;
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
