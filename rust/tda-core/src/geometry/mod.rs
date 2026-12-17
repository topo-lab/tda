//! Point-cloud geometry for the Čech and witness complexes:
//!
//! * [`ball`]: the smallest enclosing ball in any dimension (Welzl);
//! * [`power_sphere`]: the sphere orthogonal to 1 to 4 weighted points in 3D,
//!   for the weighted alpha and k-fold builders, with a stated accuracy
//!   (squared radius within 2^-44, exact signs) and an exact fallback on
//!   [`exact_int`];
//! * [`exact_int`]: integers of any size and the correctly rounded quotient,
//!   for that fallback;
//! * [`nerve`]: clique expansion of a pairwise graph into a nerve, with a
//!   value rule per candidate, shared by the full Čech complex and the
//!   ellipsoidal Čech complex;
//! * [`cech`]: the full Čech complex and its value rule, and the same rule
//!   over a given complex (the Delaunay–Čech values);
//! * [`kdtree`]: exact k-nearest-neighbour and range queries, ties by index;
//! * [`sampling`]: farthest-point sampling, an edited port of GUDHI's
//!   `choose_n_farthest_points` (MIT);
//! * [`witness`]: the relaxed weak witness complex.
//!
//! `cpp_max` and `cpp_min` preserve `std::max`/`std::min` semantics:
//! `std::max(a, b)` is `a < b ? b : a`, which returns `a` when either is NaN,
//! where `f64::max` returns the other operand.

// `!(a <= b)` is true for NaN.
#![allow(clippy::needless_range_loop, clippy::neg_cmp_op_on_partial_ord)]

use crate::Error;

pub mod ball;
pub mod cech;
pub mod circumball;
// Public only for examples/triangulation_order.rs, which compiles the
// triangulation sources against it; not for callers.
#[doc(hidden)]
pub mod exact_int;
pub mod kdtree;
pub mod nerve;
pub mod power_sphere;
pub mod sampling;
pub mod witness;

/// Keep headroom for the quadratic forms in ball and ellipsoid solves.
/// Lengths scale linearly. Leave ordinary data untouched.
pub(crate) fn length_exponent(magnitude: f64) -> i32 {
    // At 2^-508 even a quarter of the square is normal. At 2^450
    // the square leaves 123 exponent bits for the shape matrices.
    if magnitude == 0.0 || (2f64.powi(-508)..=2f64.powi(450)).contains(&magnitude) {
        0
    } else {
        crate::triangulation::exponent(magnitude)
    }
}

pub(crate) const VALUE_UNDERFLOW: &str =
    "a nonzero filtration value rounds to zero in double precision; rescale the points";
pub(crate) const VALUE_OVERFLOW: &str =
    "a filtration value overflows double precision; rescale the points";

/// Scale exactly or fail if the change of units would lose coordinates.
pub(crate) fn scaled_points(points: &[f64]) -> Result<Option<(Vec<f64>, i32)>, Error> {
    let exponent = length_exponent(points.iter().fold(0.0_f64, |m, x| m.max(x.abs())));
    if exponent == 0 || exponent > 1023 {
        return Ok(None);
    }
    let mut scaled = memory_phase::capacity_vec!(points.len(), points.len() as u64);
    for &x in points {
        let y = libm::scalbn(x, -exponent);
        if libm::scalbn(y, exponent) != x {
            return Err(Error::InvalidInput(VALUE_UNDERFLOW.into()));
        }
        scaled.push(y);
    }
    Ok(Some((scaled, exponent)))
}

pub(crate) fn restore_length(value: f64, exponent: i32) -> Result<f64, Error> {
    let length = match exponent {
        -1 => 0.5 * value,
        0 => value,
        1 => 2. * value,
        _ => libm::scalbn(value, exponent),
    };
    if !length.is_finite() {
        Err(Error::InvalidInput(VALUE_OVERFLOW.into()))
    } else if length == 0.0 && value != 0.0 {
        Err(Error::InvalidInput(VALUE_UNDERFLOW.into()))
    } else {
        Ok(length)
    }
}

/// `std::max(a, b)` on doubles: `a < b ? b : a` (NaN in `a` is kept, NaN in
/// `b` is dropped, and of `-0.0` and `+0.0` the first is returned).
#[inline(always)]
pub(crate) fn cpp_max(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

/// `std::min(a, b)` on doubles: `b < a ? b : a`.
#[inline(always)]
pub(crate) fn cpp_min(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

/// Squared distance, `(a - b)` per coordinate squared and summed in
/// coordinate order from `+0.0`. `(a - b)^2` and `(b - a)^2` have the same
/// bits, so the argument order does not matter.
#[inline(always)]
pub fn dist2(a: &[f64], b: &[f64]) -> f64 {
    let mut s = 0.0f64;
    for (x, y) in a.iter().zip(b) {
        let diff = x - y;
        s += diff * diff;
    }
    s
}

/// `std::to_string(double)` (`printf("%f")`): six decimals, every integer
/// digit, `inf` and `-inf`. Used where an error message quotes a double.
pub fn cpp_to_string(x: f64) -> String {
    if x.is_nan() {
        return if x.is_sign_negative() { "-nan" } else { "nan" }.to_string();
    }
    if x.is_infinite() {
        return if x < 0.0 { "-inf" } else { "inf" }.to_string();
    }
    format!("{x:.6}")
}

// The explicit-complex boundary has the same diagnostic in both builders.
fn explicit_error(e: crate::Error) -> crate::Error {
    match e {
        crate::Error::InvalidInput(m) => crate::Error::InvalidInput(format!("invalid input: {m}")),
        e => e,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn doubling_and_halving_preserve_representable_lengths() {
        for length in [f64::from_bits(1), f64::MIN_POSITIVE, 1., f64::MAX / 2.] {
            let twice = restore_length(length, 1).unwrap();
            assert_eq!(twice, length * 2.);
            assert_eq!(restore_length(twice, -1).unwrap(), length);
        }
        assert_eq!(
            restore_length(f64::from_bits(1), -2),
            Err(Error::InvalidInput(VALUE_UNDERFLOW.into()))
        );
        assert_eq!(restore_length(2f64.powi(600), -600).unwrap(), 1.);
        assert_eq!(
            restore_length(f64::MAX, 1),
            Err(Error::InvalidInput(VALUE_OVERFLOW.into()))
        );
    }

    #[test]
    fn restoring_unscaled_lengths_preserves_every_bit() {
        // A scale exponent and a radius conversion can cancel. In that
        // case even the smallest positive subnormal must survive unchanged.
        for value in [-0.0, f64::from_bits(1), 0.125, 2.0, f64::MAX] {
            assert_eq!(restore_length(value, 0).unwrap().to_bits(), value.to_bits());
        }
    }

    #[test]
    fn cpp_max_and_min_keep_cpp_semantics() {
        assert!(cpp_max(f64::NAN, 1.0).is_nan());
        assert_eq!(cpp_max(1.0, f64::NAN), 1.0);
        assert!(cpp_max(-0.0, 0.0).is_sign_negative());
        assert!(cpp_min(f64::NAN, 1.0).is_nan());
        assert_eq!(cpp_min(1.0, f64::NAN), 1.0);
        // The reason they exist: Rust's max drops the NaN in either place.
        assert_eq!(f64::max(f64::NAN, 1.0), 1.0);
    }

    #[test]
    fn to_string_is_printf_f() {
        assert_eq!(cpp_to_string(-f64::NAN), "-nan");
        assert_eq!(cpp_to_string(f64::NAN), "nan");
        assert_eq!(cpp_to_string(-0.5), "-0.500000");
        assert_eq!(cpp_to_string(-1e-300), "-0.000000");
        assert_eq!(cpp_to_string(f64::NEG_INFINITY), "-inf");
        assert_eq!(cpp_to_string(-1.0), "-1.000000");
        // Exact ties round to even, as printf does in the default rounding mode.
        assert_eq!(cpp_to_string(-0.0078125), "-0.007812");
        assert_eq!(cpp_to_string(-0.0234375), "-0.023438");
        assert_eq!(
            cpp_to_string(-1.5e300),
            "-1500000000000000078757140382806630373056702871662238732373781173267703686983362293679557062620671796065556665749325817265413784853040645863467188277180060474272580801389863705606745350692182135089053429852456199917621678558451461320111979114170213741868888183230085264257173504208294580298189100810240.000000"
        );
    }
}
