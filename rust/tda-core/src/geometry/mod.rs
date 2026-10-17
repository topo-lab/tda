//! Point-cloud geometry for the Čech and witness complexes, ported from the
//! C++ of `src/geom` (2026-10-15), operation for operation:
//!
//! * [`ball`]: the smallest enclosing ball in any dimension (Welzl), from
//!   `archive/cpp:test/native/spheres_nd.hpp`;
//! * [`power_sphere`]: the sphere orthogonal to 1 to 4 weighted points in 3D,
//!   for the weighted alpha and k-fold builders: ported from
//!   `archive/cpp:test/native/spheres.hpp`, and since 2026-10-17 closed forms
//!   with a stated accuracy (squared radius within 2^-44, exact signs) and an
//!   exact fallback on [`exact_int`] (not operation for operation any more);
//! * [`exact_int`]: integers of any size and the correctly rounded quotient,
//!   for that fallback;
//! * [`nerve`]: clique expansion of a pairwise graph into a nerve, with a
//!   value rule per candidate, shared by the full Čech complex and (later)
//!   the ellipsoidal Čech complex;
//! * [`cech`]: the full Čech complex and its value rule, from
//!   `archive/cpp:test/native/cech_complex.hpp`, and the same rule over a
//!   given complex (the Delaunay–Čech values);
//! * [`kdtree`]: exact k-nearest-neighbour and range queries, ties by index,
//!   from `archive/cpp:test/native/kdtree.hpp`;
//! * [`sampling`]: farthest-point sampling, from
//!   `archive/cpp:test/native/sampling.hpp` (an edited port of GUDHI's
//!   `choose_n_farthest_points`, MIT);
//! * [`witness`]: the relaxed weak witness complex, from
//!   `archive/cpp:test/native/witness_complex.hpp`.
//!
//! "Operation for operation" means the same IEEE-754 operations on the same
//! operands in the same order, so the results are the C++'s bit for bit (the
//! C++ is compiled without contraction: WebAssembly has no fused multiply-add
//! and Rust never contracts `a * b + c`). The C++ files were the
//! oracles of the native differential in `test/native` until 2026-10-16 and
//! are on the branch `archive/cpp` since; main keeps their recorded outputs
//! (`tests/geometry_witness_cpp.rs`, `tests/cech_dcech_cpp_oracle.rs`). Two C++ library
//! calls need care, and [`cpp_max`] and [`cpp_min`] are their forms:
//! `std::max(a, b)` is `a < b ? b : a`, which returns `a` when either is NaN,
//! where `f64::max` returns the other operand.

// Index loops mirror the C++ loops they port, so the operation order can be
// checked line by line; `!(a <= b)` is the C++ test whose NaN behaviour the
// port must keep, not a style choice.
#![allow(clippy::needless_range_loop, clippy::neg_cmp_op_on_partial_ord)]

pub mod ball;
pub mod cech;
pub mod circumball;
pub mod exact_int;
pub mod kdtree;
pub mod nerve;
pub mod power_sphere;
pub mod sampling;
pub mod witness;

/// `std::max(a, b)` on doubles: `a < b ? b : a` (NaN in `a` is kept, NaN in
/// `b` is dropped, and of `-0.0` and `+0.0` the first is returned).
#[inline(always)]
pub fn cpp_max(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

/// `std::min(a, b)` on doubles: `b < a ? b : a`.
#[inline(always)]
pub fn cpp_min(a: f64, b: f64) -> f64 {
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

/// C++'s `std::to_string(double)` (`printf("%f")`): six decimals, every
/// integer digit, `inf` and `-inf`. Used where an error message quotes a
/// double the way the C++ glue did.
pub fn cpp_to_string(x: f64) -> String {
    if x.is_nan() {
        return if x.is_sign_negative() { "-nan" } else { "nan" }.to_string();
    }
    if x.is_infinite() {
        return if x < 0.0 { "-inf" } else { "inf" }.to_string();
    }
    format!("{x:.6}")
}

#[cfg(test)]
mod tests {
    use super::*;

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
