//! Tests that kill mutants earlier mutation passes left alive
//! (research/rust-port-2026-10, report 24).

use tda_core::ellipsoid::cech::mir;
use tda_core::ellipsoid::{finalize_ellipsoid, Ellipsoid};

fn ellipse(center: [f64; 2], angle_cos_sin: [f64; 2], semi: [f64; 2]) -> Ellipsoid {
    let [c, s] = angle_cos_sin;
    let mut e = Ellipsoid {
        dim: 2,
        center: center.to_vec(),
        frame: vec![c, s, -s, c],
        semi_axes: semi.to_vec(),
        shape: Vec::new(),
        inverse_shape: Vec::new(),
        shape_cholesky: Vec::new(),
        is_ball: false,
    };
    finalize_ellipsoid(&mut e).unwrap();
    e
}

/// The MIR solver stops when `hi - lo <= tolerance * hi`, equality
/// included. After three iterations on this family the gap is `g`; with the
/// tolerance whose product with `hi` is exactly `g` the solver stops at the
/// fourth check, converged, with the three-iteration bounds. A strict test
/// (mutant M17 of `benchmarks/rust_ellipsoid_cech/RESULTS.md`) iterates on.
#[test]
fn the_mir_stopping_test_includes_equality() {
    let family = [
        ellipse([0.0, 0.0], [1.0, 0.0], [1.0, 0.25]),
        ellipse([3.0, 0.5], [0.6, 0.8], [1.0, 0.5]),
        ellipse([1.0, 2.5], [0.8, -0.6], [1.0, 0.125]),
    ];
    let members: Vec<&Ellipsoid> = family.iter().collect();
    let three = mir(&members, 1e-300, 3).unwrap();
    assert!(!three.converged && three.iterations == 3);
    let (lo, hi) = (three.radius_lower, three.radius_upper);
    let gap = hi - lo;
    let mut t = gap / hi;
    while t * hi != gap {
        t = if t * hi < gap {
            f64::from_bits(t.to_bits() + 1)
        } else {
            f64::from_bits(t.to_bits() - 1)
        };
    }
    assert_eq!(t, 0.000_415_382_194_907_277_1);
    let stopped = mir(&members, t, 100).unwrap();
    assert!(stopped.converged);
    assert_eq!(stopped.iterations, 4);
    assert_eq!((stopped.radius_lower, stopped.radius_upper), (lo, hi));
}

/// A binary128 product that is subnormal and lies just above a halfway
/// point: the significand product `a b` is `2^128 + 1` modulo `2^129`, the
/// result is `a b 2^-129` units of the smallest subnormal, so the one bit
/// that rounds it up lies 128 places below the rounding bit, with zeros
/// between (operands found by solving `b = a^-1 (2^128 + 1) mod 2^129` for a
/// 113-bit `b`; the expected bits are that quotient plus one, computed in
/// exact integer arithmetic). Taking the sticky bit from the wrong end of the
/// low word (mutant "subnormal product sticky bit" of report 11) rounds the
/// tie to even instead.
#[test]
fn a_subnormal_binary128_product_keeps_its_sticky_bit() {
    use tda_core::coupled_alpha::binary128::F128;
    let a = F128::from_bits(0x1a19cb5b5d18ab2b6eef683ca0951);
    let b = F128::from_bits(0x3feee547e71d8604b812bd7aa392dfb1);
    let expected = 0x18bd197de366020c81f565a97;
    assert_eq!((a * b).to_bits(), expected);
    assert_eq!((b * a).to_bits(), expected);
}
