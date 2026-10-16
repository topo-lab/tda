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

/// The box filtration's growing line search drops a breakpoint at or below
/// its snap `1e-12 (1 + |in| + |out|)`: three copies of a point
/// `t = 1.000000000001e-12` beside the origin, where `t` is exactly its own
/// snap. Kept (mutant "growing breakpoint kept at the snap", `> to >=`, of
/// `benchmarks/rust_box/RESULTS.md`), the move is zeroed by `apply_step`'s
/// snap and taken again until the iteration cap: 1,405 descent steps and 4
/// cap hits instead of none.
#[test]
fn a_box_breakpoint_equal_to_its_snap_is_dropped() {
    use tda_core::boxes::box_filtration;
    let t = 1.000_000_000_001e-12;
    assert_eq!(1e-12 * ((1.0 + t) + 0.0), t);
    let pts = [0.0, 0.0, -t, 0.0, -t, 0.0, -t, 0.0];
    let b = box_filtration(&pts, 2, 1.0, 0.9, 0, 1, true).unwrap();
    assert_eq!((b.num_descent_steps, b.num_iteration_cap_hits), (0, 0));
    assert_eq!(&b.box_extents[16..20], &[0.0; 4]);
}

/// The slope guard is strict: at `alpha = 0.499999999999` the width penalty
/// of one variable equals the coverage of one point plus the guard to the
/// bit, so the walk goes on to the breakpoint, the zero-cost widening
/// covers the other point and the edge is born at step 1. A guard on `>=`
/// (mutant "slope guard strict") stops at 0: no growth and no edge.
#[test]
fn the_box_slope_guard_is_strict() {
    use tda_core::boxes::box_filtration;
    let alpha = 0.499_999_999_999;
    let penalty = (1.0 - alpha) * 1.0;
    assert_eq!(penalty, alpha * 1.0 + 1e-12 * (penalty + alpha * 1.0 + 1.0));
    let b = box_filtration(&[0.0, 0.0, -0.5, 0.0], 2, 1.0, alpha, 0, 1, true).unwrap();
    assert_eq!((b.num_edges, b.max_birth_step), (1, 1));
    assert_eq!(&b.box_extents[8..12], &[-0.5, 0.0, 0.0, 0.0]);
}

/// A growth that ends `1.5e-12` short of its cap 1 is snapped onto the
/// neighbourhood's face (the snap is `1e-12 (1 + cap)`), so the box's lower
/// x is the face, -1. Snapping relative to the cap alone (mutant "face snap
/// relative to cap only") leaves it at -0.9999999999985.
#[test]
fn a_box_growth_within_the_snap_of_its_cap_lands_on_the_face() {
    use tda_core::boxes::box_filtration;
    let t = 1.0 - 1.5e-12;
    let b = box_filtration(&[0.0, 0.0, -t, 0.0], 2, 1.0, 0.9, 0, 1, true).unwrap();
    assert_eq!(&b.box_extents[8..12], &[-1.0, 0.0, 0.0, 0.0]);
}

/// When the growth reaches its cap the box's side is set to the
/// neighbourhood's face `pivot - reach`, not recomputed as `lower - cap`:
/// with the pivot at `2^-53` and reach `1 + 2^-52` both subtractions tie,
/// `pivot - reach` rounds to -1 and `lower - cap` to `-(1 - 2^-53)`. The
/// recomputed side (mutant "no face snap when the cap binds") is the latter.
#[test]
fn a_box_at_its_cap_takes_the_face_itself() {
    use tda_core::boxes::box_filtration;
    let l = f64::powi(2.0, -53);
    let step = 1.0 + f64::powi(2.0, -52);
    assert_eq!(l - step, -1.0);
    assert_eq!(l - (l - (l - step)), -(1.0 - l));
    let b = box_filtration(&[l, 0.0, -0.5, 0.0], 2, step, 1.0, 0, 1, true).unwrap();
    assert_eq!(b.num_steps, 1);
    assert_eq!(b.box_extents[8], -1.0);
}
