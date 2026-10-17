//! Tests built analytically to kill the mutants that random and targeted
//! searches left alive (research/rust-port-2026-10, report 28).

mod exact_reference;

use tda_core::alpha::weighted::weighted_alpha_filtration;

fn p2(k: i32) -> f64 {
    f64::powi(2.0, k)
}

/// Until 2026-10-17 this cloud killed mutant A1 of report 12: the weighted
/// alpha sweep lowers an assigned facet with C++'s `std::min(target, f)`
/// (`f < target ? f : target`), which keeps `+0` against `-0`, where Rust's
/// `f64::min` may return either zero (`-0` on arm64). The construction below
/// relied on the old power sphere, in which `|a - b|^2` underflowed and the
/// sphere of (a, b) became a's own, `-0`. The exact power sphere (report 33)
/// gives (a, b) the squared radius `(B^2 - |a - b|^2)^2 / (4 |a - b|^2)`,
/// rounded: `2^278`; so a takes `2^278`, there is no `+0` against `-0`, and
/// this test no longer kills A1; it now checks the exact values of the
/// cloud. `a_plus_zero_meets_a_minus_zero_in_the_weighted_sweep` below kills
/// A1 again. The old construction, for the record:
///
/// Points on the x axis, indices u = 0, a = 1, b = 2 (so edge (0,2) is swept
/// before edge (1,2)):
/// - u at `-L`, b at 0, `L = 2^-180`, weights `w_u = (L + B)^2`, `w_b = B^2`,
///   `B = 2^-200`: the power sphere of (u, b) is the point where the two
///   weighted spheres touch, so its squared radius is `+0` exactly, and b is
///   not Gabriel for it (`L^2 + w_b - w_u = -2 L B < 0`), so b's value
///   becomes `+0`.
/// - a at `2^-540` with weight `+0`: `|a - b|^2` underflows to 0, so the
///   power sphere of (a, b) drops b and is a's own, with squared radius
///   `-w_a = -0`. Sweeping edge (1,2) then lowers b's `+0` by `-0`.
/// - Points of weight 0 at `-2^-164, -2^-148, ..., -2^140` and `2^142`, and
///   one last point that makes the coordinate sum exactly 0 (the 1D path
///   triangulates the centred coordinates, and a centroid away from 0 would
///   round a and b together), keep every point on the lower hull: a's power
///   cell starts near `B^2 / (2 |a|) = 2^138`, so the next point right of a
///   lies beyond `2^140`.
#[test]
fn a_near_coincident_weighted_pair_has_its_exact_values() {
    let (l, b) = (p2(-180), p2(-200));
    let mut pts: Vec<[f64; 2]> = vec![
        [-l, (l + b) * (l + b)], // u
        [p2(-540), 0.0],         // a
        [0.0, b * b],            // b
    ];
    let mut k = -164;
    while k <= 140 {
        pts.push([-p2(k), 0.0]);
        k += 16;
    }
    pts.push([p2(142), 0.0]);
    let sum = pts.iter().fold(0.0, |s, p| s + p[0]);
    pts.push([-sum, 0.0]);
    assert_eq!(pts.iter().fold(0.0, |s, p| s + p[0]), 0.0);
    let coords: Vec<f64> = pts.iter().flat_map(|p| [p[0], 0.0, 0.0, p[1]]).collect();

    let f = weighted_alpha_filtration(&coords).unwrap();
    assert_eq!(f.dimension, 1);
    let edge = |s: [u32; 2]| {
        (0..f.values[1].len())
            .find(|&i| f.simplices[1][2 * i..2 * i + 2] == s)
            .map(|i| f.values[1][i])
    };
    // The two edges at b: (u, b) touching (+0), (a, b) at 2^278.
    assert_eq!(edge([0, 2]).map(f64::to_bits), Some(0.0f64.to_bits()));
    assert_eq!(edge([1, 2]), Some(p2(278)));
    let vertex = |v: u32| {
        let i = f.simplices[0].iter().position(|&x| x == v).unwrap();
        f.values[0][i]
    };
    // a is not Gabriel for (1,2) and takes its value; b keeps the +0 of (0,2).
    assert_eq!(vertex(1), p2(278));
    assert_eq!(vertex(2).to_bits(), 0.0f64.to_bits());
    // Every value is the definition's within the contract.
    let cx = exact_reference::Complex {
        top: 1,
        simplices: [&f.simplices[0], &f.simplices[1], &[], &[]],
        facets: [&f.facets[0], &f.facets[1], &[], &[]],
    };
    exact_reference::check_alpha_values(&coords, &cx, [&f.values[0], &f.values[1], &[], &[]])
        .unwrap();
}

/// The ellipsoid fit's cyclic Jacobi eigensolver runs up to 32 sweeps; four
/// (mutant "Jacobi at most 4 sweeps") is not enough when the covariance is a
/// multiple of the identity up to rounding. Its stopping rule asks for
/// `off^2 <= 1e-32 diag`, below `eps^2 = 4.9e-32`, so off-diagonal entries of
/// one ulp of the diagonal keep it going, and with eigenvalues equal to the
/// last few bits every rotation is large (`theta = (a_qq - a_pp) / 2 a_pq` is
/// of order 1) and leaves new ulp-sized off-diagonal entries behind. Here: a
/// regular octahedron of radius `s = 1.042689384313297` and its centre, every
/// coordinate moved by at most one ulp of `s` (found among such octahedra,
/// where about 1 covariance in 10^5 needs a fifth sweep; with the 7 points as
/// neighbourhood, fits 1, 2, 3 and 5 need five). With four sweeps the frame
/// of fit 1 is a different orthonormal basis (first row `-0.5426..,
/// 0.7879.., -0.2910..` instead of `0.0502.., -0.5565.., 0.8293..`).
const JACOBI_POINTS: [[u64; 3]; 7] = [
    [0xbcb0aedb10583118, 0xbcb0aedb10583118, 0x3cb0aedb10583118], // near the centre
    [0x3ff0aedb10583118, 0xbcb0aedb10583118, 0x0000000000000000], // +x
    [0xbff0aedb10583118, 0x3cb0aedb10583118, 0x3cb0aedb10583118], // -x
    [0xbcb0aedb10583118, 0x3ff0aedb10583117, 0x0000000000000000], // +y
    [0x3cb0aedb10583118, 0xbff0aedb10583119, 0x3cb0aedb10583118], // -y
    [0xbcb0aedb10583118, 0x3cb0aedb10583118, 0x3ff0aedb10583118], // +z
    [0x3cb0aedb10583118, 0x3cb0aedb10583118, 0xbff0aedb10583119], // -z
];

#[test]
fn a_rounded_isotropic_covariance_takes_a_fifth_jacobi_sweep() {
    use tda_core::ellipsoid::{fit_ellipsoids, Options};
    let pts: Vec<f64> = JACOBI_POINTS
        .iter()
        .flatten()
        .map(|&b| f64::from_bits(b))
        .collect();
    let o = Options {
        neighborhood_size: 7,
        ..Options::default()
    };
    let fits = fit_ellipsoids(&pts, 3, &o).unwrap();
    let frame: Vec<u64> = fits[1].frame.iter().map(|x| x.to_bits()).collect();
    assert_eq!(
        frame,
        [
            0x3fa9b5c5206830a8,
            0xbfe1cee3837cba09,
            0x3fea89d57f21a41f,
            0x3fe7479fc9b3144d,
            0xbfe18da3dbafc1ce,
            0xbfda6076cb3cf7b3,
            0x3fe5e594753b2c3f,
            0x3fe3f801508f901c,
            0x3fd825d34d879c43,
        ]
    );
}

fn ellipse(
    center: [f64; 2],
    angle_cos_sin: [f64; 2],
    semi: [f64; 2],
) -> tda_core::ellipsoid::Ellipsoid {
    let [c, s] = angle_cos_sin;
    let mut e = tda_core::ellipsoid::Ellipsoid {
        dim: 2,
        center: center.to_vec(),
        frame: vec![c, s, -s, c],
        semi_axes: semi.to_vec(),
        shape: Vec::new(),
        inverse_shape: Vec::new(),
        shape_cholesky: Vec::new(),
        is_ball: false,
    };
    tda_core::ellipsoid::finalize_ellipsoid(&mut e).unwrap();
    e
}

/// The MIR solver's Newton step solves `B y = g` with `B = Z^T X Z`, `X_ab =
/// 2 w_a . A^-1 w_b`, by Cholesky, retrying with a ridge of `1e-12 scale`,
/// then 100 times that, then 100 times again (`scale` = largest `X_aa`).
/// Mutant M5 multiplies by 10. Random families (20 million, report 24) never
/// reach the third attempt, because `X` is a Gram matrix of the computed
/// `w`: rounding the inputs keeps it positive semidefinite, and only the
/// rounding of each entry's dot product can make it indefinite, about
/// `eps_mach` of the scale. Built here so that the dot products cancel:
/// three equal needles (semi-axes 1 and `e = 1e-5`, axis `(0.6, 0.8)`, so `M`
/// has eigenvalues 1 and `1/e^2`), centres on the long axis tilted by `e/2`
/// (`(0.6, 0.8) + (e/2) (-0.8, 0.6)` times 0, 1.5 and 3). Then the `w_i`
/// are collinear, `B` is singular, and `w` has a short-axis component about
/// `e` times its long-axis one, so `u = A^-1 w` is nearly orthogonal to `w`
/// and each dot product cancels by about `1/e`: `B`'s null direction gets
/// noise of about `eps_mach / e` (2e-11) of the scale, here negative, and
/// the ridges 0 and `1e-12 scale` both fail. (In 25,600 such families the
/// third attempt was reached 1,505 times and 1,352 families gave a
/// different result; report 28.) The third ridge is then `1e-10 scale` instead of `1e-11
/// scale`, and the Newton direction, the iterate and the certificate
/// change: the mutant's lower bound is 1.67705076987566.
#[test]
fn a_singular_newton_matrix_takes_the_third_ridge() {
    use tda_core::ellipsoid::cech::mir;
    let family = [
        ellipse([0.0, 0.0], [0.6, 0.8], [1.0, 1e-5]),
        ellipse([0.899994, 1.2000045], [0.6, 0.8], [1.0, 1e-5]),
        ellipse([1.799988, 2.400009], [0.6, 0.8], [1.0, 1e-5]),
    ];
    let members: Vec<_> = family.iter().collect();
    let c = mir(&members, 1e-6, 64).unwrap();
    assert!(c.converged);
    assert_eq!(c.iterations, 2);
    let bits = |x: f64| x.to_bits();
    assert_eq!(
        [
            bits(c.radius_lower),
            bits(c.radius_upper),
            bits(c.witness[0]),
            bits(c.witness[1])
        ],
        [
            0x3ffad5335df10ad4,
            0x3ffad5348d9015c0,
            0x3fecccbedd09f5c2,
            0x3ff333370422bd5b
        ]
    );
}

/// When the projected Newton step makes no progress the MIR solver tries a
/// Frank-Wolfe step toward the worst ellipsoid with 60 halvings of the step
/// (mutant M21: 59). Random families at tolerances like 1e-6 never reach the
/// 60th (report 24): the solver stops first. With a tolerance near zero
/// every solve ends where Newton has stalled at the limit of double
/// precision, and the remaining progress comes from Frank-Wolfe steps that
/// lower the merit `q_max - h`: a step lowers `q_max` while the ellipsoid
/// that would take over the maximum has not yet, so only steps below a
/// threshold succeed, and the threshold falls as the gap closes (in 200,000
/// random families at tolerance 1e-300: 54,608 Frank-Wolfe calls, 6 first
/// succeeding at the 60th halving; report 28). This family has small dyadic
/// centres and Pythagorean axes. At iteration 14 Newton stalls; the worst
/// ellipsoid (0, weight 0.00098) exceeds `h = q_1 = 16352.046874955442` by
/// one ulp; steps of `2^-58` and longer do not lower the merit, and the
/// 60th, `2^-59`, moves its weight by 1.7e-18 and closes the gap to 0. The
/// solver stops converged after 16 iterations with equal bounds; with 59
/// halvings it gives up after 15, one ulp apart.
#[test]
fn the_frank_wolfe_fallback_tries_sixty_halvings() {
    use tda_core::ellipsoid::cech::mir;
    let family = [
        ellipse([-0.75, 0.5], [0.0, 1.0], [1.0, f64::powi(2.0, -17)]),
        ellipse([-1.75, 0.25], [0.0, 1.0], [1.0, f64::powi(2.0, -7)]),
        ellipse([-1.0, 0.25], [-0.8, 0.6], [1.0, f64::powi(2.0, -5)]),
    ];
    let members: Vec<_> = family.iter().collect();
    let c = mir(&members, 1e-300, 400).unwrap();
    assert!(c.converged);
    assert_eq!(c.iterations, 16);
    assert_eq!(c.radius_lower.to_bits(), 0x405ff802007fe018);
    assert_eq!(c.radius_upper.to_bits(), 0x405ff802007fe018);
}

/// Kills mutant A1 of report 12 again (report 33): `f64::min` for C++'s
/// `std::min(target, f)` (`f < target ? f : target`) where the weighted
/// alpha sweep lowers an assigned facet. They differ only at `min(+0, -0)`:
/// C++ keeps `+0`, Rust's `f64::min` may return either (`-0` on arm64,
/// where this test kills the mutant; on x86-64 LLVM may lower it to
/// return `+0`, as report 28 noted for the earlier witness).
///
/// Since the accuracy contract a value above dimension 0 is `-0` exactly
/// when its squared radius is negative and rounds to zero, in [-2^-1075,
/// 0), and `+0` when the radius is 0 or in (0, 2^-1075]. The cloud: a =
/// (0, 0, 0), b = (S, 0, 0), c = (-3 S, -S, 0) with `S = 2^-537`, and
/// weights 3, 1 and 24 times `S^2 = 2^-1074` (subnormal, exact). In units
/// of `S^2` (all radii scale with it), from the exact reference:
/// - triangle abc: radius 1/4, so `+0`; it attaches edge ab (power distance
///   of c to ab's sphere -2) and edge ac (b's: -3/10), which take `+0`;
/// - edge bc: not attached (a's power distance 7/17), its own radius -8/17,
///   so `-0`;
/// - vertex b: attached by ab (`|a - b|^2 + w_b - w_a = -1`), so `+0`; then
///   edge bc, later in the sweep, lowers it: `min(+0, -0)`. C++ keeps `+0`,
///   the mutant gives `-0`.
#[test]
fn a_plus_zero_meets_a_minus_zero_in_the_weighted_sweep() {
    let s = p2(-537);
    let s2 = s * s; // 2^-1074, the smallest subnormal
    let coords = [
        0.0,
        0.0,
        0.0,
        3.0 * s2,
        s,
        0.0,
        0.0,
        s2,
        -3.0 * s,
        -s,
        0.0,
        24.0 * s2,
    ];
    let f = weighted_alpha_filtration(&coords).unwrap();
    assert_eq!(f.dimension, 2);
    let value = |d: usize, verts: &[u32]| {
        let m = d + 1;
        let i = (0..f.count(d))
            .find(|&i| f.simplices[d][i * m..i * m + m] == *verts)
            .unwrap();
        f.values[d][i].to_bits()
    };
    let (pos0, neg0) = (0.0f64.to_bits(), (-0.0f64).to_bits());
    assert_eq!(value(2, &[0, 1, 2]), pos0);
    assert_eq!(value(1, &[0, 1]), pos0);
    assert_eq!(value(1, &[0, 2]), pos0);
    assert_eq!(value(1, &[1, 2]), neg0);
    assert_eq!(value(0, &[0]), pos0);
    assert_eq!(value(0, &[1]), pos0, "b: C++ min(+0, -0) is +0");
    assert_eq!(value(0, &[2]), (-24.0 * s2).to_bits());
    // Every value is the definition's (the reference's own rounding).
    let cx = exact_reference::Complex {
        top: 2,
        simplices: [&f.simplices[0], &f.simplices[1], &f.simplices[2], &[]],
        facets: [&f.facets[0], &f.facets[1], &f.facets[2], &[]],
    };
    exact_reference::check_alpha_values(
        &coords,
        &cx,
        [&f.values[0], &f.values[1], &f.values[2], &[]],
    )
    .unwrap();
}
