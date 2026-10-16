//! Tests built analytically to kill the mutants that random and targeted
//! searches left alive (research/rust-port-2026-10, report 28).

use tda_core::alpha::weighted::weighted_alpha_filtration;

fn p2(k: i32) -> f64 {
    f64::powi(2.0, k)
}

/// The weighted alpha sweep lowers an assigned facet with C++'s
/// `std::min(target, f)` (`f < target ? f : target`), which keeps `+0` against
/// `-0`. Rust's `f64::min` may return either zero, and returns `-0` on arm64
/// (mutant A1 of report 12).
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
fn a_plus_zero_facet_is_kept_against_a_minus_zero_coface() {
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
    // The two edges at b, with the values the construction gives.
    assert_eq!(edge([0, 2]).map(f64::to_bits), Some(0.0f64.to_bits()));
    assert_eq!(edge([1, 2]).map(f64::to_bits), Some((-0.0f64).to_bits()));
    let vertex = |v: u32| {
        let i = f.simplices[0].iter().position(|&x| x == v).unwrap();
        f.values[0][i]
    };
    // a is not Gabriel for (1,2) and takes its -0; b keeps the +0 of (0,2).
    assert_eq!(vertex(1).to_bits(), (-0.0f64).to_bits());
    assert_eq!(vertex(2).to_bits(), 0.0f64.to_bits());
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
