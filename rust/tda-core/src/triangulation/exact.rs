//! Exact signs the order-k mosaic needs besides the triangulation (its exact
//! fallback and its side tests), following Geogram's conventions
//! (BSD-3-Clause; see THIRD_PARTY_LICENSES.md):
//!
//! * [`side4_3d`]: Geogram's `PCK::side4_3d`, the unlifted in-sphere
//!   determinant, exact and unperturbed (0 on five cospherical points);
//! * [`side4_3d_sos`] and [`in_sphere_3d_sos`]: `side4_3d_exact_SOS` and
//!   `PCK::in_sphere_3d_SOS` (= -side4), with Geogram's 3D Simulation of
//!   Simplicity (the rule of `predicates::side4h_sos` on the heights
//!   |p_i|^2, a consistent perturbation);
//! * [`dot_diff_sign`]: the sign of (b - a) . (c - a);
//! * [`circumcentre_side_sign`]: the sign of the degree-6 polynomial 2 det^2
//!   minus G (see [`circumcentre_side_sign`]).
//!
//! Every sign is exact (expansion arithmetic); the in-sphere tests first try
//! a floating-point filter with a proven bound. Exact signs do not depend on
//! how the polynomial is evaluated, so they equal Geogram's wherever
//! Geogram's arithmetic stayed in range. The exact paths scale the
//! differences by a power of two first, which keeps every sign and widens
//! that range (see `scaled_to_exact_range` in `mod.rs` for why that is
//! exact).

use super::expansion::Expansion;

/// Unit roundoff of a double, 2^-53.
const U: f64 = 1.1102230246251565e-16;

/// Shewchuk's orient3d stage-A bound, (7 + 56 u) u.
const O3D_ERRBOUND: f64 = (7.0 + 56.0 * U) * U;

/// Bound for the side4 determinant r: 32 u times its permanent. Each monomial
/// carries at most 17 rounding factors: |a_i|^2 contributes 5 (its two
/// difference factors, the square and two additions), the 3x3 determinant
/// Delta_k 8 (three differences, the 2x2 product and subtraction, the product
/// by a first-column entry, two additions), then the product Delta_k |a_k|^2
/// (1) and the three additions of r (3). So the error is below gamma_17 P
/// with P the permanent of the exact entries; the computed permanent
/// underestimates P by at most a factor (1 - gamma_17), and 32 u covers both
/// with margin.
const SIDE4_ERRBOUND: f64 = 32.0 * U;

const TINY: f64 = 1e-200;

#[inline]
fn sgn(x: f64) -> i32 {
    if x > 0.0 {
        1
    } else if x < 0.0 {
        -1
    } else {
        0
    }
}

/// The filter of [`side4_3d`]: `Some(sign)` when certified.
pub(crate) fn side4_filter(p: [&[f64; 3]; 5]) -> Option<i32> {
    let mut a = [[0.0f64; 4]; 4];
    let mut pa4 = [0.0f64; 4];
    for i in 0..4 {
        for d in 0..3 {
            a[i][d] = p[i + 1][d] - p[0][d];
        }
        let sq = a[i][0] * a[i][0] + a[i][1] * a[i][1] + a[i][2] * a[i][2];
        a[i][3] = -sq;
        pa4[i] = sq;
    }
    let m2 = |r: usize, s: usize| {
        let x = a[r][1] * a[s][2];
        let y = a[r][2] * a[s][1];
        (x - y, x.abs() + y.abs())
    };
    let (m01, pm01) = m2(0, 1);
    let (m02, pm02) = m2(0, 2);
    let (m03, pm03) = m2(0, 3);
    let (m12, pm12) = m2(1, 2);
    let (m13, pm13) = m2(1, 3);
    let (m23, pm23) = m2(2, 3);
    let d1 = a[1][0] * m23 - a[2][0] * m13 + a[3][0] * m12;
    let d2 = a[0][0] * m23 - a[2][0] * m03 + a[3][0] * m02;
    let d3 = a[0][0] * m13 - a[1][0] * m03 + a[3][0] * m01;
    let d4 = a[0][0] * m12 - a[1][0] * m02 + a[2][0] * m01;
    let pd1 = a[1][0].abs() * pm23 + a[2][0].abs() * pm13 + a[3][0].abs() * pm12;
    let pd2 = a[0][0].abs() * pm23 + a[2][0].abs() * pm03 + a[3][0].abs() * pm02;
    let pd3 = a[0][0].abs() * pm13 + a[1][0].abs() * pm03 + a[3][0].abs() * pm01;
    let pd4 = a[0][0].abs() * pm12 + a[1][0].abs() * pm02 + a[2][0].abs() * pm01;
    let r = d1 * a[0][3] - d2 * a[1][3] + d3 * a[2][3] - d4 * a[3][3];
    let pr = pd1 * pa4[0] + pd2 * pa4[1] + pd3 * pa4[2] + pd4 * pa4[3];
    if !(pr.is_finite() && pd4.is_finite()) || pd4 <= TINY || pr <= TINY {
        return None;
    }
    let b4 = O3D_ERRBOUND * pd4;
    let br = SIDE4_ERRBOUND * pr;
    if (d4 > b4 || -d4 > b4) && (r > br || -r > br) {
        return Some(sgn(d4) * sgn(r));
    }
    None
}

/// The exact differences q - p0 as expansions, all times one power of two
/// that brings the largest into [1, 2).
fn scaled_differences<const N: usize>(p0: &[f64; 3], q: [&[f64; 3]; N]) -> [[Expansion; 3]; N] {
    let mut big = 0.0f64;
    for x in &q {
        for d in 0..3 {
            big = big.max((x[d] - p0[d]).abs());
        }
    }
    let s = if big > 0.0 && big.is_finite() {
        let e = ((big.to_bits() >> 52) & 0x7ff) as i32 - 1023;
        (-e).clamp(-1000, 1000)
    } else {
        0
    };
    q.map(|x| {
        [0, 1, 2].map(|d| {
            let e = Expansion::diff(x[d], p0[d]);
            if s == 0 {
                e
            } else {
                e.times_pow2(s)
            }
        })
    })
}

fn det3(a: &[Expansion; 3], b: &[Expansion; 3], c: &[Expansion; 3]) -> Expansion {
    let m1 = b[1].mul(&c[2]).sub(&b[2].mul(&c[1]));
    let m2 = a[1].mul(&c[2]).sub(&a[2].mul(&c[1]));
    let m3 = a[1].mul(&b[2]).sub(&a[2].mul(&b[1]));
    a[0].mul(&m1).sub(&b[0].mul(&m2)).add(&c[0].mul(&m3))
}

fn dot(a: &[Expansion; 3], b: &[Expansion; 3]) -> Expansion {
    a[0].mul(&b[0]).add(&a[1].mul(&b[1])).add(&a[2].mul(&b[2]))
}

/// Delta1..Delta4 and r of Geogram's `side4_3d_exact_SOS`: a_i = p_i - p0,
/// a_i4 = -|a_i|^2, Delta_k the 3x3 determinant of the a_i without row k,
/// r = Delta1 a14 - Delta2 a24 + Delta3 a34 - Delta4 a44 (all times one
/// positive power of two).
fn side4_terms(p: [&[f64; 3]; 5]) -> ([Expansion; 4], Expansion) {
    let a = scaled_differences(p[0], [p[1], p[2], p[3], p[4]]);
    let d = [
        det3(&a[1], &a[2], &a[3]),
        det3(&a[0], &a[2], &a[3]),
        det3(&a[0], &a[1], &a[3]),
        det3(&a[0], &a[1], &a[2]),
    ];
    let a4: Vec<Expansion> =
        memory_phase::capacity_collect!(a.iter().map(|ai| dot(ai, ai).negate()));
    let r = d[0]
        .mul(&a4[0])
        .sub(&d[1].mul(&a4[1]))
        .add(&d[2].mul(&a4[2]))
        .sub(&d[3].mul(&a4[3]));
    (d, r)
}

/// Geogram's `PCK::side4_3d(p0, .., p4)`: sign(Delta4) sign(r), exact and
/// unperturbed. Positive when p4 is strictly outside the sphere through
/// p0..p3, negative inside, 0 on it; 0 also when p0..p3 are coplanar (Geogram
/// asserts against that; its callers test the orientation first).
pub fn side4_3d(p: [&[f64; 3]; 5]) -> i32 {
    if let Some(s) = side4_filter(p) {
        return s;
    }
    let (d, r) = side4_terms(p);
    d[3].sign() * r.sign()
}

/// Geogram's `side4_3d_exact_SOS` with the symbolic perturbation: `idx` are
/// the priorities of p0..p4 (a smaller index is perturbed more; Geogram's
/// address order, i.e. the index of the point in its array). Never 0 when
/// p0..p3 are not coplanar.
pub fn side4_3d_sos(p: [&[f64; 3]; 5], idx: [u32; 5]) -> i32 {
    if let Some(s) = side4_filter(p) {
        return s;
    }
    let (d, r) = side4_terms(p);
    let s4 = d[3].sign();
    if s4 == 0 {
        return 0;
    }
    if r.sign() != 0 {
        return s4 * r.sign();
    }
    let mut order = [0usize, 1, 2, 3, 4];
    order.sort_by_key(|&k| idx[k]);
    for k in order {
        let s = match k {
            0 => d[1].sub(&d[0]).add(&d[3].sub(&d[2])).sign(),
            1 => d[0].sign(),
            2 => -d[1].sign(),
            3 => d[2].sign(),
            _ => break,
        };
        if s != 0 {
            return s4 * s;
        }
    }
    // Site 4 is in the permutation and decides with sign -1.
    -1
}

/// Geogram's `PCK::in_sphere_3d_SOS(p0, .., p4)` = -[`side4_3d_sos`]:
/// positive when p4 is inside the sphere through p0..p3 after the
/// perturbation. Geogram's filter assumes p0..p3 positively oriented, and
/// its callers ensure that; this function does not need it.
pub fn in_sphere_3d_sos(p: [&[f64; 3]; 5], idx: [u32; 5]) -> i32 {
    -side4_3d_sos(p, idx)
}

/// The exact sign of (b - a) . (c - a).
pub fn dot_diff_sign(a: &[f64; 3], b: &[f64; 3], c: &[f64; 3]) -> i32 {
    let [u, v] = scaled_differences(a, [b, c]);
    dot(&u, &v).sign()
}

/// The exact sign of 2 det^2 - G, the order-k Delaunay mosaic's circumcentre side test:
/// with u_i = q_{i+1} - q0, w0 = u1 x u2, w1 = u2 x u0, w2 = u0 x u1, n =
/// w0 + w1 + w2, det = u0 . w0 and G = sum_i |u_i|^2 (w_i . n). (A positive
/// power-of-two scale of the u_i multiplies the polynomial by a positive
/// power of two.)
pub fn circumcentre_side_sign(q0: &[f64; 3], q1: &[f64; 3], q2: &[f64; 3], q3: &[f64; 3]) -> i32 {
    let u = scaled_differences(q0, [q1, q2, q3]);
    let cross = |a: &[Expansion; 3], b: &[Expansion; 3]| {
        [
            a[1].mul(&b[2]).sub(&a[2].mul(&b[1])),
            a[2].mul(&b[0]).sub(&a[0].mul(&b[2])),
            a[0].mul(&b[1]).sub(&a[1].mul(&b[0])),
        ]
    };
    let w = [
        cross(&u[1], &u[2]),
        cross(&u[2], &u[0]),
        cross(&u[0], &u[1]),
    ];
    let n = [0, 1, 2].map(|d| w[0][d].add(&w[1][d]).add(&w[2][d]));
    let det = dot(&u[0], &w[0]);
    let mut total = det.mul(&det).scale(2.0);
    for i in 0..3 {
        total = total.sub(&dot(&u[i], &u[i]).mul(&dot(&w[i], &n)));
    }
    total.sign()
}

/// Checks that every sign of this module is exact on differences of
/// `points` (`[x, y, z]` per point; the order-k Delaunay mosaic passes its centred
/// points once per call): an `InvalidInput` error names the range otherwise.
///
/// Why this suffices. Each function scales the differences of its points by
/// one power of two 2^s that brings the largest into [1, 2), and evaluates a
/// polynomial of degree at most 6 in the scaled differences (the
/// circumcentre side test; side4 has degree 5, the orientation 3, the dot
/// product 2) in expansion arithmetic.
/// - Overflow: with every |coordinate| below 2^1021 the differences are
///   finite and below 2^1022; after scaling they are below 2, so every
///   intermediate of a degree-6 polynomial with these few terms is far below
///   2^996 (the split's limit).
/// - Underflow: every expansion component is a multiple of the product of
///   the lowest set bits of its factors, and a product of two components is
///   exact while that product is at least 2^-1074. A difference of two
///   coordinates is a multiple of 2^l, l the smallest lowest set bit among
///   the nonzero coordinates; the largest difference of a call is below
///   2^(e+2), e = floor(log2 of the largest |coordinate|), so s >= -(e + 2)
///   (the clamp at -1000 only applies when e > 998, where the scaled
///   differences stay below 2^25 and nothing overflows), and every scaled
///   difference is a multiple of 2^(l - e - 2). Six factors: exact if
///   6 (l - e - 2) >= -1074, i.e. l >= e - 177.
///
/// The bound is sufficient, not tight: it takes the finest bit of the whole
/// cloud and the largest coordinate together, as if both met in one call.
pub fn check_exact_range(points: &[f64]) -> Result<(), crate::Error> {
    let refuse = |why: String| {
        Err(crate::Error::InvalidInput(format!(
            "input outside the range of the exact predicates: {why}"
        )))
    };
    let mut largest = 0.0f64;
    let mut finest = i32::MAX;
    for &x in points {
        if !x.is_finite() {
            return refuse("a coordinate is not finite".into());
        }
        largest = largest.max(x.abs());
        if x != 0.0 {
            finest = finest.min(super::lowest_bit(x));
        }
    }
    if largest == 0.0 {
        return Ok(());
    }
    let e = super::exponent(largest);
    if e >= 1021 {
        return refuse(format!(
            "a centred coordinate reaches 2^{e} (the limit is 2^1021)"
        ));
    }
    if finest < e - 177 {
        return refuse(format!(
            "the coordinates' lowest set bit 2^{finest} lies more than 2^177 below their largest \
             magnitude 2^{e}, so degree-6 exact signs could underflow"
        ));
    }
    Ok(())
}

/// The exact sign of det[p1 - p0; p2 - p0; p3 - p0] (Geogram's
/// `PCK::orient_3d`), on the scaled differences: the same sign as
/// [`super::predicates::orient3d`], without its range limits (that one
/// works on the raw coordinates, which the triangulations scale first).
/// Exact on points that pass [`check_exact_range`].
pub fn orient3d(p: [&[f64; 3]; 4]) -> i32 {
    let u = scaled_differences(p[0], [p[1], p[2], p[3]]);
    det3(&u[0], &u[1], &u[2]).sign()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::triangulation::predicates::reference;

    struct Rng(u64);
    impl Rng {
        fn bits(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        fn next(&mut self) -> f64 {
            (self.bits() >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    #[test]
    fn side4_is_the_lifted_test_with_exact_heights() {
        // side4_3d must equal the lifted test with the exact heights |p|^2,
        // perturbed or not.
        let mut rng = Rng(424_242);
        let mut ties = 0;
        for i in 0..100_000 {
            let mut p = [[0.0f64; 3]; 5];
            for x in &mut p {
                for d in 0..3 {
                    x[d] = (rng.bits() % 5) as f64 - 2.0 + if i % 7 == 0 { 0.5 } else { 0.0 };
                }
            }
            let r = [&p[0], &p[1], &p[2], &p[3], &p[4]];
            if reference::orient3d(r[0], r[1], r[2], r[3]) == 0 || p[1..].contains(&p[0]) {
                continue;
            }
            let want = reference::side4h(r, [0.0; 5]);
            ties += usize::from(want == 0);
            assert_eq!(side4_3d(r), want, "case {i}");
            let mut idx = [0u32, 1, 2, 3, 4];
            for k in (1..5).rev() {
                idx.swap(k, (rng.bits() % (k as u64 + 1)) as usize);
            }
            if p.iter()
                .enumerate()
                .all(|(a, x)| p.iter().skip(a + 1).all(|y| y != x))
            {
                assert_eq!(
                    side4_3d_sos(r, idx),
                    reference::side4h_sos(r, [0.0; 5], idx, super::super::predicates::Tie::Lower),
                    "case {i}"
                );
                assert_eq!(in_sphere_3d_sos(r, idx), -side4_3d_sos(r, idx));
            }
        }
        assert!(ties > 1000, "{ties} ties");
    }

    #[test]
    fn side4_filter_agrees_with_exact_near_cospherical() {
        let mut rng = Rng(77_777);
        let mut certified = 0;
        for i in 0..200_000 {
            let mut p = [[0.0f64; 3]; 5];
            for x in &mut p {
                let z = 2.0 * rng.next() - 1.0;
                let phi = std::f64::consts::TAU * rng.next();
                let r = (1.0 - z * z).sqrt();
                *x = [r * phi.cos() + 3.0, r * phi.sin() - 1.0, z + 0.5];
            }
            // p4 on the sphere up to rounding, or off it by 1e-14 or 1e-7.
            match i % 3 {
                0 => p[4][0] += (rng.next() - 0.5) * 1e-14,
                1 => p[4][0] += (rng.next() - 0.5) * 1e-7,
                _ => {}
            }
            let r = [&p[0], &p[1], &p[2], &p[3], &p[4]];
            if let Some(s) = side4_filter(r) {
                certified += 1;
                let (d, rr) = side4_terms(r);
                assert_eq!(s, d[3].sign() * rr.sign(), "case {i}");
            }
        }
        assert!(certified > 1000);
    }

    #[test]
    fn in_sphere_sign_convention() {
        let p0 = [0.0, 0.0, 0.0];
        let p1 = [1.0, 0.0, 0.0];
        let p2 = [0.0, 1.0, 0.0];
        let p3 = [0.0, 0.0, 1.0];
        let inside = [0.25, 0.25, 0.25];
        let outside = [3.0, 3.0, 3.0];
        let on = [1.0, 1.0, 1.0];
        assert_eq!(side4_3d([&p0, &p1, &p2, &p3, &inside]), -1);
        assert_eq!(side4_3d([&p0, &p1, &p2, &p3, &outside]), 1);
        assert_eq!(side4_3d([&p0, &p1, &p2, &p3, &on]), 0);
        assert_eq!(
            in_sphere_3d_sos([&p0, &p1, &p2, &p3, &inside], [0, 1, 2, 3, 4]),
            1
        );
        assert_ne!(
            in_sphere_3d_sos([&p0, &p1, &p2, &p3, &on], [0, 1, 2, 3, 4]),
            0
        );
        // the orientation does not matter
        assert_eq!(side4_3d([&p1, &p0, &p2, &p3, &inside]), -1);
    }

    #[test]
    fn dot_and_circumcentre_signs_are_exact() {
        let o = [0.0, 0.0, 0.0];
        let x = [1.0, 0.0, 0.0];
        let y = [0.0, 1.0, 0.0];
        assert_eq!(dot_diff_sign(&o, &x, &y), 0);
        assert_eq!(dot_diff_sign(&x, &o, &y), 1);
        assert_eq!(dot_diff_sign(&x, &o, &[2.0, 0.0, 0.0]), -1);
        // A regular-ish tetrahedron's circumcentre is inside: positive; the
        // formula's double evaluation agrees far from ties.
        let mut rng = Rng(1234);
        let mut both = 0;
        // The origin and three identical points have zero determinant
        // and zero numerator. Only the exact path can decide this tie.
        let tie = vec![o; 4];
        assert_eq!(sgn(-0.0), 0);
        let random = (0..20_000).map(|_| {
            (0..4)
                .map(|_| [rng.next(), rng.next(), rng.next()])
                .collect::<Vec<_>>()
        });
        // The equatorial face contains the centre of the unit sphere.
        // The determinant is nonzero, but the exact side sign is zero.
        let equator = vec![[0., 0., 1.], [1., 0., 0.], [0., 1., 0.], [-1., 0., 0.]];
        assert_eq!(
            circumcentre_side_sign(&equator[0], &equator[1], &equator[2], &equator[3]),
            0
        );
        for q in random.chain([tie, equator]) {
            let s = circumcentre_side_sign(&q[0], &q[1], &q[2], &q[3]);
            // The double evaluation of the circumcentre side test.
            let u: Vec<[f64; 3]> = (1..4)
                .map(|i| [0, 1, 2].map(|d| q[i][d] - q[0][d]))
                .collect();
            let cross = |a: &[f64; 3], b: &[f64; 3]| {
                [
                    a[1] * b[2] - a[2] * b[1],
                    a[2] * b[0] - a[0] * b[2],
                    a[0] * b[1] - a[1] * b[0],
                ]
            };
            let dotf = |a: &[f64; 3], b: &[f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
            let w = [
                cross(&u[1], &u[2]),
                cross(&u[2], &u[0]),
                cross(&u[0], &u[1]),
            ];
            let n = [0, 1, 2].map(|d| w[0][d] + w[1][d] + w[2][d]);
            let det = dotf(&u[0], &w[0]);
            let (mut g, mut mag) = (0.0, 0.0);
            for i in 0..3 {
                let t = dotf(&u[i], &u[i]) * dotf(&w[i], &n);
                g += t;
                mag += f64::abs(t);
            }
            let value = 2.0 * det * det - g;
            if value.abs() > 1e-9 * (2.0 * det * det + mag) {
                assert_eq!(s, sgn(value));
                both += 1;
            } else if mag == 0.0 && det == 0.0 {
                assert_eq!(s, 0);
            }
        }
        assert!(both > 10_000);
        // The corner tetrahedron of the unit cube: its circumcentre
        // (0.5, 0.5, 0.5) is beyond the face x + y + z = 1 from the origin.
        assert_ne!(circumcentre_side_sign(&o, &x, &y, &[0.0, 0.0, 1.0]), 0);
    }

    // ---- the range of the exact signs -----------------------------------

    fn flat(points: &[[f64; 3]]) -> Vec<f64> {
        points.iter().flatten().copied().collect()
    }

    /// Runs `case(a)` for a = 0, step, .. last: each either is refused by
    /// `check_exact_range` or gives `want`; accepted at least up to
    /// `accepted_to`, and once refused, refused for every larger a.
    fn sweep(
        what: &str,
        last: i32,
        accepted_to: i32,
        case: impl Fn(i32) -> (Vec<[f64; 3]>, i32, i32),
    ) -> i32 {
        let mut refused_from = None;
        for a in (0..=last).step_by(2) {
            let (points, got, want) = case(a);
            match check_exact_range(&flat(&points)) {
                Ok(()) => {
                    assert_eq!(got, want, "{what}: a = {a}: a wrong sign was accepted");
                    assert!(
                        refused_from.is_none(),
                        "{what}: refused before a = {a}, accepted at it"
                    );
                }
                Err(error) => {
                    assert_eq!(error, crate::Error::InvalidInput(format!(
                        "input outside the range of the exact predicates: the coordinates' lowest set bit 2^-{a} lies more than 2^177 below their largest magnitude 2^0, so degree-6 exact signs could underflow"
                    )), "{what}");
                    refused_from.get_or_insert(a);
                }
            }
        }
        assert_eq!(
            refused_from,
            Some(178),
            "{what}: first even exponent beyond 177, tested through {last}"
        );
        let r = refused_from.unwrap();
        assert!(r > accepted_to, "{what}: refused already at a = {r}");
        r
    }

    #[test]
    fn dot_products_below_the_double_range_are_refused() {
        // (b - a) . (c - a) = 2^-2a exactly, so the sign is +1 for every a;
        // from a = 538 the product underflows and the computed sign is 0.
        sweep("dot", 600, 60, |a| {
            let t = 2f64.powi(-a);
            let p = [[0.0, 0.0, 0.0], [1.0, t, 0.0], [0.0, t, 0.0]];
            (p.to_vec(), dot_diff_sign(&p[0], &p[1], &p[2]), 1)
        });
    }

    #[test]
    fn in_sphere_and_circumcentre_signs_at_the_edge_of_the_range() {
        // Four points of the unit sphere and a fifth at (2^-a, -1, 0), off
        // the sphere by 2^-2a outward: side4 is +1 for every a. The
        // circumcentre side polynomial of four points, one coordinate moved
        // by 2^-a: its sign at a = infinity is not 0, and a perturbation of
        // 2^-60 or less cannot change it.
        let sphere = |a: i32| {
            let t = 2f64.powi(-a);
            [
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [-1.0, 0.0, 0.0],
                [0.0, 0.0, 1.0],
                [t, -1.0, 0.0],
            ]
        };
        sweep("side4", 600, 60, |a| {
            let p = sphere(a);
            let r = [&p[0], &p[1], &p[2], &p[3], &p[4]];
            (p.to_vec(), side4_3d(r), 1)
        });
        let q = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ];
        let base = circumcentre_side_sign(&q[0], &q[1], &q[2], &q[3]);
        assert_ne!(base, 0);
        sweep("circumcentre", 400, 60, |a| {
            let mut p = q;
            p[3][0] = if a < 60 { 0.0 } else { 2f64.powi(-a) };
            (
                p.to_vec(),
                circumcentre_side_sign(&p[0], &p[1], &p[2], &p[3]),
                base,
            )
        });
    }

    #[test]
    fn tiny_differences_are_scaled_without_overflow() {
        // Review 17, K2: differences near 1e-300 need a scale near 2^997, and
        // splitting that factor overflowed (NaN: test builds stopped on the
        // sign guard, release builds read the sign as -1).
        // (b - a) . (c - a) = (0, -1e-300, 0) . (0, -1e-300, 1e-300) = 1e-600.
        let a = [1.0, 1e-300, 0.0];
        let b = [1.0, 0.0, 0.0];
        let c = [1.0, 0.0, 1e-300];
        assert_eq!(dot_diff_sign(&a, &b, &c), 1);
    }

    #[test]
    fn orientation_is_exact_up_to_the_largest_coordinates() {
        // A tetrahedron scaled by 2^k: a power-of-two scale keeps the sign.
        // The unscaled exact orient3d overflows from about 2^340.
        let t = [
            [0.25, -0.5, 0.125],
            [1.0, 0.0, -0.25],
            [0.0, 0.75, 0.5],
            [-0.5, 0.25, 1.0],
        ];
        let want = orient3d([&t[0], &t[1], &t[2], &t[3]]);
        assert_ne!(want, 0);
        for k in [-1000, -500, 0, 300, 340, 400, 700, 1000, 1020] {
            let p = t.map(|x| x.map(|c| c * 2f64.powi(k)));
            check_exact_range(&flat(&p)).unwrap();
            assert_eq!(orient3d([&p[0], &p[1], &p[2], &p[3]]), want, "2^{k}");
        }
        // Coordinates whose differences overflow are refused.
        let p = [
            [f64::MAX, 0.0, 0.0],
            [-f64::MAX, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ];
        assert!(check_exact_range(&flat(&p)).is_err());
        assert!(check_exact_range(&[0.0, f64::NAN, 0.0]).is_err());
    }
}

#[test]
fn coplanar_base_contracts() {
    assert_eq!(side4_3d_sos([&[0.; 3]; 5], [0, 1, 2, 3, 4]), 0);
}
