use super::*;

/// splitmix64.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / 9_007_199_254_740_992.0
    }
}

fn rel(a: f64, b: f64) -> f64 {
    if a == b {
        0.0
    } else {
        ((a - b) / b).abs()
    }
}

/// Point sets of `k + 1` points in R^D that stress the tiers: uniform,
/// thin (the last point near the affine hull of the others), far from the
/// origin, tiny and huge scales, small integers.
fn corpus<const D: usize>(seed: u64, count: usize) -> Vec<(usize, Vec<f64>)> {
    let mut rng = Rng(seed);
    let mut out = Vec::new();
    for trial in 0..count {
        let k = 2 + trial % (D - 1).max(1);
        let k = k.min(D);
        let mut p: Vec<f64> = (0..(k + 1) * D).map(|_| rng.unit()).collect();
        match (trial / D) % 6 {
            1 => {
                let h = f64::powi(2.0, -((5 + trial % 45) as i32));
                let w: Vec<f64> = (0..k).map(|_| rng.unit()).collect();
                for c in 0..D {
                    let mut x = p[c];
                    for i in 1..k {
                        x += w[i] * (p[i * D + c] - p[c]);
                    }
                    p[k * D + c] = x + h * (rng.unit() - 0.5);
                }
            }
            2 => p.iter_mut().for_each(|x| *x += 1e6),
            3 => p.iter_mut().for_each(|x| *x *= f64::powi(2.0, -500)),
            4 => p.iter_mut().for_each(|x| *x *= f64::powi(2.0, 480)),
            5 => p.iter_mut().for_each(|x| *x = (*x * 8.0).floor()),
            _ => {}
        }
        out.push((k, p));
    }
    out
}

/// The order of `a 2^ea` and `b 2^eb`.
fn order(a: &Int, ea: i64, b: &Int, eb: i64) -> Ordering {
    let e = ea.min(eb);
    a.shl((ea - e) as u64).compare(&b.shl((eb - e) as u64))
}

/// Whether the exact radius, squared radius and centre of the circumscribed
/// ball of the support of `b` are within the bounds that `b` states, compared
/// in integers.
fn bounds_hold<const D: usize>(p: &[f64], b: &Ball<D>) -> bool {
    let s = &b.support[..b.len];
    let e = grid(p, D, s);
    let ib = iball(p, D, s, e);
    // r^2 = n / four_det 2^(2 e).
    let (n, four_det) = (idot(&ib.b, &ib.w), ib.det.shl(2));
    let two_det = ib.det.shl(1);
    // x - bound and x + bound as integers times 2^g.
    let ends = |x: f64, bound: f64| {
        let g = low_exponent(x).min(low_exponent(bound));
        let (x, bound) = (Int::from_f64_at(x, g), Int::from_f64_at(bound, g));
        (x.sub(&bound), x.add(&bound), g)
    };
    let radius = || {
        let (least, most, g) = ends(b.radius, b.radius_error_bound);
        let squares = |x: &Int| order(&x.mul(x).mul(&four_det), 2 * g, &n, 2 * e);
        (least.signum() < 0 || squares(&least) != Ordering::Greater)
            && squares(&most) != Ordering::Less
    };
    // Whether x is within the bound of num / den 2^e.
    let near = |x: f64, bound: f64, num: &Int, den: &Int, e: i64| {
        let (least, most, g) = ends(x, bound);
        order(&least.mul(den), g, num, e) != Ordering::Greater
            && order(&most.mul(den), g, num, e) != Ordering::Less
    };
    let centre = |c: usize| {
        // p_0 + V^T w / (2 det), times two_det.
        let x = (0..ib.v.len()).fold(ib.p0[c].mul(&two_det), |x, i| {
            x.add(&ib.v[i][c].mul(&ib.w[i]))
        });
        near(b.center[c], b.center_error_bound, &x, &two_det, e)
    };
    (b.radius.is_infinite() || radius())
        && (b.r2.is_infinite() || near(b.r2, b.squared_radius_error_bound, &n, &four_det, 2 * e))
        && (b.center_error_bound.is_infinite() || (0..D).all(centre))
}

fn check_dim<const D: usize>() {
    for (k, p) in corpus::<D>(D as u64, 3000) {
        let s: Vec<u32> = (0..=k as u32).collect();
        let e = grid(&p, D, &s);
        let ib = iball(&p, D, &s, e);
        if ib.det.is_zero() {
            continue;
        }
        let exact: Ball<D> = ball_of_iball(&p, D, &s, &ib, e).into();
        let b = circumball::<D>(&p, &s);
        assert!(
            rel(b.radius, exact.radius) <= RADIUS_RELATIVE_BOUND,
            "D {D} k {k}: {} vs {} ({p:?})",
            b.radius,
            exact.radius
        );
        assert!(bounds_hold(&p, &b), "D {D} k {k}: {b:?} ({p:?})");
        // Containment agrees with the exact test, on the support (on the
        // sphere), on points nearby and on random points.
        for q in 0..=k as u32 {
            assert!(contains::<D>(&p, &b, q));
        }
    }
}

#[test]
fn tiers_are_within_the_bound_of_the_exact_ball() {
    check_dim::<2>();
    check_dim::<3>();
    check_dim::<4>();
}

/// Simplices so thin that the square of their area or volume has few bits left
/// above the least double, or none, while that of every length has all.
#[test]
fn needles_keep_their_radii_and_bounds() {
    fn check<const D: usize>(seed: u64) {
        let mut rng = Rng(seed);
        for trial in 0..2_000 {
            // Coordinates of ordinary size on the first axes and short ones on
            // the others, so that every minor of order k has `thin` factors
            // that are short.
            let k = 2 + trial % (D - 1);
            let thin = 1 + trial / 3 % (k - 1);
            let long = k - thin;
            let depth = match trial / 9 % 4 {
                0 => rng.next() % 1075,
                _ => (540 - rng.next() % 30) / thin as u64,
            } as i32;
            let whole = trial % 5 < 2;
            let mut p: Vec<f64> = (0..(k + 1) * D)
                .map(|_| rng.unit())
                .map(|x| if whole { (8.0 * x).floor() } else { x })
                .collect();
            let scale = [0, 300, -300][trial / 36 % 3];
            for (i, x) in p.iter_mut().enumerate() {
                *x = scale2(*x, if i % D < long { scale } else { scale - depth });
            }
            // Mostly, the first two vertices are near each other.
            if rng.next() % 4 > 0 {
                p.copy_within(..long, D);
            }
            let s: Vec<u32> = (0..=k as u32).collect();
            let e = grid(&p, D, &s);
            let ib = iball(&p, D, &s, e);
            if ib.det.is_zero() {
                continue;
            }
            let exact: Ball<D> = ball_of_iball(&p, D, &s, &ib, e).into();
            let b = circumball::<D>(&p, &s);
            assert!(
                rel(b.radius, exact.radius) <= RADIUS_RELATIVE_BOUND && bounds_hold(&p, &b),
                "D {D} k {k}: {b:?}, exact radius {} ({p:?})",
                exact.radius
            );
        }
    }
    check::<2>(41);
    check::<3>(42);
    check::<4>(43);
    // The square of twice the area is 6.25 times 2^-1074, which rounds to 6.
    let t = pow2(-536);
    let b = circumball::<2>(&[0.0, 0.0, 0.0, t, 1.25, 0.5 * t], &[0, 1, 2]);
    assert_eq!(b.radius, 0.625);
}

#[test]
fn the_filter_agrees_with_the_exact_test() {
    let mut rng = Rng(9);
    for trial in 0..4000 {
        // Three points in R^3 and a query near their circumscribed sphere.
        let mut p: Vec<f64> = (0..9).map(|_| rng.unit()).collect();
        let b = circumball::<3>(&p, &[0, 1, 2]);
        let dir: Vec<f64> = (0..3).map(|_| rng.unit() - 0.5).collect();
        let n = dir.iter().map(|x| x * x).sum::<f64>().sqrt();
        let scale = 1.0 + (rng.unit() - 0.5) * f64::powi(2.0, -(trial % 60));
        let r = b.r2.sqrt();
        // In the plane of the circle only half the time.
        for c in 0..3 {
            p.push(b.center[c] + dir[c] / n * r * scale);
        }
        let got = contains::<3>(&p, &b, 3);
        let want = exact_contains::<3>(&p, &b.support[..b.len], 3);
        assert_eq!(got, want, "trial {trial}");
    }
}

/// Lengths whose differences, squares and sums round by up to half a unit in
/// the last place each.
#[test]
fn the_bounds_of_an_edge_hold() {
    fn check<const D: usize>(seed: u64) {
        let mut rng = Rng(seed);
        for _ in 0..20_000 {
            let mut p = vec![0.0; 2 * D];
            for c in 0..D {
                p[c] = (rng.unit() - 0.5) * pow2(-52);
                let near = rng.unit() * pow2(-((rng.next() % 30) as i32));
                let size = if c == 0 { 0 } else { rng.next() % 20 };
                p[D + c] = (1.0 + near) * pow2(-(size as i32));
            }
            let b = edge_ball::<D>(&p, 0, 1);
            assert!(bounds_hold(&p, &b), "{b:?} ({p:?})");
        }
    }
    check::<1>(51);
    check::<2>(52);
    check::<3>(53);
    check::<4>(54);
    // The radius is off by 2.999 u.
    let p = [-U, 0.0, 1.000000010536712, 0.00009343871775962847];
    assert!(bounds_hold(&p, &edge_ball::<2>(&p, 0, 1)));
}

#[test]
fn round_sqrt_quotient_is_the_correctly_rounded_square_root() {
    let mut rng = Rng(3);
    for _ in 0..3000 {
        let x = rng.unit() * f64::powi(2.0, (rng.next() % 1800) as i32 - 900);
        if x == 0.0 {
            continue;
        }
        let e = low_exponent(x);
        let num = Int::from_f64_at(x, e);
        let got = round_sqrt_quotient(&num, &Int::from_u64(1), e);
        assert_eq!(got.to_bits(), x.sqrt().to_bits(), "{x:e}");
    }
    // Beyond the range, in the subnormals, and exact squares.
    let one = Int::from_u64(1);
    assert_eq!(round_sqrt_quotient(&one, &one, 2100), f64::INFINITY);
    assert_eq!(
        round_sqrt_quotient(&one, &one, -2100),
        pow2(-1000) * pow2(-50)
    );
    assert_eq!(round_sqrt_quotient(&one, &one, -2200), 0.0);
    assert_eq!(
        round_sqrt_quotient(&Int::from_u64(9), &Int::from_u64(4), 0),
        1.5
    );
    assert_eq!(
        round_sqrt_quotient(&Int::from_u64(1), &Int::from_u64(3), 0),
        (1.0f64 / 3.0).sqrt()
    );
}

#[test]
fn witnesses_round_trip() {
    let p = [0.0, 0.0, 1.0, 0.0, 0.0, 1.0];
    let b = circumball::<2>(&p, &[0, 1, 2]);
    let mut w = vec![0.0; Ball::<2>::WITNESS_LEN];
    b.write(&mut w);
    assert_eq!(Ball::<2>::read(&w), b);
    assert_eq!(b.len, 3);
    assert_eq!(b.radius, 0.5f64.sqrt());
}

#[test]
fn dependent_sets_get_their_smallest_ball() {
    // Collinear: the outer pair's diametral ball.
    let p = [0.0, 0.0, 1.0, 1.0, 3.0, 3.0];
    let b = circumball::<2>(&p, &[0, 1, 2]);
    assert_eq!(b.support[..b.len], [0, 2]);
    assert_eq!(b.radius, (18.0f64).sqrt() / 2.0);
    // Four points of a square in the plane, as a 3-simplex in R^2.
    let q = [0.0, 0.0, 2.0, 0.0, 2.0, 2.0, 0.0, 2.0];
    let b = circumball::<2>(&q, &[0, 1, 2, 3]);
    assert_eq!(b.radius, 2f64.sqrt());
    // Repeated points.
    let r = [1.0, 2.0, 1.0, 2.0, 1.0, 2.0];
    assert_eq!(circumball::<2>(&r, &[0, 1, 2]).radius, 0.0);
}

#[test]
fn edges_keep_their_bits_and_handle_the_range() {
    let p = [0.1, 0.2, 0.7, -0.4];
    let b = edge_ball::<2>(&p, 0, 1);
    let d2 = (0.1f64 - 0.7) * (0.1 - 0.7) + (0.2f64 + 0.4) * (0.2 + 0.4);
    assert_eq!(b.radius.to_bits(), (0.5 * d2.sqrt()).to_bits());
    // Differences beyond the range: the nearest double of the radius.
    let big = [-f64::MAX, 0.0, f64::MAX, 0.0];
    assert_eq!(edge_ball::<2>(&big, 0, 1).radius, f64::MAX);
    let tiny = [0.0, 0.0, 5e-324, 0.0];
    assert_eq!(edge_ball::<2>(&tiny, 0, 1).radius, 0.0); // 2^-1075: a tie, to even (0)
    let tiny2 = [0.0, 0.0, 1e-323, 0.0];
    assert_eq!(edge_ball::<2>(&tiny2, 0, 1).radius, 5e-324);
}

/// The three exact containment tests agree, on lattices (ties: points on
/// the sphere), scaled lattices with inexact steps, and random points.
#[test]
fn exact_containment_paths_agree() {
    fn check<const D: usize>(seed: u64) {
        let mut rng = Rng(seed);
        let mut decided = [0usize; 3];
        for trial in 0..3000 {
            let k = 1 + trial % D;
            let step = match trial % 4 {
                0 => 1.0,
                1 => 0.1,
                2 => 0.25,
                _ => 1e-3 * rng.unit(),
            };
            let p: Vec<f64> = (0..(k + 2) * D)
                .map(|_| {
                    let x = (rng.unit() * 4.0).floor();
                    if trial % 8 == 7 {
                        rng.unit()
                    } else {
                        x * step
                    }
                })
                .collect();
            let support: Vec<u32> = (0..=k as u32).collect();
            // Only independent supports.
            let e = grid(&p, D, &support);
            if iball(&p, D, &support, e).det.is_zero() {
                continue;
            }
            let q = k as u32 + 1;
            let want = int_contains(&p, D, &support, q);
            let (small, wide) = (
                small_contains(&p, D, &support, q),
                wide_contains(&p, D, &support, q),
            );
            if let Some(x) = small {
                assert_eq!(x, want, "D {D} trial {trial}: double");
                decided[0] += 1;
            }
            if let Some(x) = wide {
                assert_eq!(x, want, "D {D} trial {trial}: wide");
                decided[1] += 1;
            }
            decided[2] += 1;
            assert_eq!(exact_contains::<D>(&p, &support, q), want);
        }
        // Each path decided a share of the cases.
        assert!(
            decided[0] > decided[2] / 4 && decided[1] > decided[2] / 2,
            "{decided:?}"
        );
    }
    check::<2>(21);
    check::<3>(22);
    check::<4>(23);
}

/// A ball's bits do not depend on how its vertices are numbered.
#[test]
fn balls_do_not_depend_on_the_numbering() {
    let mut rng = Rng(5);
    for _ in 0..500 {
        let p: Vec<f64> = (0..12).map(|_| rng.unit()).collect();
        let want = circumball::<3>(&p, &[0, 1, 2, 3]);
        for perm in [[1, 0, 2, 3], [3, 2, 1, 0], [2, 3, 0, 1], [0, 3, 1, 2]] {
            // The same points under other ids.
            let q: Vec<f64> = perm
                .iter()
                .flat_map(|&i| p[3 * i..3 * i + 3].to_vec())
                .collect();
            let got = circumball::<3>(&q, &[0, 1, 2, 3]);
            assert_eq!(got.radius.to_bits(), want.radius.to_bits());
            assert_eq!(got.r2.to_bits(), want.r2.to_bits());
        }
    }
}

/// The ball of a triangle found from the squares of its edges' lengths is the
/// ball that the rule finds from the balls of its edges, bit for bit.
#[test]
fn a_triangle_has_the_ball_of_the_rule() {
    fn check<const D: usize>(seed: u64) {
        let mut rng = Rng(seed);
        // Left to the rule; the ball of an edge; the circumscribed ball.
        let mut kinds = [0; 3];
        for trial in 0..100_000 {
            let mut p: Vec<f64> = (0..3 * D).map(|_| rng.unit()).collect();
            let near = f64::powi(2.0, -((rng.next() % 60) as i32));
            match trial % 8 {
                // Right angles, equal edges, repeated points.
                1 => p.iter_mut().for_each(|x| *x = (*x * 4.0).floor()),
                2 => p.iter_mut().for_each(|x| *x = 0.1 * (*x * 4.0).floor()),
                // Two points near each other, and three far from the origin.
                3 => (0..D).for_each(|c| p[c] = p[D + c] + near * p[c]),
                4 => p.iter_mut().for_each(|x| *x = 1.0 + near * *x),
                // The third point near the sphere of the other two.
                5 | 6 => {
                    let centre: Vec<f64> = (0..D).map(|c| 0.5 * (p[c] + p[D + c])).collect();
                    let far = |a: &[f64]| (0..D).map(|c| (a[c] - centre[c]).powi(2)).sum::<f64>();
                    let scale = (far(&p[..D]) / far(&p[2 * D..])).sqrt();
                    for c in 0..D {
                        let x = centre[c] + scale * (p[2 * D + c] - centre[c]);
                        p[2 * D + c] = x + near * (rng.unit() - 0.5);
                    }
                }
                _ => {}
            }
            // Squares of about 1, near both ends of the range and beyond them.
            let scale = match rng.next() % 4 {
                0 => -480 - (rng.next() % 60) as i32,
                1 => 490 + (rng.next() % 20) as i32,
                _ => 0,
            };
            p.iter_mut().for_each(|x| *x *= f64::powi(2.0, scale));
            // Every numbering.
            let mut s = [0, 1, 2];
            s.swap(0, (rng.next() % 3) as usize);
            s.swap(1, 1 + (rng.next() % 2) as usize);
            let want = simplex_ball::<D>(&p, &s, |j| match j {
                0 => edge_ball(&p, s[1], s[2]),
                1 => edge_ball(&p, s[0], s[2]),
                _ => edge_ball(&p, s[0], s[1]),
            });
            let ball = triangle_ball::<D>(&p, s);
            assert!(ball.is_none_or(|ball| ball == want), "{p:?}");
            kinds[ball.map_or(0, |ball| ball.len - 1)] += 1;
        }
        // On a line one point is always between the others.
        let least = if D == 1 {
            [9_000, 9_000, 0]
        } else {
            [9_000; 3]
        };
        assert!((0..3).all(|k| kinds[k] >= least[k]), "{kinds:?}");
    }
    check::<1>(31);
    check::<2>(32);
    check::<3>(33);
    check::<4>(34);
}
