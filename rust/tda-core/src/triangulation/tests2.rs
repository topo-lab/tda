//! The 2D triangulation: brute-force certification, insertion-order
//! independence on cocircular lattices (and the order dependence Geogram's
//! tie rule gives the same code), and the wrapper's contract.
//!
//! A set of positively oriented triangles on sites S is the regular
//! triangulation of the perturbed weighted sites if (1) every site that is
//! not a vertex of a triangle is outside its orthocircle after the
//! perturbation (side3h < 0), (2) every interior edge is shared by two
//! triangles on opposite sides and every boundary edge has all sites on its
//! inner side or on its line, and (3) the areas add up to the hull's.

use super::delaunay2::{build, regular_triangulation_2d as raw_rt2};
use super::order::morton_order_2d;
use super::predicates::{Lift, Tie};
use super::predicates2::{orient2d, side3h_sos, TieRule};
use super::tests::{shuffled, Rng};
use super::*;
use std::collections::{BTreeSet, HashMap};

/// Planar sites `[u, v, 0, w]`, as the wrapper passes the plane z = 0.
fn sites(pts: &[[f64; 2]], w: &[f64]) -> Vec<[f64; 4]> {
    pts.iter()
        .zip(w)
        .map(|(p, &w)| [p[0], p[1], 0.0, w])
        .collect()
}

fn area2(a: &[f64; 2], b: &[f64; 2], c: &[f64; 2]) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

fn certify(pts: &[[f64; 2]], w: &[f64], tris: &[[u32; 3]]) {
    let q = sites(pts, w);
    let lift = Lift {
        weighted: w.iter().any(|&x| x != w[0]),
        tie: Tie::Lower,
        expansions: true,
    };
    for t in tris {
        let p = |i: usize| &pts[t[i] as usize];
        assert_eq!(orient2d(p(0), p(1), p(2)), 1, "triangle {t:?} not positive");
        for qi in 0..pts.len() as u32 {
            if t.contains(&qi) || t.iter().any(|&v| pts[v as usize] == pts[qi as usize]) {
                continue;
            }
            let s = side3h_sos(
                [p(0), p(1), p(2), &pts[qi as usize]],
                [
                    &q[t[0] as usize],
                    &q[t[1] as usize],
                    &q[t[2] as usize],
                    &q[qi as usize],
                ],
                [t[0], t[1], t[2], qi],
                None,
                TieRule::Consistent,
                lift,
            );
            assert_eq!(s, -1, "site {qi} in conflict with {t:?}");
        }
    }
    let mut edges: HashMap<[u32; 2], Vec<u32>> = HashMap::new();
    for t in tris {
        for k in 0..3 {
            let mut e = [t[(k + 1) % 3], t[(k + 2) % 3]];
            e.sort_unstable();
            edges.entry(e).or_default().push(t[k]);
        }
    }
    let mut hull_area2 = 0.0;
    let apex = pts[tris[0][0] as usize];
    for (e, opposite) in &edges {
        assert!(
            opposite.len() <= 2,
            "edge {e:?} in {} triangles",
            opposite.len()
        );
        let (a, b) = (&pts[e[0] as usize], &pts[e[1] as usize]);
        if opposite.len() == 2 {
            let s0 = orient2d(a, b, &pts[opposite[0] as usize]);
            let s1 = orient2d(a, b, &pts[opposite[1] as usize]);
            assert_eq!(s0 * s1, -1, "edge {e:?}: both triangles on one side");
        } else {
            let inner = orient2d(a, b, &pts[opposite[0] as usize]);
            assert_ne!(inner, 0);
            for q in pts {
                let s = orient2d(a, b, q);
                assert!(
                    s == 0 || s == inner,
                    "boundary edge {e:?} is not on the hull"
                );
            }
            hull_area2 += if inner > 0 {
                area2(&apex, a, b)
            } else {
                area2(&apex, b, a)
            };
        }
    }
    let total: f64 = tris
        .iter()
        .map(|t| {
            area2(
                &pts[t[0] as usize],
                &pts[t[1] as usize],
                &pts[t[2] as usize],
            )
        })
        .sum();
    assert!(
        (total - hull_area2).abs() <= 1e-9 * hull_area2.abs().max(1.0),
        "area {total} vs hull {hull_area2}"
    );
}

fn tri_set(tris: &[[u32; 3]]) -> BTreeSet<[u32; 3]> {
    tris.iter()
        .map(|t| {
            let mut s = *t;
            s.sort_unstable();
            s
        })
        .collect()
}

fn morton(pts: &[[f64; 2]]) -> Vec<u32> {
    let rows: Vec<f64> = pts.iter().flat_map(|p| [p[0], p[1], 0.0]).collect();
    morton_order_2d(&rows, 3, pts.len())
}

fn grid(k: usize) -> Vec<[f64; 2]> {
    let mut out = Vec::new();
    for x in 0..k {
        for y in 0..k {
            out.push([x as f64, y as f64]);
        }
    }
    out
}

#[test]
fn random_unweighted_and_weighted_are_regular() {
    let mut rng = Rng(2077);
    let mut hidden_seen = 0;
    for case in 0..300 {
        let n = 4 + case % 80;
        let pts: Vec<[f64; 2]> = (0..n).map(|_| [rng.next(), rng.next()]).collect();
        let wmax = [0.0, 0.01, 0.1][case % 3];
        let w: Vec<f64> = (0..n).map(|_| rng.next() * wmax).collect();
        let h = w.clone();
        let t = rt2(&pts, &h, &shuffled(n, &mut rng)).unwrap();
        certify(&pts, &h, &t.tris);
        if wmax == 0.0 {
            assert!(t.hidden.iter().all(|&x| !x));
        }
        hidden_seen += t.hidden.iter().filter(|&&x| x).count();
    }
    assert!(hidden_seen > 0);
}

#[test]
fn cocircular_grids_are_regular_and_independent_of_insertion_order() {
    let mut rng = Rng(6);
    for k in [2, 3, 4, 6, 9, 12] {
        let pts = grid(k);
        let n = pts.len();
        let h = vec![0.0; n];
        let base = rt2(&pts, &h, &morton(&pts)).unwrap();
        certify(&pts, &h, &base.tris);
        let want = tri_set(&base.tris);
        for _ in 0..30 {
            let t = rt2(&pts, &h, &shuffled(n, &mut rng)).unwrap();
            assert_eq!(
                tri_set(&t.tris),
                want,
                "grid {k}: insertion order changed the triangulation"
            );
        }
    }
}

#[test]
fn weighted_lattice_subsets_are_regular_and_independent_of_insertion_order() {
    let mut rng = Rng(2028);
    for case in 0..400 {
        let cells = shuffled(36, &mut rng);
        let n = 4 + rng.below(33);
        let pts: Vec<[f64; 2]> = cells[..n]
            .iter()
            .map(|&q| [(q % 6) as f64, (q / 6) as f64])
            .collect();
        let w: Vec<f64> = (0..n)
            .map(|_| {
                if case % 2 == 0 {
                    0.0
                } else {
                    0.25 * rng.below(4) as f64
                }
            })
            .collect();
        let h = w.clone();
        let Ok(base) = rt2(&pts, &h, &morton(&pts)) else {
            continue;
        };
        certify(&pts, &h, &base.tris);
        let want = tri_set(&base.tris);
        for _ in 0..5 {
            let t = rt2(&pts, &h, &shuffled(n, &mut rng)).unwrap();
            assert_eq!(tri_set(&t.tris), want, "case {case}");
            assert_eq!(t.hidden, base.hidden, "case {case}");
        }
    }
}

#[test]
fn geogram_rule_makes_the_output_depend_on_the_insertion_order() {
    // The same triangulation code with Geogram's 2D tie rule: on cocircular
    // grids the output follows the insertion order (research report 01,
    // §1.3.2, measured 30 distinct triangulations of a 9x9 grid in 30
    // Geogram calls). With the consistent rule it does not (test above).
    let mut rng = Rng(7);
    let mut distinct_total = 0;
    for k in [9, 12] {
        let pts = grid(k);
        let n = pts.len();
        let h = vec![0.0; n];
        let mut seen = BTreeSet::new();
        for _ in 0..30 {
            let order = shuffled(n, &mut rng);
            if let Ok(t) = build(
                &pts,
                &sites(&pts, &h),
                &order,
                None,
                TieRule::Geogram,
                Tie::Lower,
                true,
                None,
            ) {
                seen.insert(tri_set(&t.tris));
            }
        }
        distinct_total += seen.len();
        assert!(
            seen.len() > 1,
            "grid {k}: {} distinct triangulations",
            seen.len()
        );
    }
    assert!(distinct_total > 2);
}

#[test]
fn the_linear_scan_gives_the_same_triangulation() {
    let mut rng = Rng(505);
    for case in 0..40 {
        let pts: Vec<[f64; 2]> = if case % 2 == 0 {
            (0..5 + case * 3)
                .map(|_| [rng.next(), rng.next()])
                .collect()
        } else {
            grid(5)
        };
        let n = pts.len();
        let h = vec![0.0; n];
        let order = shuffled(n, &mut rng);
        let walked = rt2(&pts, &h, &order).unwrap();
        let scanned = build(
            &pts,
            &sites(&pts, &h),
            &order,
            None,
            TieRule::Consistent,
            Tie::Lower,
            true,
            Some(0),
        )
        .unwrap();
        assert_eq!(tri_set(&walked.tris), tri_set(&scanned.tris));
        assert_eq!(scanned.stats.walk_fallbacks as usize, n - 3);
    }
}

#[test]
fn small_collinear_and_repeated_inputs() {
    let h0 = |p: &[[f64; 2]]| vec![0.0; p.len()];
    for n in 0..3 {
        let pts: Vec<[f64; 2]> = (0..n).map(|i| [i as f64, (i * i) as f64]).collect();
        assert!(rt2(&pts, &h0(&pts), &(0..n as u32).collect::<Vec<_>>()).is_err());
    }
    let line: Vec<[f64; 2]> = (0..10).map(|i| [i as f64, 2.0 * i as f64]).collect();
    assert!(rt2(&line, &h0(&line), &(0..10).collect::<Vec<_>>()).is_err());
    let mut rng = Rng(8);
    let mut pts: Vec<[f64; 2]> = (0..30).map(|_| [rng.next(), rng.next()]).collect();
    for i in 0..5 {
        let p = pts[3 * i];
        pts.push(p);
    }
    let n = pts.len();
    let t = rt2(&pts, &h0(&pts), &(0..n as u32).collect::<Vec<_>>()).unwrap();
    assert_eq!(t.stats.repeated, 5);
    assert!(t.hidden[30..].iter().all(|&x| x));
}

// ---- the public wrapper ----------------------------------------------------

fn flat2(pts: &[[f64; 3]]) -> Vec<f64> {
    pts.iter().flat_map(|p| p.iter().copied()).collect()
}

const ALPHA2: Options2 = Options2 {
    deterministic_order: false,
};
const DCECH2: Options2 = Options2 {
    deterministic_order: true,
};

#[test]
fn wrapper_2d_errors_and_small_inputs() {
    assert_eq!(
        regular_triangulation_2d(&[1.0, 2.0], ALPHA2).unwrap_err(),
        Error::InvalidInput("regular_triangulation_2d: coords must be [u,v,w] per point".into())
    );
    let neg = flat2(&[[0.0, 0.0, 0.0], [1.0, 0.0, -1.0], [0.0, 1.0, 0.0]]);
    assert_eq!(
        regular_triangulation_2d(&neg, ALPHA2).unwrap_err(),
        Error::InvalidInput("regular_triangulation_2d: weights must be non-negative".into())
    );
    let two = regular_triangulation_2d(&neg[..6], ALPHA2).unwrap();
    assert!(two.tris.is_empty() && two.hidden == vec![false; 2]);
    let line = flat2(&[[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 2.0, 0.0]]);
    let t = regular_triangulation_2d(&line, DCECH2).unwrap();
    assert!(t.tris.is_empty() && t.hidden == vec![true; 3]);
}

#[test]
fn wrapper_2d_paths_agree_in_general_position_and_keep_the_heaviest_copy() {
    let mut rng = Rng(41);
    for case in 0..60 {
        let n = 3 + case * 5;
        let wmax = if case % 2 == 0 { 0.0 } else { 0.02 };
        let mut pts: Vec<[f64; 3]> = (0..n)
            .map(|_| [rng.next(), rng.next(), wmax * rng.next()])
            .collect();
        let a = regular_triangulation_2d(&flat2(&pts), ALPHA2).unwrap();
        let d = regular_triangulation_2d(&flat2(&pts), DCECH2).unwrap();
        assert_eq!(tri_set(&a.tris), tri_set(&d.tris), "case {case}");
        assert_eq!(a.hidden, d.hidden);
        // A heavier copy of site 0 replaces it; an equal copy of site 1 is
        // hidden: the result is the triangulation without sites 0 and n + 1.
        pts.push([pts[0][0], pts[0][1], pts[0][2] + 0.01]);
        pts.push([pts[1][0], pts[1][1], pts[1][2]]);
        let t = regular_triangulation_2d(&flat2(&pts), ALPHA2).unwrap();
        assert!(t.hidden[0] && t.hidden[n + 1], "case {case}");
        let ids: Vec<u32> = (1..=n as u32).collect();
        let kept: Vec<[f64; 3]> = ids.iter().map(|&i| pts[i as usize]).collect();
        let want = regular_triangulation_2d(&flat2(&kept), ALPHA2).unwrap();
        let mapped: Vec<[u32; 3]> = want
            .tris
            .iter()
            .map(|t| t.map(|v| ids[v as usize]))
            .collect();
        assert_eq!(tri_set(&t.tris), tri_set(&mapped), "case {case}");
    }
}

#[test]
fn extreme_scales_2d_give_the_unit_scale_triangulation() {
    let mut rng = Rng(9);
    let base: Vec<[f64; 3]> = (0..40).map(|_| [rng.next(), rng.next(), 0.0]).collect();
    let want = tri_set(
        &regular_triangulation_2d(&flat2(&base), ALPHA2)
            .unwrap()
            .tris,
    );
    for k in [-1000, -400, -100, 100, 400, 1000] {
        let pts: Vec<[f64; 3]> = base
            .iter()
            .map(|p| [super::times_pow2(p[0], k), super::times_pow2(p[1], k), 0.0])
            .collect();
        assert_eq!(
            tri_set(&regular_triangulation_2d(&flat2(&pts), ALPHA2).unwrap().tris),
            want,
            "2^{k}"
        );
    }
}

#[test]
fn weights_far_above_the_extent_give_the_moderate_weight_triangulation() {
    // The 2D counterpart of the 3D test of that name (see there for why
    // W = 2^64 and W = 2^1022 must give one triangulation): a heavy site
    // among weight-0 lattice sites, whose ties bring height differences of
    // about W to the exact side3h. With the scaling of 2026-10-15 (t up to
    // 2^501) the split overflowed and these inputs gave other triangulations.
    let square = [[-1.0, -1.0], [1.0, -1.0], [-1.0, 1.0], [1.0, 1.0]];
    let (g3, g4) = (grid(3), grid(4));
    let cases: [(&[[f64; 2]], [f64; 2]); 4] = [
        (&square, [0.0, 0.0]),
        (&square, [0.5, 0.25]),
        (&g3, [0.0, 1.25]),
        (&g4, [1.125, 1.125]),
    ];
    for (light, heavy) in cases {
        let input = |k: i32| {
            let mut pts: Vec<[f64; 3]> = light.iter().map(|p| [p[0], p[1], 0.0]).collect();
            pts.push([heavy[0], heavy[1], 2f64.powi(2 * k)]);
            flat2(&pts)
        };
        for (opts, name) in [(ALPHA2, "alpha"), (DCECH2, "dcech")] {
            let want = regular_triangulation_2d(&input(32), opts).unwrap();
            assert!(!want.tris.is_empty());
            for k in [100, 400, 480, 490, 496, 497, 498, 499, 500, 505, 511] {
                let got = regular_triangulation_2d(&input(k), opts).unwrap();
                assert_eq!(
                    tri_set(&got.tris),
                    tri_set(&want.tris),
                    "{name} heavy {heavy:?} W = 2^{}",
                    2 * k
                );
                assert_eq!(got.hidden, want.hidden, "{name} W = 2^{}", 2 * k);
            }
        }
    }
}

// ---- the range of the exact predicates ------------------------------------

fn canonical2(t: RegularTriangulation2) -> (BTreeSet<[u32; 3]>, Vec<bool>) {
    (tri_set(&t.tris), t.hidden)
}

#[test]
fn heavy_weights_on_fine_lattices_are_exact_or_refused_2d() {
    // The 2D counterpart of the 3D test of that name: a 5^2 lattice of
    // spacing 2^-m with one site of weight 2^1022. Since 2026-10-17 the
    // lifted test's products that underflow run in integers, so the only
    // bound is the orientations' (the two axes' lowest set bits, about
    // 2^(-m - 18) each after the scaling, multiply to 2^-1074 at m = 519).
    let lattice = grid(5);
    let input = |m: i32, k: i32| {
        let s = |x: f64| super::times_pow2(x, -m);
        let mut pts: Vec<[f64; 3]> = lattice.iter().map(|p| [s(p[0]), s(p[1]), 0.0]).collect();
        pts.push([s(1.125), s(2.625), 2f64.powi(2 * k)]);
        flat2(&pts)
    };
    for (opts, name) in [(ALPHA2, "alpha"), (DCECH2, "dcech")] {
        let want = canonical2(regular_triangulation_2d(&input(0, 32), opts).unwrap());
        let mut refused_from = None;
        for m in (0..=540).step_by(5) {
            let got = regular_triangulation_2d(&input(m, 511), opts).map(canonical2);
            let accepted = super::tests::exact_or_refused(got, &want, &format!("{name} m = {m}"));
            match (accepted, refused_from) {
                (false, None) => refused_from = Some(m),
                (true, Some(r)) => panic!("{name}: refused at m = {r} but accepted at m = {m}"),
                _ => {}
            }
        }
        let r = refused_from.expect("spacing 2^-540 under weight 2^1022 is refused");
        assert_eq!(r, 520, "{name}: refused from m = {r}");
    }
}

#[test]
fn coordinates_and_weights_near_the_double_range_are_exact_or_refused_2d() {
    let mut rng = Rng(909);
    let base: Vec<[f64; 3]> = (0..40)
        .map(|_| [rng.next(), rng.next(), 0.02 * rng.next()])
        .collect();
    let scaled = |k: i32, weights: bool| {
        let pts: Vec<[f64; 3]> = base
            .iter()
            .map(|p| {
                let w = if weights {
                    super::times_pow2(p[2], 2 * k)
                } else {
                    0.0
                };
                [super::times_pow2(p[0], k), super::times_pow2(p[1], k), w]
            })
            .collect();
        flat2(&pts)
    };
    for (opts, name) in [(ALPHA2, "alpha"), (DCECH2, "dcech")] {
        for weights in [false, true] {
            let want = canonical2(regular_triangulation_2d(&scaled(0, weights), opts).unwrap());
            let top = if weights { 511 } else { 1023 };
            for k in [
                -1000, -480, -300, 300, 500, 510, 511, 900, 1000, 1015, 1018, 1020, 1022, 1023,
            ] {
                // The weights scale by 2^2k; below 2^-480 they would leave
                // the normal range and the input would not be a scaled copy.
                if k > top || (weights && k < -480) {
                    continue;
                }
                let got = regular_triangulation_2d(&scaled(k, weights), opts).map(canonical2);
                let accepted = super::tests::exact_or_refused(
                    got,
                    &want,
                    &format!("{name} weights {weights} 2^{k}"),
                );
                assert!(
                    accepted || k >= 1018,
                    "{name} weights {weights}: 2^{k} refused"
                );
            }
        }
    }
}

fn rt2(
    pts: &[[f64; 2]],
    h: &[f64],
    requested: &[u32],
) -> Result<delaunay2::Triangulation2, delaunay2::Flat> {
    let q = sites(pts, h);
    let result = raw_rt2(pts, &q, requested, None, Tie::Lower, true);
    if !(0..pts.len()).any(|i| (i + 1..pts.len()).any(|j| pts[i] == pts[j])) {
        let morton = morton(pts);
        let a = raw_rt2(pts, &q, &morton, None, Tie::Lower, true);
        let b = raw_rt2(pts, &q, &order::brio_order(morton), None, Tie::Lower, true);
        match (a, b) {
            (Ok(a), Ok(b)) => {
                assert_eq!(
                    insertion_tests::cells(&a.tris),
                    insertion_tests::cells(&b.tris)
                );
                assert_eq!(a.hidden, b.hidden);
                assert_eq!(a.stats.repeated, b.stats.repeated);
            }
            (Err(_), Err(_)) => {}
            _ => panic!("flatness changed with insertion order"),
        }
    }
    result
}
