//! Brute-force certification of the 3D triangulation on small inputs,
//! insertion-order independence on degenerate ones, and the wrapper's
//! contract.
//!
//! A set of positively oriented tetrahedra on sites S is the regular
//! triangulation of the (symbolically perturbed) weighted sites if
//!  (1) every site of S that is not a vertex of a tetrahedron lies strictly
//!      outside its orthosphere after perturbation: side4h_sos(T, q) > 0
//!      (global emptiness: every lifted site lies above the lifted
//!      hyperplane of every tetrahedron, hidden sites included);
//!  (2) the tetrahedra form a pseudomanifold whose interior facets are
//!      shared by exactly two tetrahedra on opposite sides, and whose
//!      boundary facets have every site on their inner side (they bound the
//!      convex hull);
//!  (3) the volumes add up to the volume of the convex hull (checked in
//!      floating point, which catches overlaps and holes the two exact
//!      checks above would not).

use super::delaunay3::regular_triangulation_3d_walk_limit;
use super::order::morton_order_3d;
use super::predicates::{orient3d, side4h_sos, Lift, PredicateStats, Tie};
use super::*;
use std::collections::{BTreeSet, HashMap};

pub(crate) struct Rng(pub u64);
impl Rng {
    pub fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    pub fn below(&mut self, n: usize) -> usize {
        (self.next() * n as f64) as usize % n
    }
}

fn vol6(a: &[f64; 3], b: &[f64; 3], c: &[f64; 3], d: &[f64; 3]) -> f64 {
    let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
    let w = [d[0] - a[0], d[1] - a[1], d[2] - a[2]];
    u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
        + u[2] * (v[0] * w[1] - v[1] * w[0])
}

/// Checks (1)-(3) of the module documentation.
fn certify(pts: &[[f64; 3]], w: &[f64], tets: &[[u32; 4]]) {
    let mut st = PredicateStats::default();
    let lift = Lift {
        weighted: w.iter().any(|&x| x != w[0]),
        tie: Tie::Lower,
    };
    for t in tets {
        let p = |i: usize| &pts[t[i] as usize];
        assert_eq!(
            orient3d(p(0), p(1), p(2), p(3)),
            1,
            "tet {t:?} not positive"
        );
        for q in 0..pts.len() as u32 {
            if t.contains(&q) || t.iter().any(|&v| pts[v as usize] == pts[q as usize]) {
                continue; // a vertex, or a repeat of one
            }
            let s = side4h_sos(
                [p(0), p(1), p(2), p(3), &pts[q as usize]],
                [
                    w[t[0] as usize],
                    w[t[1] as usize],
                    w[t[2] as usize],
                    w[t[3] as usize],
                    w[q as usize],
                ],
                [t[0], t[1], t[2], t[3], q],
                lift,
                &mut st,
            );
            assert_eq!(s, 1, "site {q} in conflict with {t:?}");
        }
    }
    let mut facets: HashMap<[u32; 3], Vec<u32>> = HashMap::new();
    for t in tets {
        for k in 0..4 {
            let mut f = [0u32; 3];
            let mut j = 0;
            for m in 0..4 {
                if m != k {
                    f[j] = t[m];
                    j += 1;
                }
            }
            f.sort_unstable();
            facets.entry(f).or_default().push(t[k]);
        }
    }
    let mut hull_vol6 = 0.0;
    let apex = pts[tets[0][0] as usize];
    for (f, opposite) in &facets {
        assert!(
            opposite.len() <= 2,
            "facet {f:?} in {} tets",
            opposite.len()
        );
        let fp = |i: usize| &pts[f[i] as usize];
        if opposite.len() == 2 {
            let a = orient3d(fp(0), fp(1), fp(2), &pts[opposite[0] as usize]);
            let b = orient3d(fp(0), fp(1), fp(2), &pts[opposite[1] as usize]);
            assert_eq!(a * b, -1, "facet {f:?}: both tets on one side");
        } else {
            let inner = orient3d(fp(0), fp(1), fp(2), &pts[opposite[0] as usize]);
            assert_ne!(inner, 0);
            for q in pts {
                let s = orient3d(fp(0), fp(1), fp(2), q);
                assert!(
                    s == 0 || s == inner,
                    "boundary facet {f:?} is not on the hull"
                );
            }
            let (b, c) = if inner < 0 {
                (fp(2), fp(1))
            } else {
                (fp(1), fp(2))
            };
            hull_vol6 -= vol6(&apex, fp(0), b, c);
        }
    }
    let total: f64 = tets
        .iter()
        .map(|t| {
            vol6(
                &pts[t[0] as usize],
                &pts[t[1] as usize],
                &pts[t[2] as usize],
                &pts[t[3] as usize],
            )
        })
        .sum();
    assert!(
        (total - hull_vol6).abs() <= 1e-9 * hull_vol6.abs().max(1.0),
        "volume {total} vs hull {hull_vol6}"
    );
}

fn tet_set(tets: &[[u32; 4]]) -> BTreeSet<[u32; 4]> {
    tets.iter()
        .map(|t| {
            let mut s = *t;
            s.sort_unstable();
            s
        })
        .collect()
}

pub(crate) fn shuffled(n: usize, rng: &mut Rng) -> Vec<u32> {
    let mut o: Vec<u32> = (0..n as u32).collect();
    for i in (1..n).rev() {
        let j = rng.below(i + 1);
        o.swap(i, j);
    }
    o
}

fn morton(pts: &[[f64; 3]]) -> Vec<u32> {
    let rows: Vec<f64> = pts.iter().flat_map(|p| [p[0], p[1], p[2]]).collect();
    morton_order_3d(&rows, 3, pts.len())
}

fn grid(k: usize) -> Vec<[f64; 3]> {
    let mut out = Vec::new();
    for x in 0..k {
        for y in 0..k {
            for z in 0..k {
                out.push([x as f64, y as f64, z as f64]);
            }
        }
    }
    out
}

#[test]
fn random_unweighted_and_weighted_are_regular() {
    let mut rng = Rng(77);
    let mut hidden_seen = 0;
    for case in 0..300 {
        let n = 5 + case % 60;
        let pts: Vec<[f64; 3]> = (0..n)
            .map(|_| [rng.next(), rng.next(), rng.next()])
            .collect();
        let wmax = [0.0, 0.01, 0.1][case % 3];
        let w: Vec<f64> = (0..n).map(|_| rng.next() * wmax).collect();
        let h = w.clone();
        let t = rt3(&pts, &h, &shuffled(n, &mut rng)).unwrap();
        certify(&pts, &h, &t.tets);
        if wmax == 0.0 {
            assert!(t.hidden.iter().all(|&x| !x));
        }
        hidden_seen += t.hidden.iter().filter(|&&x| x).count();
    }
    assert!(hidden_seen > 0, "the weighted cases hide sites");
}

/// Clouds near a plane and near a line, along the axes and across them;
/// every coordinate over 30 powers of ten; lattices with tiny numbers in place
/// of zeros. In some, half of the sites have weights.
#[test]
fn thin_clouds_and_clouds_of_many_scales_are_regular() {
    let mut rng = Rng(436);
    for case in 0..180 {
        let (kind, e) = (case % 6, 10f64.powi(-[4, 7, 10, 13][case / 6 % 4]));
        let pts: Vec<[f64; 3]> = (0..60)
            .map(|i| {
                let [a, b, c] = [0; 3].map(|_| rng.next());
                match kind {
                    0 => [a, b, e * c],
                    1 => [a, b, a - 2.0 * b + e * c],
                    2 => [a, e * b, e * c],
                    3 => [a, a + e * b, e * c - a],
                    4 => [a, b, c].map(|x| 10f64.powf(30.0 * (x - 1.0)) * [1.0, -1.0][i % 2]),
                    _ => [i % 4, i / 4 % 4, i / 16].map(|k| if k == 0 { e * e } else { k as f64 }),
                }
            })
            .collect();
        let n = pts.len();
        let w: Vec<f64> = (0..n)
            .map(|i| rng.next() * [0.0, 0.0, 1e-3][case / 24 % 3] * [1.0, 0.0][i % 2])
            .collect();
        let t = rt3(&pts, &w, &shuffled(n, &mut rng)).unwrap();
        certify(&pts, &w, &t.tets);
        let again = rt3(&pts, &w, &shuffled(n, &mut rng)).unwrap();
        assert_eq!(tet_set(&t.tets), tet_set(&again.tets), "case {case}");
    }
}

#[test]
fn grids_are_regular_and_independent_of_insertion_order() {
    let mut rng = Rng(5);
    for k in 2..=5 {
        let pts = grid(k);
        let n = pts.len();
        let h = vec![0.0; n];
        let base = rt3(&pts, &h, &morton(&pts)).unwrap();
        certify(&pts, &h, &base.tets);
        let want = tet_set(&base.tets);
        for _ in 0..20 {
            let t = rt3(&pts, &h, &shuffled(n, &mut rng)).unwrap();
            assert_eq!(
                tet_set(&t.tets),
                want,
                "grid {k}: insertion order changed the triangulation"
            );
        }
    }
}

#[test]
fn weighted_lattices_are_independent_of_insertion_order() {
    // Random subsets of the 4^3 lattice with weights in {0, 1/4, 1/2, 3/4}:
    // ties everywhere, hidden sites, collinear and coplanar hull sites.
    let mut rng = Rng(2027);
    for case in 0..300 {
        let cells = shuffled(64, &mut rng);
        let n = 5 + rng.below(56);
        let pts: Vec<[f64; 3]> = cells[..n]
            .iter()
            .map(|&q| [(q % 4) as f64, ((q / 4) % 4) as f64, (q / 16) as f64])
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
        let Some(base) = rt3(&pts, &h, &morton(&pts)) else {
            continue;
        };
        let want = tet_set(&base.tets);
        for _ in 0..5 {
            let t = rt3(&pts, &h, &shuffled(n, &mut rng)).unwrap();
            assert_eq!(tet_set(&t.tets), want, "case {case}");
            assert_eq!(t.hidden, base.hidden, "case {case}");
        }
    }
}

#[test]
fn weighted_grid_with_hidden_sites() {
    for &wh in &[0.1, 0.6, 1.2] {
        let pts = grid(4);
        let w: Vec<f64> = pts
            .iter()
            .map(|p| {
                if (p[0] + p[1] + p[2]) as i64 % 2 == 0 {
                    wh
                } else {
                    0.0
                }
            })
            .collect();
        let h = w.clone();
        let t = rt3(&pts, &h, &morton(&pts)).unwrap();
        certify(&pts, &h, &t.tets);
    }
}

#[test]
fn the_linear_scan_gives_the_same_triangulation() {
    // A walk limit of 0 sends every point location to the scan.
    let mut rng = Rng(404);
    for case in 0..40 {
        let n = 5 + case * 3;
        let pts: Vec<[f64; 3]> = if case % 2 == 0 {
            (0..n)
                .map(|_| [rng.next(), rng.next(), rng.next()])
                .collect()
        } else {
            grid(4)
        };
        let n = pts.len();
        let h = vec![0.0; n];
        let order = shuffled(n, &mut rng);
        let walked = rt3(&pts, &h, &order).unwrap();
        let scanned = regular_triangulation_3d_walk_limit(&pts, &h, &order, 0)
            .unwrap()
            .unwrap();
        assert_eq!(tet_set(&walked.tets), tet_set(&scanned.tets));
        assert_eq!(scanned.stats.walk_fallbacks as usize, n - 4);
        certify(&pts, &h, &scanned.tets);
    }
}

#[test]
fn a_site_that_sees_many_facets() {
    // Sites on a sphere, then its centre: every cell is in conflict with the
    // centre, and the cavity has 2 n - 4 facets around it.
    let mut rng = Rng(77);
    for n in [20, 34, 35, 60, 200] {
        let mut pts: Vec<[f64; 3]> = (0..n)
            .map(|_| {
                let p = [0, 1, 2].map(|_| rng.next() - 0.5);
                let r = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
                p.map(|x| x / r)
            })
            .collect();
        pts.push([0.01, 0.02, -0.03]);
        let h = vec![0.0; n + 1];
        let t = rt3(&pts, &h, &(0..=n as u32).collect::<Vec<_>>()).unwrap();
        certify(&pts, &h, &t.tets);
        assert_eq!(t.tets.len(), 2 * n - 4);
    }
}

#[test]
fn repeated_sites_are_skipped() {
    let mut rng = Rng(9);
    let mut pts: Vec<[f64; 3]> = (0..40)
        .map(|_| [rng.next(), rng.next(), rng.next()])
        .collect();
    for i in 0..10 {
        let p = pts[i * 3];
        pts.push(p);
    }
    let n = pts.len();
    let h = vec![0.0; n];
    let t = rt3(&pts, &h, &(0..n as u32).collect::<Vec<_>>()).unwrap();
    assert_eq!(t.stats.repeated, 10);
    certify(&pts, &h, &t.tets);
    assert!(t.hidden[40..].iter().all(|&x| x));
}

#[test]
fn small_and_flat_inputs() {
    let h0 = |p: &[[f64; 3]]| vec![0.0; p.len()];
    for n in 0..4 {
        let pts: Vec<[f64; 3]> = (0..n)
            .map(|i| [i as f64, (i * i) as f64, 0.5 * i as f64])
            .collect();
        assert!(rt3(&pts, &h0(&pts), &(0..n as u32).collect::<Vec<_>>()).is_none());
    }
    let tet = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ];
    assert_eq!(rt3(&tet, &h0(&tet), &[0, 1, 2, 3]).unwrap().tets.len(), 1);
    let five = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
    ];
    let t = rt3(&five, &h0(&five), &[4, 3, 2, 1, 0]).unwrap();
    certify(&five, &h0(&five), &t.tets);
    let plane: Vec<[f64; 3]> = (0..20).map(|i| [i as f64, (i % 7) as f64, 0.0]).collect();
    assert!(rt3(&plane, &h0(&plane), &(0..20).collect::<Vec<_>>()).is_none());
}

// ---- the public wrapper --------------------------------------------------

fn flat(pts: &[[f64; 4]]) -> Vec<f64> {
    pts.iter().flat_map(|p| p.iter().copied()).collect()
}

const ALPHA: Options3 = Options3 {
    require_non_negative_weights: true,
    deterministic_order: false,
};
const DCECH: Options3 = Options3 {
    require_non_negative_weights: true,
    deterministic_order: true,
};
const KFOLD: Options3 = Options3 {
    require_non_negative_weights: false,
    deterministic_order: true,
};

#[test]
fn wrapper_errors_and_small_inputs() {
    let e = regular_triangulation_3d(&[1.0, 2.0, 3.0], ALPHA).unwrap_err();
    assert_eq!(
        e,
        Error::InvalidInput("regular_triangulation_3d: coords must be [x,y,z,w] per point".into())
    );
    let neg = flat(&[
        [0.0, 0.0, 0.0, -1.0],
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
    ]);
    assert_eq!(
        regular_triangulation_3d(&neg, ALPHA).unwrap_err(),
        Error::InvalidInput("regular_triangulation_3d: weights must be non-negative".into())
    );
    assert_eq!(regular_triangulation_3d(&neg, KFOLD).unwrap().tets.len(), 1);
    // Below four sites: no tetrahedra and nothing hidden, weights unchecked.
    let three = regular_triangulation_3d(&neg[..12], ALPHA).unwrap();
    assert!(three.tets.is_empty() && three.hidden == vec![false; 3]);
    let mut nan = neg.clone();
    nan[3] = 0.0;
    nan[5] = f64::NAN;
    assert!(regular_triangulation_3d(&nan, ALPHA).is_err());
    // Flat input: every site hidden.
    let plane = flat(&[
        [0.0, 0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0, 0.0],
    ]);
    let t = regular_triangulation_3d(&plane, DCECH).unwrap();
    assert!(t.tets.is_empty() && t.hidden == vec![true; 4]);
}

#[test]
fn wrapper_paths_agree_on_general_position_and_map_ids_back() {
    let mut rng = Rng(31);
    for case in 0..50 {
        let n = 4 + case * 7;
        let wmax = if case % 2 == 0 { 0.0 } else { 0.02 };
        let pts: Vec<[f64; 4]> = (0..n)
            .map(|_| [rng.next(), rng.next(), rng.next(), wmax * rng.next()])
            .collect();
        let c = flat(&pts);
        let a = regular_triangulation_3d(&c, ALPHA).unwrap();
        let k = regular_triangulation_3d(&c, KFOLD).unwrap();
        assert_eq!(tet_set(&a.tets), tet_set(&k.tets), "case {case}");
        assert_eq!(a.hidden, k.hidden);
        if wmax == 0.0 {
            let d = regular_triangulation_3d(&c, DCECH).unwrap();
            assert_eq!(tet_set(&a.tets), tet_set(&d.tets));
        }
        // Orientation on the input coordinates (general position: no ties).
        for t in &a.tets {
            let p = |i: usize| {
                [
                    pts[t[i] as usize][0],
                    pts[t[i] as usize][1],
                    pts[t[i] as usize][2],
                ]
            };
            assert_eq!(orient3d(&p(0), &p(1), &p(2), &p(3)), 1);
        }
    }
}

#[test]
fn wrapper_merges_repeated_rows_onto_the_first_copy() {
    let mut rng = Rng(77);
    let mut pts: Vec<[f64; 4]> = (0..30)
        .map(|_| [rng.next(), rng.next(), rng.next(), 0.0])
        .collect();
    for i in 0..10 {
        pts.push(pts[3 * i]);
    }
    let merged = regular_triangulation_3d(&flat(&pts), DCECH).unwrap();
    let base = regular_triangulation_3d(&flat(&pts[..30]), DCECH).unwrap();
    assert_eq!(tet_set(&merged.tets), tet_set(&base.tets));
    assert!(merged.hidden[30..].iter().all(|&x| x));
    assert!(merged.hidden[..30].iter().all(|&x| !x));
}

#[test]
fn power_of_two_scaling_is_exact_and_lands_in_range() {
    assert_eq!(super::exponent(1.0), 0);
    assert_eq!(super::exponent(1.5), 0);
    assert_eq!(super::exponent(0.75), -1);
    assert_eq!(super::exponent(f64::MAX), 1023);
    assert_eq!(super::exponent(f64::MIN_POSITIVE), -1022);
    assert_eq!(super::exponent(5e-324), -1074);
    assert_eq!(super::times_pow2(3.0, 4), 48.0);
    assert_eq!(super::times_pow2(5e-324, 1074), 1.0);
    assert_eq!(super::times_pow2(1.0, -1074), 5e-324);
    assert_eq!(
        super::times_pow2(f64::MAX, -1023),
        f64::MAX / 2f64.powi(1023)
    );
    let rows = [3e150, -1e150, 2e149, 1.0, 0.0, 0.0, 0.0, 0.0];
    let (s, _) = super::scaled_to_exact_range(&rows);
    let m = s.iter().take(3).fold(0.0f64, |a, &b| a.max(b.abs()));
    assert!((1.0..2.0).contains(&m));
    // exact: the ratios are kept
    assert_eq!(s[0] / s[1], rows[0] / rows[1]);
}

#[test]
fn extreme_scales_give_the_unit_scale_triangulation() {
    // The same cloud at 1e-150 .. 1e150 (and offset): one triangulation.
    // Geogram's unscaled arithmetic lost it from about 1e80 and 1e-80.
    let mut rng = Rng(3);
    let base: Vec<[f64; 4]> = (0..30)
        .map(|_| [rng.next(), rng.next(), rng.next(), 0.0])
        .collect();
    let want = tet_set(&regular_triangulation_3d(&flat(&base), ALPHA).unwrap().tets);
    for scale in [
        1e-150, 1e-100, 1e-80, 1e-20, 1e20, 1e80, 1e100, 1e150, 1e300,
    ] {
        let pts: Vec<[f64; 4]> = base
            .iter()
            .map(|p| [p[0] * scale, p[1] * scale, p[2] * scale, 0.0])
            .collect();
        let t = regular_triangulation_3d(&flat(&pts), ALPHA).unwrap();
        // Products by `scale` round, so this checks the count and that the
        // result is a triangulation of the hull, not the exact set.
        assert_eq!(t.tets.len(), want.len(), "scale {scale}");
        let p3: Vec<[f64; 3]> = pts.iter().map(|p| [p[0], p[1], p[2]]).collect();
        let h = vec![0.0; p3.len()];
        let q3: Vec<[f64; 3]> = p3
            .iter()
            .map(|p| [p[0] / scale, p[1] / scale, p[2] / scale])
            .collect();
        certify(&q3, &h, &t.tets);
    }
    // Power-of-two scales are exact: the very same set.
    for k in [-900, -300, -100, 100, 300, 900] {
        let pts: Vec<[f64; 4]> = base
            .iter()
            .map(|p| {
                [
                    super::times_pow2(p[0], k),
                    super::times_pow2(p[1], k),
                    super::times_pow2(p[2], k),
                    0.0,
                ]
            })
            .collect();
        let t = regular_triangulation_3d(&flat(&pts), ALPHA).unwrap();
        assert_eq!(tet_set(&t.tets), want, "2^{k}");
    }
}

/// A heavy site among sites of weight 0 whose ties put the heavy site's
/// height into the exact path: `light` (cospherical groups, equal heights)
/// and the heavy site at `heavy` with weight 2^(2k).
fn heavy_among_ties(light: &[[f64; 3]], heavy: [f64; 3], k: i32) -> Vec<f64> {
    let mut pts: Vec<[f64; 4]> = light.iter().map(|p| [p[0], p[1], p[2], 0.0]).collect();
    pts.push([heavy[0], heavy[1], heavy[2], 2f64.powi(2 * k)]);
    flat(&pts)
}

#[test]
fn weights_far_above_the_extent_give_the_moderate_weight_triangulation() {
    // A site of weight W among weight-0 sites on a lattice. From W = 2^64 on
    // the light sites' heights round to W exactly (|x|^2 < ulp(W)) and the
    // heavy one's is |x|^2, so every lifted determinant is a W + b with a, b
    // fixed (a nonzero a is at least 2^-9 on these eighth-integer inputs and
    // |b| < 2^20): its sign, and so the triangulation, is the same for every
    // W from 2^64 to 2^1022. Each input ties (cube faces, lattice planes), so
    // the exact path sees height differences of about W after the scaling.
    let cube: Vec<[f64; 3]> = (0..8)
        .map(|i| {
            [
                if i & 1 == 0 { -1.0 } else { 1.0 },
                if i & 2 == 0 { -1.0 } else { 1.0 },
                if i & 4 == 0 { -1.0 } else { 1.0 },
            ]
        })
        .collect();
    let lattice = grid(4);
    let cases: [(&[[f64; 3]], [f64; 3]); 5] = [
        (&cube, [0.0, 0.0, 0.0]),
        (&cube, [0.5, 0.25, 0.0]),
        (&lattice, [2.625, 2.25, 1.125]),
        (&lattice, [1.5, 2.625, 2.625]),
        (&lattice, [2.625, 1.5, 2.25]),
    ];
    for (light, heavy) in cases {
        for (opts, name) in [(ALPHA, "alpha"), (KFOLD, "kfold"), (DCECH, "dcech")] {
            let want = regular_triangulation_3d(&heavy_among_ties(light, heavy, 32), opts).unwrap();
            assert!(!want.tets.is_empty());
            for k in [100, 400, 480, 490, 496, 497, 498, 499, 500, 505, 511] {
                let got =
                    regular_triangulation_3d(&heavy_among_ties(light, heavy, k), opts).unwrap();
                assert_eq!(
                    tet_set(&got.tets),
                    tet_set(&want.tets),
                    "{name} heavy {heavy:?} W = 2^{}",
                    2 * k
                );
                assert_eq!(got.hidden, want.hidden, "{name} W = 2^{}", 2 * k);
            }
        }
    }
}

#[test]
fn the_height_cap_holds_for_t_just_below_a_power_of_two() {
    // The scaling bounds t below 2^(T_EXP + 1), so the largest heights come
    // from a t just below a power of two, which the powers of four of the
    // test above never give. W = 3.9 * 4^k gives t = 1.97 * 2^k, scaled to
    // 1.97 * 2^T_EXP, and heights of 3.9 * 2^(2 T_EXP): below 2^995 with
    // T_EXP = 496, past the split's limit (about 2^997) with a cap two bits
    // higher. The light heights all round to fl(t^2) from W = 2^64 on, so the
    // argument of the test above holds: one triangulation for every k.
    let lattice = grid(4);
    for heavy in [
        [2.625, 2.25, 1.125],
        [1.5, 2.625, 2.625],
        [2.625, 1.5, 2.25],
    ] {
        let input = |k: i32| {
            let mut pts: Vec<[f64; 4]> = lattice.iter().map(|p| [p[0], p[1], p[2], 0.0]).collect();
            pts.push([heavy[0], heavy[1], heavy[2], 3.9 * 2f64.powi(2 * k)]);
            flat(&pts)
        };
        for (opts, name) in [(ALPHA, "alpha"), (KFOLD, "kfold"), (DCECH, "dcech")] {
            let want = regular_triangulation_3d(&input(32), opts).unwrap();
            for k in [100, 494, 495, 496, 497, 498, 499, 500, 505, 511] {
                let got = regular_triangulation_3d(&input(k), opts).unwrap();
                assert_eq!(
                    tet_set(&got.tets),
                    tet_set(&want.tets),
                    "{name} {heavy:?} k = {k}"
                );
                assert_eq!(got.hidden, want.hidden, "{name} k = {k}");
            }
        }
    }
}

/// The input without the sites a regular triangulation cannot use: every/// The input without the sites a regular triangulation cannot use: every
/// copy of a position but the heaviest (the smallest index on a tie).
/// Returns the kept sites and their input indices.
fn keep_heaviest(pts: &[[f64; 4]]) -> (Vec<[f64; 4]>, Vec<u32>) {
    let mut kept = Vec::new();
    let mut ids = Vec::new();
    for (i, p) in pts.iter().enumerate() {
        let dominated = pts
            .iter()
            .enumerate()
            .any(|(j, q)| j != i && q[..3] == p[..3] && (q[3] > p[3] || (q[3] == p[3] && j < i)));
        if !dominated {
            kept.push(*p);
            ids.push(i as u32);
        }
    }
    (kept, ids)
}

#[test]
fn repeated_positions_keep_the_heaviest_copy() {
    // 30 points plus copies: heavier, lighter and equal-weight ones, a copy
    // of a hull vertex, and five copies of one position. On every path the
    // result is the triangulation of the input without the dominated copies,
    // which are hidden.
    let mut rng = Rng(1730);
    for case in 0..60 {
        let n = 12 + case % 30;
        let mut pts: Vec<[f64; 4]> = (0..n)
            .map(|_| [rng.next(), rng.next(), rng.next(), 0.02 * rng.next()])
            .collect();
        for k in 0..(1 + case % 9) {
            let i = rng.below(n);
            let w = match k % 3 {
                0 => pts[i][3] + 0.01,
                1 => (pts[i][3] - 0.01).max(0.0),
                _ => pts[i][3],
            };
            pts.push([pts[i][0], pts[i][1], pts[i][2], w]);
        }
        for (opts, name) in [(ALPHA, "alpha"), (KFOLD, "kfold"), (DCECH, "dcech")] {
            let t = regular_triangulation_3d(&flat(&pts), opts).unwrap();
            let (kept, ids) = keep_heaviest(&pts);
            let want = regular_triangulation_3d(&flat(&kept), opts).unwrap();
            let mapped: Vec<[u32; 4]> = want
                .tets
                .iter()
                .map(|t| t.map(|v| ids[v as usize]))
                .collect();
            assert_eq!(tet_set(&t.tets), tet_set(&mapped), "case {case} {name}");
            for (i, &h) in t.hidden.iter().enumerate() {
                if !ids.contains(&(i as u32)) {
                    assert!(h, "case {case} {name}: dominated copy {i} not hidden");
                }
            }
        }
    }
    // A copy of point 0 with weight 0.01 at index 30.
    let mut rng = Rng(5);
    let mut pts: Vec<[f64; 4]> = (0..30)
        .map(|_| [rng.next(), rng.next(), rng.next(), 0.0])
        .collect();
    pts.push([pts[0][0], pts[0][1], pts[0][2], 0.01]);
    let t = regular_triangulation_3d(&flat(&pts), ALPHA).unwrap();
    assert!(t.hidden[0] && !t.hidden[30]);
    // Equal weights: the smallest index.
    let mut eq = pts.clone();
    eq[30][3] = 0.0;
    let t = regular_triangulation_3d(&flat(&eq), ALPHA).unwrap();
    assert!(!t.hidden[0] && t.hidden[30]);
}

// ---- the range of the exact predicates ------------------------------------

/// A result that is either `want` or the refusal of an input outside the
/// range of the exact predicates; anything else is a silently wrong answer.
/// Returns whether the input was accepted.
pub(crate) fn exact_or_refused<T: PartialEq + std::fmt::Debug>(
    got: Result<T, Error>,
    want: &T,
    what: &str,
) -> bool {
    match got {
        Ok(t) => {
            assert_eq!(&t, want, "{what}: a wrong result instead of a refusal");
            true
        }
        Err(Error::InvalidInput(m)) => {
            assert!(
                m.contains("outside the range of the exact predicates"),
                "{what}: {m}"
            );
            false
        }
        Err(e) => panic!("{what}: {e:?}"),
    }
}

/// The result with its tetrahedra in a canonical order, for comparisons.
fn canonical(t: RegularTriangulation3) -> (BTreeSet<[u32; 4]>, Vec<bool>) {
    (tet_set(&t.tets), t.hidden)
}

#[test]
fn heavy_weights_on_fine_lattices_are_exact_or_refused() {
    // A 4^3 lattice of spacing 2^-m with one site of weight 2^1022. The
    // weight caps the scaling (t below 2^497), so the coordinates are scaled
    // to about 2^(-15 - m) and every exact product of three coordinate
    // differences and a height difference shrinks with them; from some m on
    // they underflow. The combinatorics do not depend on m (the light
    // heights all round to fl(t^2), the heavy one is |x|^2), so the result
    // must be the one at spacing 1 and weight 2^64, or a refusal: accepted
    // for every m up to some bound, refused beyond it.
    let lattice = grid(4);
    let input = |m: i32, k: i32| {
        let s = |x: f64| super::times_pow2(x, -m);
        let mut pts: Vec<[f64; 4]> = lattice
            .iter()
            .map(|p| [s(p[0]), s(p[1]), s(p[2]), 0.0])
            .collect();
        pts.push([s(2.625), s(2.25), s(1.125), 2f64.powi(2 * k)]);
        flat(&pts)
    };
    for (opts, name) in [(ALPHA, "alpha"), (KFOLD, "kfold"), (DCECH, "dcech")] {
        let want = canonical(regular_triangulation_3d(&input(0, 32), opts).unwrap());
        let mut refused_from = None;
        for m in (0..=400).step_by(5) {
            let got = regular_triangulation_3d(&input(m, 511), opts).map(canonical);
            let accepted = exact_or_refused(got, &want, &format!("{name} m = {m}"));
            match (accepted, refused_from) {
                (false, None) => refused_from = Some(m),
                (true, Some(r)) => panic!("{name}: refused at m = {r} but accepted at m = {m}"),
                _ => {}
            }
        }
        let r = refused_from.expect("spacing 2^-400 under weight 2^1022 cannot be exact");
        assert!(r > 100, "{name}: refused already at m = {r}");
    }
}

#[test]
fn coordinates_and_weights_near_the_double_range_are_exact_or_refused() {
    // A power-of-two scale of the coordinates (and of the weights by its
    // square) changes no exact sign, so the result is the unit one. The exact
    // heights need neither centring nor lifting, so every scale below is accepted.
    let mut rng = Rng(808);
    let base: Vec<[f64; 4]> = (0..40)
        .map(|_| [rng.next(), rng.next(), rng.next(), 0.02 * rng.next()])
        .collect();
    let scaled = |k: i32, weights: bool| {
        let pts: Vec<[f64; 4]> = base
            .iter()
            .map(|p| {
                let w = if weights {
                    super::times_pow2(p[3], 2 * k)
                } else {
                    0.0
                };
                [
                    super::times_pow2(p[0], k),
                    super::times_pow2(p[1], k),
                    super::times_pow2(p[2], k),
                    w,
                ]
            })
            .collect();
        flat(&pts)
    };
    for (opts, name) in [(ALPHA, "alpha"), (KFOLD, "kfold"), (DCECH, "dcech")] {
        for weights in [false, true] {
            if weights && name == "dcech" {
                continue;
            }
            let want = canonical(regular_triangulation_3d(&scaled(0, weights), opts).unwrap());
            let top = if weights { 511 } else { 1023 };
            for k in [
                -1000, -480, -300, 300, 500, 510, 511, 900, 1000, 1015, 1018, 1020, 1022, 1023,
            ] {
                // The weights scale by 2^2k; below 2^-480 they would leave
                // the normal range and the input would not be a scaled copy.
                if k > top || (weights && k < -480) {
                    continue;
                }
                let got = regular_triangulation_3d(&scaled(k, weights), opts).map(canonical);
                let accepted =
                    exact_or_refused(got, &want, &format!("{name} weights {weights} 2^{k}"));
                assert!(accepted, "{name} weights {weights}: 2^{k} refused");
            }
        }
    }
    // k-fold weights spanning more than the double range.
    // The exact heights need only each weight scaled (by 2^-30 here, the
    // coordinates by 2^-15), so it is accepted, and the result is the
    // regular triangulation of the scaled sites.
    let mut pts: Vec<[f64; 4]> = base.iter().map(|p| [p[0], p[1], p[2], 0.0]).collect();
    pts[0][3] = 1e308;
    pts[1][3] = -1e308;
    let t = regular_triangulation_3d(&flat(&pts), KFOLD).unwrap();
    let (rows, s) = super::scaled_to_exact_range(&flat(&pts));
    assert_eq!(s, -15);
    let q3: Vec<[f64; 3]> = rows.chunks_exact(4).map(|r| [r[0], r[1], r[2]]).collect();
    let w: Vec<f64> = rows.chunks_exact(4).map(|r| r[3]).collect();
    certify(&q3, &w, &t.tets);
    assert!(
        t.hidden[1] && !t.hidden[0],
        "the light site is hidden, the heavy one kept"
    );
}

fn rt3(pts: &[[f64; 3]], h: &[f64], requested: &[u32]) -> Option<delaunay3::Triangulation3> {
    let raw_rt3 =
        |order: &[u32]| delaunay3::regular_triangulation_3d(pts, h, order, Tie::Lower).unwrap();
    let result = raw_rt3(requested);
    if !(0..pts.len()).any(|i| (i + 1..pts.len()).any(|j| pts[i] == pts[j])) {
        let morton = morton(pts);
        let a = raw_rt3(&morton);
        let b = raw_rt3(&order::brio_order(&morton));
        match (a, b) {
            (Some(a), Some(b)) => {
                assert_eq!(
                    insertion_tests::cells(&a.tets),
                    insertion_tests::cells(&b.tets)
                );
                assert_eq!(a.hidden, b.hidden);
                assert_eq!(a.stats.repeated, b.stats.repeated);
            }
            (None, None) => {}
            _ => panic!("flatness changed with insertion order"),
        }
    }
    result
}
