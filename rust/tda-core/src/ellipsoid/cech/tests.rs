use super::*;
use crate::ellipsoid::{fit_ellipsoids, pair_minimal_intersection_radius, AxesMode};

/// An ellipsoid given by its precision matrix `M` (all the MIR solver reads).
fn precision(m: [f64; 4], c: [f64; 2]) -> Ellipsoid {
    Ellipsoid {
        dim: 2,
        center: c.to_vec(),
        inverse_shape: m.to_vec(),
        ..Ellipsoid::default()
    }
}

fn cloud(seed: u32, n: usize, dim: usize) -> Vec<f64> {
    let mut a = seed;
    (0..n * dim)
        .map(|_| {
            a = a.wrapping_add(0x6d2b_79f5);
            let mut t = a;
            t = (t ^ (t >> 15)).wrapping_mul(t | 1);
            t ^= t.wrapping_add((t ^ (t >> 7)).wrapping_mul(t | 61));
            2.0 * f64::from(t ^ (t >> 14)) / 4_294_967_296.0 - 1.0
        })
        .collect()
}

#[test]
fn local_dual_bounds_at_the_limits_of_squaring() {
    let ball = |x| precision([1., 0., 0., 1.], [x, 0.]);
    let a = ball(0.);
    let mut scratch = MirScratch::default();
    // The exact optimum of two identical disks is half their separation.
    // At the midpoint each squared norm is the least subnormal, but
    // the two half-weighted terms round to zero. The Newton slope
    // vanishes although the rounded certificate gap is still positive.
    let radius = 2.0f64.powi(-537);
    let b = ball(2. * radius);
    let ev = mir_eval(&[&a, &b], 2, 2, &[0., 0., 2. * radius, 0.], &[0.5, 0.5]);
    assert_eq!(
        (ev.q[0], ev.q[1], ev.h),
        (f64::from_bits(1), f64::from_bits(1), 0.)
    );
    let raw = solve_offsets(
        &[&a, &b],
        2,
        &[0., 0., 2. * radius, 0.],
        1e-9,
        1,
        &mut scratch,
    );
    assert!(!raw.converged);
    // Both squared norms overflow in the original units. A nonfinite
    // Newton solution cannot certify a finite radius.
    let c = ball(f64::MAX);
    let raw = solve_offsets(&[&a, &c], 2, &[0., 0., f64::MAX, 0.], 1e-9, 8, &mut scratch);
    assert!(!raw.converged);
    assert_eq!(raw.iterations, 1);
    assert_eq!(raw.radius_upper, f64::INFINITY);
    for (second, expected) in [(&b, radius), (&c, f64::MAX * 0.5)] {
        let cert = mir(&[&a, second], 1e-9, 1).unwrap();
        assert!(cert.converged);
        assert_eq!(cert.radius, expected);
        assert_eq!((cert.radius_lower, cert.radius_upper), (expected, expected));
        assert_eq!(cert.witness[..2], [expected, 0.]);
        assert_eq!(cert.weights[..2], [0.5, 0.5]);
    }
    let left = ball(-f64::MAX);
    let opposite = mir(&[&left, &c], 1e-9, 1).unwrap();
    assert_eq!(opposite.radius, f64::MAX);
    assert_eq!(opposite.witness[..2], [0., 0.]);
}

#[test]
fn the_published_counterexample_has_mir_4_87() {
    // arXiv:2606.01548 Section 2.4: the MIR is about 4.87, while the minimal
    // enclosing ellipse of the centres has radius 1.
    let e1 = precision([36.0, 28.0, 28.0, 36.0], [0.0, 0.0]);
    let e2 = precision([64.0, 0.0, 0.0, 16.0], [1.0, 0.0]);
    let e3 = precision([16.0, 0.0, 0.0, 64.0], [0.0, 1.0]);
    let c = mir(&[&e1, &e2, &e3], 1e-12, 256).unwrap();
    assert!(c.converged);
    assert!(
        (c.radius_lower - 4.870561397481).abs() < 1e-11,
        "{}",
        c.radius_lower
    );
    assert!(c.radius_upper - c.radius_lower <= 1e-12 * c.radius_upper);
    // The witness certifies the upper bound.
    let worst = family_worst_sq_norm(&[&e1, &e2, &e3], &c.witness);
    assert!(worst.sqrt() <= c.radius_upper * (1.0 + 1e-15));
}

#[test]
fn single_and_coincident_families_are_born_at_zero() {
    let e = precision([2.0, 0.0, 0.0, 1.0], [0.5, -1.0]);
    let c = mir(&[&e], 1e-10, 128).unwrap();
    assert_eq!(
        (c.radius_lower, c.radius_upper, c.weights[0]),
        (0.0, 0.0, 1.0)
    );
    assert_eq!(c.witness[..2], [0.5, -1.0]);
    let f = precision([1.0, 0.0, 0.0, 5.0], [0.5, -1.0]);
    let c = mir(&[&e, &f, &e], 1e-10, 128).unwrap();
    assert_eq!((c.radius_lower, c.iterations), (0.0, 0));
    assert_eq!(c.weights[..3], [1.0 / 3.0; 3]);
}

#[test]
fn two_members_agree_with_the_pair_solver() {
    // MIR({a, b}) is the pairwise touch radius; two different certified
    // solvers, so equal within their tolerances, not to the bit.
    let pts = cloud(7, 30, 3);
    let o = Options {
        neighborhood_size: 6,
        axes_ratio: 4.0,
        ..Options::default()
    };
    let fits = fit_ellipsoids(&pts, 3, &o).unwrap();
    for i in 0..10 {
        let (a, b) = (&fits[i], &fits[i + 10]);
        let p = pair_minimal_intersection_radius(a, b, 1e-12, 200).unwrap();
        let m = mir(&[a, b], 1e-12, 256).unwrap();
        assert!((m.radius_lower - p.radius).abs() <= 1e-9 * p.radius, "{i}");
    }
}

#[test]
fn large_families_take_the_best_basis_and_lift_its_certificate() {
    // 2D: families of more than 3 go through the 3-subsets.
    let pts = cloud(11, 12, 2);
    let o = Options {
        neighborhood_size: 4,
        axes_mode: AxesMode::PcaSingularValues,
        ..Options::default()
    };
    let fits = fit_ellipsoids(&pts, 2, &o).unwrap();
    let fam: Vec<&Ellipsoid> = fits[..6].iter().collect();
    let all = mir(&fam, 1e-10, 128).unwrap();
    let mut best = 0.0f64;
    for a in 0..6 {
        for b in a + 1..6 {
            for c in b + 1..6 {
                best = best.max(
                    mir(&[fam[a], fam[b], fam[c]], 1e-10, 128)
                        .unwrap()
                        .radius_lower,
                );
            }
        }
    }
    assert_eq!(all.radius_lower, best);
    assert_eq!(all.family_size, 6);
    assert!(all.weights[..6].iter().filter(|&&w| w != 0.0).count() <= 3);
    // Monotone: a family is born no earlier than any of its subfamilies.
    let five = mir(&fam[..5], 1e-10, 128).unwrap();
    assert!(all.radius_lower >= five.radius_lower);
}

#[test]
fn bad_families_are_refused_with_the_cpp_texts() {
    let e = precision([1.0, 0.0, 0.0, 1.0], [0.0, 0.0]);
    assert_eq!(
        mir(&[], 1e-10, 128),
        Err(Error::Invalid(
            "ellipsoid_mir: need at least one ellipsoid".into()
        ))
    );
    assert_eq!(
        mir(&[&e; 17], 1e-10, 128),
        Err(Error::Invalid(
            "ellipsoid_mir: family size 17 exceeds the supported maximum 16".into()
        ))
    );
    assert_eq!(
        mir(&[&e], 0.0, 128),
        Err(Error::Invalid(
            "ellipsoid_mir: tolerance must be positive".into()
        ))
    );
    assert_eq!(
        mir(&[&e], 1e-10, 0),
        Err(Error::Invalid(
            "ellipsoid_mir: max_iterations must be positive".into()
        ))
    );
}

#[test]
fn the_complex_halves_the_values_and_keeps_the_rips_edges() {
    let pts = cloud(3, 14, 2);
    let c = complex(&pts, 2, 4, 2.0, 2, 0.6).unwrap();
    let rips = crate::ellipsoid::rips_complex(&pts, 2, 4, 2.0, 1, 1.2).unwrap();
    // Same edges; the nerve's values are the radius, half the Rips-type's.
    let mut c = c;
    let mut rips = rips;
    c.prepare(true, false).unwrap();
    rips.prepare(true, false).unwrap();
    let edges = |x: &Complex| -> Vec<(Vec<i32>, f64)> {
        (0..x.values().len())
            .filter(|&i| x.offsets()[i + 1] - x.offsets()[i] == 2)
            .map(|i| {
                let (a, b) = (x.offsets()[i] as usize, x.offsets()[i + 1] as usize);
                (x.vertices()[a..b].to_vec(), x.values()[i])
            })
            .collect()
    };
    let mut ce = edges(&c);
    let mut re: Vec<(Vec<i32>, f64)> = edges(&rips)
        .into_iter()
        .map(|(v, f)| (v, f / 2.0))
        .collect();
    ce.sort_by(|a, b| a.0.cmp(&b.0));
    re.sort_by(|a, b| a.0.cmp(&b.0));
    assert_eq!(ce, re);
    assert_eq!(
        complex(&pts, 2, 4, 2.0, -1, 0.6).unwrap_err(),
        Error::Invalid("maxSimplexDim must be non-negative, got -1".into())
    );
    assert_eq!(
        complex(&pts, 2, 4, 2.0, 16, 0.6).unwrap_err(),
        Error::Invalid("ellipsoidal_cech_complex: maxSimplexDim must be at most 15, got 16".into())
    );
}

#[test]
fn the_budget_is_a_runtime_error() {
    let pts = cloud(5, 10, 2);
    let o = CechOptions {
        fit: Options {
            neighborhood_size: 3,
            ..Options::default()
        },
        max_simplices: 12,
        ..CechOptions::default()
    };
    assert_eq!(
        simplices(&pts, 2, &o).unwrap_err(),
        Error::TooLarge(
            "ellipsoidal_cech_complex: more than 12 simplices; use a smaller maxRadius or maxSimplexDim"
                .into()
        )
    );
}

#[test]
fn without_a_cutoff_the_nerve_is_counted_before_it_is_solved() {
    // No cutoff: every set of at most four of the 8 points is a simplex,
    // 8 + 28 + 56 + 70 = 162 of them.
    let pts = cloud(7, 8, 2);
    let opts = |max_simplices| CechOptions {
        fit: Options {
            neighborhood_size: 3,
            ..Options::default()
        },
        max_simplex_dimension: 3,
        max_simplices,
        ..CechOptions::default()
    };
    assert_eq!(simplices(&pts, 2, &opts(162)).unwrap().values.len(), 162);
    assert_eq!(
        simplices(&pts, 2, &opts(161)).unwrap_err(),
        Error::TooLarge(
            "ellipsoidal_cech_complex: more than 161 simplices; use a smaller maxRadius or maxSimplexDim"
                .into()
        )
    );
    // The default budget is the explicit complex's limit: 30 points up to
    // dimension 15 are refused at once.
    let pts = cloud(7, 30, 2);
    let o = CechOptions {
        max_simplex_dimension: 15,
        ..opts(MAX_SIMPLICES)
    };
    assert_eq!(CechOptions::default().max_simplices, MAX_SIMPLICES);
    assert!(matches!(simplices(&pts, 2, &o), Err(Error::TooLarge(_))));
    // So is a cutoff that one point reaches from every ellipsoid: the
    // centroid lies in all 30 at a radius below 10.
    let mut far = o.clone();
    far.fit.max_filtration = 20.0;
    assert!(matches!(simplices(&pts, 2, &far), Err(Error::TooLarge(_))));
    // A cutoff below that radius is left to the nerve's own budget: 8 points
    // to dimension 3 at a small cutoff keep fewer than every set.
    let pts = cloud(7, 8, 2);
    let mut near = opts(161);
    near.fit.max_filtration = 0.5;
    assert!(simplices(&pts, 2, &near).unwrap().values.len() < 162);
    let mut wide = opts(161);
    wide.fit.max_filtration = 1e3;
    assert!(matches!(simplices(&pts, 2, &wide), Err(Error::TooLarge(_))));
}

#[test]
fn a_candidate_is_never_inherited_from_an_edge() {
    // Edges carry no witness (the header's has_witness is false for them).
    // With the third point at the origin, a zero witness and a zero upper
    // radius would "cover" it; the triangle must still get its own MIR, the
    // circumradius of an acute triangle, above half of every edge.
    let pts = [1.0, 0.2, 0.2, 1.0, 0.0, 0.0];
    let opts = CechOptions {
        fit: Options {
            neighborhood_size: 3,
            axes_ratio: 1.0,
            ..Options::default()
        },
        ..CechOptions::default()
    };
    let s = simplices(&pts, 2, &opts).unwrap();
    assert_eq!(s.values.len(), 7);
    let (edges, triangle) = (&s.values[3..6], s.values[6]);
    assert!(edges.iter().all(|&e| triangle > e), "{triangle} {edges:?}");
    // Circumradius of (1, 0.2), (0.2, 1), (0, 0).
    assert!(
        (triangle - 0.612_825_877_028_341_1).abs() < 1e-8,
        "{triangle}"
    );
}

#[test]
fn ellipse_edge_and_face_tie() {
    // Independent NumPy PCA and SciPy intersections of the 21 pairs and
    // 35 triples give 23 edge contacts and one positive H1 interval in GUDHI.
    let p = [
        1.03, 0.01, 0.78, 0.61, 0.01, 1.05, -0.6, 0.8, -1.0, 0.0, 0.01, -0.98, 0.6, -0.8,
    ];
    let bars = persistence(&p, 2, 4, 2.0, 2, f64::INFINITY, 2).unwrap();
    let loops: Vec<_> = bars
        .iter()
        .filter(|b| b.dim == 1 && b.death > b.birth)
        .collect();
    assert_eq!(loops.len(), 1, "{loops:?}");
    assert!((loops[0].birth - 0.8412099102346904).abs() < 1e-6);
    assert!((loops[0].death - 1.9054046634371795).abs() < 1e-9);

    let mut c = complex(&p, 2, 4, 2.0, 2, f64::INFINITY).unwrap();
    c.prepare(true, false).unwrap();
    let values: std::collections::HashMap<_, _> = c
        .offsets()
        .windows(2)
        .zip(c.values())
        .map(|(w, &r)| (&c.vertices()[w[0] as usize..w[1] as usize], r))
        .collect();
    let mut ties = 0;
    for (&s, &r) in &values {
        if let &[a, b, c] = s {
            let longest = values[&[a, b][..]]
                .max(values[&[a, c][..]])
                .max(values[&[b, c][..]]);
            ties += usize::from(r == longest);
        }
    }
    assert_eq!(ties, 23);
    let edge = values[&[0, 4][..]];
    assert!((edge - 1.8239544052133159).abs() < 2e-6);
    let mut cut = complex(&p, 2, 4, 2.0, 2, edge).unwrap();
    cut.prepare(true, false).unwrap();
    for face in [[0, 4, 5], [0, 4, 6]] {
        assert_eq!(values[&face[..]], edge);
        assert!(cut
            .offsets()
            .windows(2)
            .any(|w| cut.vertices()[w[0] as usize..w[1] as usize] == face));
    }
}

#[test]
fn an_acute_triangle_keeps_its_short_positive_interval() {
    // Unit disks. An obtuse triangle fills on its longest edge, but even
    // just above the right-angle case the circumradius is strictly larger.
    let h = 1.0004_f64;
    let p = [-1.0, 0.0, 1.0, 0.0, 0.0, h];
    let bars = persistence(&p, 2, 3, 1.0, 2, f64::INFINITY, 2).unwrap();
    let loops: Vec<_> = bars
        .iter()
        .filter(|b| b.dim == 1 && b.death > b.birth)
        .collect();
    assert_eq!(loops.len(), 1);
    assert!((loops[0].birth - 1.0).abs() < 1e-12);
    assert!((loops[0].death - (1.0 + h * h) / (2.0 * h)).abs() < 1e-12);
}

#[test]
fn tetrahedron_supported_by_a_face_or_by_all_four_points() {
    // The base has circumcentre (0, 7/8, 0) and radius 25/8. Moving
    // the apex just outside this ball creates a short H2 interval.
    let r = 25.0 / 8.0;
    for h in [r - 0.001, r + 0.001] {
        for apex_first in [true, false] {
            let mut points = [
                [-3.0, 0.0, 0.0],
                [3.0, 0.0, 0.0],
                [0.0, 4.0, 0.0],
                [0.0, 0.875, h],
            ];
            if apex_first {
                points.rotate_right(1);
            }
            let bars = persistence(points.as_flattened(), 3, 4, 1.0, 3, f64::INFINITY, 2).unwrap();
            let h2: Vec<_> = bars
                .iter()
                .filter(|b| b.dim == 2 && b.death > b.birth)
                .collect();
            if h < r {
                assert!(h2.is_empty(), "{h2:?}");
            } else {
                assert_eq!(h2.len(), 1);
                assert!((h2[0].birth - r).abs() < 1e-12);
                assert!((h2[0].death - (r * r + h * h) / (2.0 * h)).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn ellipsoid_contact_is_unchanged_by_a_duplicate_or_an_interior_point() {
    // Adding a duplicate cannot change a pair contact. All points lie
    // on a line, so the same endpoints also support every tetrahedron.
    for dim in [2, 3] {
        let mut points = vec![0.0; 4 * dim];
        for (i, t) in [0.0, 0.25, 1.0, 1.0].iter().enumerate() {
            points[dim * i] = *t;
            points[dim * i + 1] = 0.75 * t;
        }
        let s = simplices(
            &points,
            dim,
            &CechOptions {
                fit: Options {
                    neighborhood_size: 4,
                    axes_ratio: 2.0,
                    ..Options::default()
                },
                max_simplex_dimension: 3,
                ..CechOptions::default()
            },
        )
        .unwrap();
        let edge = s.values[5]; // (0, 2)
        assert!((edge - 0.625).abs() < 1e-12);
        assert_eq!(s.values[10], edge); // (0, 1, 2)
        assert_eq!(s.values[12], edge); // (0, 2, 3)
        assert_eq!(s.values[14], edge);
    }
}

#[test]
fn an_unconverged_pair_cannot_replace_a_tighter_intersection_bound() {
    // The same SciPy contact as in ellipse_edge_and_face_tie. Stop the
    // pair solve before its lower bound is accurate enough to reuse.
    let p = [
        1.03, 0.01, 0.78, 0.61, 0.01, 1.05, -0.6, 0.8, -1.0, 0.0, 0.01, -0.98, 0.6, -0.8,
    ];
    let opts = CechOptions {
        fit: Options {
            neighborhood_size: 4,
            axes_ratio: 2.0,
            solver_tolerance: 1e-12,
            solver_max_iterations: 1,
            ..Options::default()
        },
        ..CechOptions::default()
    };
    let s = simplices(&p, 2, &opts).unwrap();
    let radius = |vertices: &[u32]| {
        let i = s
            .offsets
            .windows(2)
            .position(|w| &s.vertices[w[0] as usize..w[1] as usize] == vertices)
            .unwrap();
        s.values[i]
    };
    let reference = 1.8239544052133159;
    assert!(radius(&[0, 4]) < reference - 1e-6);
    assert!((radius(&[0, 4, 5]) - reference).abs() < 1e-9);
}
