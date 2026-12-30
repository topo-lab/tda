//! A square's sides meet at half its side length, its diagonals at
//! 1/sqrt(2) times that length. Compare the squared endpoints by exponent.
use topolab_tda::alpha::{alpha_bulk, alpha_persistence};
use topolab_tda::chromatic_alpha::coupled_alpha_complex;
use topolab_tda::ellipsoid::{self, cech, Options};
use topolab_tda::geometry::cech::cech_complex_checked;
use topolab_tda::Error;

const SMALL: &str =
    "a nonzero squared radius rounds to zero in double precision; rescale the points";
const LARGE: &str = "a squared radius overflows double precision; rescale the points";

fn square(k: i32) -> [f64; 16] {
    let s = 2f64.powi(k);
    [0., 0., 0., 0., s, 0., 0., 0., s, s, 0., 0., 0., s, 0., 0.]
}

#[test]
fn square_endpoints() {
    for (k, birth, death) in [
        (0, 0.25, 0.5),
        (-536, f64::from_bits(1), f64::from_bits(2)),
        (512, 2f64.powi(1022), 2f64.powi(1023)),
    ] {
        let (diagram, _) = alpha_persistence(&square(k), 0., None, 2).unwrap();
        let h1: Vec<_> = diagram
            .iter()
            .filter(|p| p.dim == 1)
            .map(|p| (p.birth, p.death))
            .collect();
        assert_eq!(h1, [(birth, death)]);
    }
}

#[test]
fn refuse_unrepresentable_endpoints() {
    for (k, message) in [(-600, SMALL), (-537, SMALL), (513, LARGE), (530, LARGE)] {
        let want = Error::InvalidInput(message.into());
        assert_eq!(
            alpha_persistence(&square(k), 0., None, 2).unwrap_err(),
            want
        );
        assert_eq!(alpha_bulk(&square(k), 1.).unwrap_err(), want);
    }
}

/// The corners of a square and of a cube, of side 2 s, weighted so that one
/// sphere is orthogonal to all but the first, whose weight of 2^-74 is 2^-1074
/// of the squares: it alone decides the triangulation, by which every other
/// simplex has the first corner's value.
#[test]
fn a_weight_far_below_the_squares_counts() {
    let s = 2f64.powi(500);
    let least = 2f64.powi(-74);
    for dimension in [2, 3] {
        let corners = 1 << dimension;
        let rows: Vec<f64> = (0..corners)
            .flat_map(|i: u32| {
                let side = |d: u32| match d < dimension {
                    true => [s, -s][(i >> d & 1) as usize],
                    false => 0.0,
                };
                let weight = 4.0 * s * s * f64::from(i.count_ones());
                [
                    side(0),
                    side(1),
                    side(2),
                    if i == 0 { least } else { weight },
                ]
            })
            .collect();
        let (diagram, _) = alpha_persistence(&rows, 0., None, 2).unwrap();
        let pairs: Vec<_> = diagram.iter().map(|p| (p.dim, p.birth, p.death)).collect();
        // The heaviest corner, and nothing else that lasts.
        let heaviest = -4.0 * s * s * f64::from(dimension);
        assert_eq!(pairs, [(0, heaviest, f64::INFINITY)]);
        let values = alpha_bulk(&rows, 0.).unwrap().filtration.values;
        let top = &values[dimension as usize];
        assert_eq!(top.len(), [2, 6][dimension as usize - 2]);
        assert!(top.iter().all(|&v| v == -least), "{top:?}");
    }
}

/// Two of the points are so close that the square of the volume is far below
/// the least normal double, or zero.
#[test]
fn a_needle_keeps_its_radius() {
    for k in 480..=534 {
        let h = 1.2 * 2f64.powi(-k);
        let rows = [
            0., 0., 0., 0., 1., 0., 0., 0., 0., 1.1, 0., 0., 0., 0., h, 0.,
        ];
        let values = alpha_bulk(&rows, 0.).unwrap().filtration.values;
        // (1 + 1.1^2 + h^2) / 4
        let ratio = values[3][0] / 0.5525;
        assert!((ratio - 1.0).abs() < 1e-13, "2^-{k}: {ratio}");
    }
}

#[test]
fn weighted_zero_and_both_signs_of_underflow() {
    // Equal weights of one least subnormal. The exact edge value, in
    // those units, is (x^2 + y^2 + z^2)/4 - 1.
    let unit = f64::from_bits(1);
    let s = 2f64.powi(-537);
    let edge = |x, y, z| alpha_bulk(&[0., 0., 0., unit, x * s, y * s, z * s, unit], 0.);
    assert_eq!(edge(2., 0., 0.).unwrap().filtration.values[1], [0.]);
    assert_eq!(edge(0., 0., 0.).unwrap().filtration.values[0], [-unit]);
    assert_eq!(edge(2., 2., 0.).unwrap().filtration.values[1], [unit]);
    for xyz in [(1., 1., 1.), (2., 1., 0.), (1., 1., 0.)] {
        assert_eq!(
            edge(xyz.0, xyz.1, xyz.2).unwrap_err(),
            Error::InvalidInput(SMALL.into())
        );
    }
}

#[test]
fn coupled_edge_range() {
    let edge = |s| coupled_alpha_complex(&[0., 0., s, 0.], 2, &[0, 1], f64::INFINITY, Some(1));
    assert_eq!(edge(0.).unwrap().values, [0.; 3]);
    assert_eq!(
        edge(2f64.powi(-536)).unwrap().values,
        [0., 0., f64::from_bits(1)]
    );
    for (k, m) in [(-600, SMALL), (530, LARGE)] {
        assert_eq!(
            edge(2f64.powi(k)).unwrap_err(),
            Error::InvalidInput(m.into())
        );
    }
}

#[test]
fn cech_uses_the_radius() {
    let unit = f64::from_bits(1);
    for dim in [1, 3, 4, 5] {
        let mut p = vec![0.; dim * 2];
        for s in [0., 2. * unit, 2f64.powi(-600), 2f64.powi(530)] {
            p[dim] = s;
            let mut c = cech_complex_checked(&p, dim as i32, f64::INFINITY, 1).unwrap();
            c.prepare(true, false).unwrap();
            assert_eq!(c.values(), [0., 0., s / 2.]);
        }
        p[dim] = unit;
        assert!(
            matches!(cech_complex_checked(&p,dim as i32,f64::INFINITY,1),Err(Error::InvalidInput(m)) if m.contains("rescale the points"))
        );
    }
}

#[test]
fn ellipsoid_unit_balls() {
    let unit = f64::from_bits(1);
    let edge = |s| cech::complex(&[0., 0., s, 0.], 2, 2, 1., 1, 0.);
    for s in [0., 2. * unit, 2f64.powi(-600), 2f64.powi(530)] {
        let mut c = edge(s).unwrap();
        c.prepare(true, false).unwrap();
        assert_eq!(c.values(), [0., 0., s / 2.]);
    }
    assert!(
        matches!(edge(unit), Err(ellipsoid::Error::Invalid(m)) if m.contains("rescale the points"))
    );
}

#[test]
fn contact_radius_and_rips_edge_use_their_own_units() {
    let unit = f64::from_bits(1);
    let opts = Options {
        axes_ratio: 1.,
        ..Options::default()
    };
    let pair = |a, b| {
        let balls = ellipsoid::fit_ellipsoids(&[a, 0., b, 0.], 2, &opts).unwrap();
        ellipsoid::pair_minimal_intersection_radius(&balls[0], &balls[1], 1e-6, 64)
    };
    let edges = |a, b| ellipsoid::rips_edges(&[a, 0., b, 0.], 2, &opts);
    assert_eq!(pair(0., 0.).unwrap().radius, 0.);
    assert_eq!(pair(0., 2. * unit).unwrap().radius, unit);
    assert!(matches!(pair(0., unit), Err(ellipsoid::Error::Invalid(_))));
    assert_eq!(edges(0., unit).unwrap().edges[0].filtration, unit);
    assert_eq!(pair(-f64::MAX, f64::MAX).unwrap().radius, f64::MAX);
    assert!(matches!(
        edges(-f64::MAX, f64::MAX),
        Err(ellipsoid::Error::Invalid(_))
    ));
}

#[test]
fn extreme_ellipsoids_match_rescaled_contacts() {
    let text = include_str!("../../../test/fixtures/ellipsoid_rust/cech_engine.txt");
    let mut lines = text.lines();
    lines
        .by_ref()
        .filter(|l| l.starts_with("cech ") || l.starts_with("mir "))
        .nth(447)
        .unwrap();
    let p: Vec<f64> = lines
        .next()
        .unwrap()
        .split_whitespace()
        .skip(1)
        .map(|x| x.parse().unwrap())
        .collect();
    let opts = Options {
        neighborhood_size: 3,
        axes_mode: ellipsoid::AxesMode::FixedRatio,
        axes_ratio: 1e6,
        ..Options::default()
    };
    let contacts = |scale: f64| {
        let points: Vec<_> = p.iter().map(|x| x * scale).collect();
        let stream = ellipsoid::rips_edges(&points, 2, &opts).unwrap();
        assert_eq!(stream.edges.len(), 741);
        stream
            .edges
            .iter()
            .map(|e| e.filtration / scale)
            .collect::<Vec<_>>()
    };
    let reference = contacts(2f64.powi(-498));
    assert!(reference.iter().all(|x| *x > 0. && x.is_finite()));
    assert_eq!(contacts(1.), reference);
}

#[test]
fn coupled_midpoint_rounds_once() {
    let s = 2f64.powi(-537);
    // 2 s² / 4 is exactly halfway between zero and the least subnormal.
    for d in [1., 1e-140, 1e-159] {
        let result = coupled_alpha_complex(
            &[0., 0., s, s, d, 0.],
            2,
            &[0, 1, 1],
            f64::INFINITY,
            Some(1),
        );
        assert_eq!(result.unwrap_err(), Error::InvalidInput(SMALL.into()));
    }
    // (13² + 15²) s² / 4 is 98.5 subnormal units, a tie to 98.
    let result = coupled_alpha_complex(
        &[0., 0., -13. * s, 15. * s],
        2,
        &[0, 1],
        f64::INFINITY,
        Some(1),
    )
    .unwrap();
    assert_eq!(result.values[2], f64::from_bits(98));
}

#[test]
fn flattening_a_triangulated_hull_removes_only_the_outer_face_and_its_long_edge() {
    use topolab_tda::alpha::weighted::{alpha_cells, filtration_from_cells};

    // Start with a point just inside the triangle. Move it onto the base
    // while retaining the incident cells for the limiting filtration.
    let mut points = [
        0., 0., 0., 0., 1., 0.125, 0., 0., 2., 0., 0., 0., 1., 1., 0., 0.,
    ];
    let cells = alpha_cells(&points).unwrap();
    assert_eq!(
        filtration_from_cells(&points, cells.clone())
            .unwrap()
            .count(2),
        3
    );
    points[5] = 0.;
    let flat = filtration_from_cells(&points, cells).unwrap();
    assert_eq!(flat.simplices[2], [0, 1, 3, 1, 2, 3]);
    assert_eq!(flat.values[2], [0.5, 0.5]);
    assert_eq!(flat.simplices[1], [0, 1, 0, 3, 1, 2, 1, 3, 2, 3]);
    assert_eq!(flat.values[1], [0.25, 0.5, 0.25, 0.25, 0.5]);
    // A fresh triangulation at the limit must give the same filtration.
    let fresh = alpha_bulk(&points, 0.).unwrap().filtration;
    assert_eq!(flat.simplices, fresh.simplices);
    assert_eq!(flat.facets, fresh.facets);
    assert_eq!(flat.values, fresh.values);
}
