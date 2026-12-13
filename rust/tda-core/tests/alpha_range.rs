//! A square's sides meet at half its side length, its diagonals at
//! 1/sqrt(2) times that length. Compare the squared endpoints by exponent.
use topolab_tda::alpha::{alpha_bulk, alpha_persistence};
use topolab_tda::coupled_alpha::{coupled_alpha_complex_2d, CoupledAlphaError};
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
    let edge = |s| coupled_alpha_complex_2d(&[0., 0., s, 0.], &[0., 1.], f64::INFINITY, 1);
    assert_eq!(edge(0.).unwrap().values, [0.; 3]);
    assert_eq!(
        edge(2f64.powi(-536)).unwrap().values,
        [0., 0., f64::from_bits(1)]
    );
    for (k, m) in [(-600, SMALL), (530, LARGE)] {
        assert_eq!(
            edge(2f64.powi(k)).unwrap_err(),
            CoupledAlphaError::InvalidArgument(format!("coupled_alpha_complex_2d: {m}"))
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
            let c = cech_complex_checked(&p, dim as i32, f64::INFINITY, 1).unwrap();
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
        assert_eq!(edge(s).unwrap().values(), [0., 0., s / 2.]);
    }
    assert!(
        matches!(edge(unit), Err(ellipsoid::Error::Invalid(m)) if m.contains("rescale the points"))
    );
}

#[test]
fn extreme_ellipsoids_match_rescaled_contacts() {
    let text = include_str!("../../../test/fixtures/ellipsoid_rust/cech_engine.txt");
    let line = text
        .lines()
        .filter(|l| l.starts_with("cech ") || l.starts_with("mir "))
        .nth(447)
        .unwrap();
    let p: Vec<f64> = text
        .split_once(line)
        .unwrap()
        .1
        .lines()
        .nth(1)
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
