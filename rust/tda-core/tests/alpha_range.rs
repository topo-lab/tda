//! A square's sides meet at half its side length, its diagonals at
//! 1/sqrt(2) times that length. Compare the squared endpoints by exponent.
use topolab_tda::alpha::{alpha_bulk, alpha_persistence};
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
fn flattening_a_triangulated_hull_removes_only_the_outer_face_and_its_long_edge() {
    use topolab_tda::alpha::weighted::{alpha_cells, filtration_from_cells};

    // Start with a point just inside the triangle. Move it onto the base
    // while retaining the incident cells for the limiting filtration.
    let mut points = [
        0., 0., 0., 0., 1., 0.125, 0., 0., 2., 0., 0., 0., 1., 1., 0., 0.,
    ];
    let cells = alpha_cells(&points).unwrap();
    assert_eq!(filtration_from_cells(&points, cells.clone()).count(2), 3);
    points[5] = 0.;
    let flat = filtration_from_cells(&points, cells);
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
