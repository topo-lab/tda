use topolab_tda::alpha::{faces::Cells, weighted::filtration_from_cells};
use topolab_tda::geometry::cech::{ball_values, cech_complex, BallLevel};
use topolab_tda::Error;

fn edge(points: &[f64], dim: usize) -> Result<f64, Error> {
    let mut values = [f64::NAN];
    ball_values(
        points,
        dim,
        &mut [BallLevel {
            simplices: &[0, 1],
            facets: &[],
            values: &mut values,
        }],
    )?;
    Ok(values[0])
}

#[test]
fn a_flat_hull_cell_is_pruned_before_testing_the_final_range() {
    // Point 1 separates 0 and 2. Adding the degenerate hull triangle
    // must leave the two true triangles, their facets and radii unchanged.
    let points = [
        0., 0., 0., 0., 1., 0., 0., 0., 2., 0., 0., 0., 1., 1., 0., 0.,
    ];
    let cells = Cells {
        rank: 2,
        best: 0,
        hidden: vec![false; 4],
        cells: vec![0, 1, 3, 1, 2, 3],
    };
    let expected = filtration_from_cells(&points, cells.clone()).unwrap();
    let mut padded = cells;
    padded.cells.extend([0, 1, 2]);
    let pruned = filtration_from_cells(&points, padded).unwrap();
    assert_eq!(pruned.simplices, expected.simplices);
    assert_eq!(pruned.facets, expected.facets);
    assert_eq!(pruned.values, expected.values);
}

#[test]
fn five_dimensional_edges_keep_their_units_and_cutoff() {
    let tiny = f64::from_bits(1);
    for width in [2.0 * tiny, 2f64.powi(-600), 1., 2f64.powi(530)] {
        let mut points = [0.; 10];
        points[5] = width;
        assert_eq!(edge(&points, 5).unwrap(), width / 2.);
        let full = cech_complex(&points, 5, width / 2., 1, 3).unwrap();
        assert_eq!(full.levels[1].values, [width / 2.]);
        if width > 2. * tiny {
            let sparse = cech_complex(&points, 5, tiny, 1, 3).unwrap();
            assert!(sparse.levels.iter().skip(1).all(|l| l.values.is_empty()));
        }
    }
}

#[test]
fn rescaling_cannot_erase_a_coordinate_or_overflow_a_radius() {
    let mut points = [0.; 10];
    points[5] = f64::MAX;
    points[6] = f64::from_bits(1);
    let under = "a nonzero filtration value rounds to zero in double precision; rescale the points";
    assert_eq!(edge(&points, 5), Err(Error::InvalidInput(under.into())));
    assert!(matches!(cech_complex(&points,5,f64::INFINITY,1,3),
                     Err(Error::InvalidInput(m)) if m==under));

    let over = "a filtration value overflows double precision; rescale the points";
    for dim in [2, 5] {
        let mut corners = vec![-f64::MAX; dim];
        corners.extend(vec![f64::MAX; dim]);
        assert_eq!(edge(&corners, dim), Err(Error::InvalidInput(over.into())));
        assert!(matches!(cech_complex(&corners,dim,f64::INFINITY,1,3),
                         Err(Error::InvalidInput(m)) if m==over));
    }
}

#[test]
fn finite_edges_do_not_guarantee_a_representable_circumradius() {
    // The acute triangle has half base 0.9 and altitude 1.55 in units
    // of MAX. Its circumradius is (1.55^2 + 0.9^2) / (2 * 1.55) > 1.
    let p = [1., 0., -0.55, 0.9, -0.55, -0.9].map(|x| x * f64::MAX);
    let embedded = [p[0], p[1], 0., p[2], p[3], 0., p[4], p[5], 0.];
    assert!(matches!(cech_complex(&embedded,3,f64::INFINITY,2,7),
                     Err(Error::InvalidInput(m)) if m.contains("overflows")));
    let edges = cech_complex(&p, 2, f64::INFINITY, 1, 7).unwrap();
    assert_eq!(edges.levels[1].values.len(), 3);
    assert!(edges.levels[1].values.iter().all(|v| v.is_finite()));
    assert!(matches!(cech_complex(&p,2,f64::INFINITY,2,7),
                     Err(Error::InvalidInput(m)) if m.contains("overflows")));
}

#[test]
fn scaling_preserves_the_edge_budget_and_rejects_a_lost_distance() {
    let mut points = [0.; 10];
    points[5] = 2f64.powi(600);
    assert!(matches!(
        cech_complex(&points, 5, f64::INFINITY, 1, 2),
        Err(Error::TooLarge(_))
    ));
    // A common coordinate of 1 keeps the builder in the original units.
    // The two points still differ by one least subnormal.
    points[0] = 1.;
    points[5] = 1.;
    points[6] = f64::from_bits(1);
    assert!(matches!(cech_complex(&points,5,f64::INFINITY,1,3),
                     Err(Error::InvalidInput(m)) if m.contains("rounds to zero")));
}

#[test]
fn ellipsoid_constructors_propagate_range_errors() {
    use topolab_tda::ellipsoid::{self, cech, Options};
    let tiny = f64::from_bits(1);
    let mixed = [0., 0., f64::MAX, tiny];
    let opts = Options {
        axes_ratio: 1.,
        ..Options::default()
    };
    assert!(
        matches!(ellipsoid::fit_ellipsoids(&mixed,2,&opts), Err(ellipsoid::Error::Invalid(m)) if m.contains("rounds to zero"))
    );
    assert!(
        matches!(cech::complex(&mixed,2,2,1.,1,0.), Err(ellipsoid::Error::Invalid(m)) if m.contains("rounds to zero"))
    );
    let wide = [-f64::MAX, 0., f64::MAX, 0.];
    assert!(
        matches!(ellipsoid::rips_complex(&wide,2,2,1.,1,0.), Err(ellipsoid::Error::Invalid(m)) if m.contains("overflows"))
    );
    assert!(
        matches!(cech::complex(&wide,2,1,1.,1,0.), Err(ellipsoid::Error::Invalid(m)) if m.contains("neighborhood_size"))
    );
}

#[test]
fn vertex_only_nerve_needs_no_change_of_units() {
    // An edge solve could not scale these coordinates without losing one.
    // Radius-zero vertices need neither distances nor a change of units.
    let mut points = [0.; 10];
    points[5] = f64::MAX;
    points[6] = f64::from_bits(1);
    let vertices = cech_complex(&points, 5, 1., 0, 2).unwrap();
    assert_eq!(vertices.levels[0].values, [0., 0.]);
    assert_eq!(vertices.len(), 2);
}

#[test]
fn scaled_ball_solve_does_not_report_a_spurious_zero() {
    let mut points = [0.; 10];
    points[0] = 2f64.powi(451);
    points[5] = points[0];
    points[6] = 2f64.powi(-600);
    // The coordinates survive scaling but the normalized squared
    // distance does not. A returned zero would identify distinct points.
    assert!(matches!(edge(&points,5), Err(Error::InvalidInput(m)) if m.contains("rounds to zero")));
}
