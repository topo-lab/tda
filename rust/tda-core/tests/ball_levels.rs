//! Enclosing radii without constructing a triangulation.
use topolab_tda::geometry::cech::{ball_values, check, BallLevel};
use topolab_tda::Error;

#[test]
fn triangles_with_and_without_a_diametral_edge() {
    for d in [2, 3, 4, 5, 9] {
        // Endpoints at (-1,0) and (1,0). With height h > 1 the
        // circumcentre is (0,(h²-1)/(2h)), radius (h²+1)/(2h).
        for (height, radius) in [(0., 1.), (0.5, 1.), (1., 1.), (2., 1.25)] {
            let mut points = vec![0.; 3 * d];
            points[0] = -1.;
            points[d] = 1.;
            points[2 * d + 1] = height;
            let mut edge = [f64::NAN; 3];
            let mut face = [f64::NAN];
            ball_values(
                &points,
                d,
                &mut [
                    BallLevel {
                        simplices: &[0, 1, 0, 2, 1, 2],
                        facets: &[],
                        values: &mut edge,
                    },
                    BallLevel {
                        simplices: &[0, 1, 2],
                        facets: &[2, 1, 0],
                        values: &mut face,
                    },
                ],
            )
            .unwrap();
            assert_eq!(edge[0], 1.);
            let side = (1. + height * height).sqrt() / 2.;
            for x in &edge[1..] {
                assert!((x - side).abs() <= side * 2f64.powi(-44));
            }
            assert!((face[0] - radius).abs() <= radius * 2f64.powi(-44));
        }
    }
}

#[test]
fn invalid_levels_fail_before_writing_any_radii() {
    for (dim, edge, facets, why) in [
        (0, &[0, 1][..], &[0, 0, 0][..], "points length"),
        (2, &[0, 1], &[0, 0, 0], "points length"),
        (1, &[0], &[0, 0, 0], "agree in length"),
        (1, &[0, 3], &[0, 0, 0], "vertex id out of range"),
        (1, &[0, 1], &[0, 0], "agree in length"),
        (1, &[0, 1], &[0, 0, 1], "facet index out of range"),
    ] {
        let mut radii = [-1.];
        let mut faces = [-2.];
        let err = ball_values(
            &[0., 1., 2.],
            dim,
            &mut [
                BallLevel {
                    simplices: edge,
                    facets: &[],
                    values: &mut radii,
                },
                BallLevel {
                    simplices: &[0, 1, 2],
                    facets,
                    values: &mut faces,
                },
            ],
        )
        .unwrap_err();
        assert!(
            matches!(err,Error::InvalidInput(ref msg) if msg.contains(why)),
            "{err}"
        );
        assert_eq!((radii, faces), ([-1.], [-2.]));
    }
    for (n, d, r, k, why) in [
        (5, 2, 1., 1, "multiple of dimension"),
        (4, 2, 0., 1, "max_radius"),
        (4, 2, 1., -1, "max_simplex_dimension"),
    ] {
        assert!(matches!(check(n,d,r,k),Err(Error::InvalidInput(m)) if m.contains(why)));
    }
}
