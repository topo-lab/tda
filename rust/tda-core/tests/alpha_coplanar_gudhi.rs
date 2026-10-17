//! Exactly coplanar (and collinear-bordered) clouds against GUDHI's exact
//! alpha complex (Python GUDHI 3.12.0, `AlphaComplex(points,
//! precision='exact')`, recorded 2026-10-17; report 33).
//!
//! The alpha complex is the nerve of the balls clipped to the (power)
//! Voronoi cells. Three collinear points a, b, c with b between have no
//! common circle and no common point of their cells (b's cell separates a's
//! from c's), so neither the triangle abc nor the edge ac belongs to it. The
//! 2D path's triangulation (symbolic perturbation) contains such zero-area
//! triangles on the border of the hull, with their long edges; until
//! 2026-10-17 they were valued +inf (before the accuracy contract, finite
//! values from a sphere that one point is not on). They are left out now:
//! every simplex without an orthogonal sphere, and every simplex all of
//! whose cofaces were left out for that reason.
//!
//! Compared: the number of simplices per dimension and their values (sorted
//! per dimension; the triangulations of cocircular cells may differ, the
//! values do not), within 1e-13 relatively.

use tda_core::alpha::weighted::weighted_alpha_filtration;

fn check(name: &str, pts: &[[f64; 3]], gudhi: &[&[f64]]) {
    let coords: Vec<f64> = pts.iter().flat_map(|p| [p[0], p[1], p[2], 0.0]).collect();
    let f = weighted_alpha_filtration(&coords).unwrap();
    for (d, want) in gudhi.iter().enumerate() {
        let mut got = f.values[d].clone();
        got.sort_by(f64::total_cmp);
        assert_eq!(got.len(), want.len(), "{name}: dimension {d}: {got:?}");
        for (g, w) in got.iter().zip(want.iter()) {
            assert!(
                (g - w).abs() <= 1e-13 * w.abs(),
                "{name}: dimension {d}: {g:e} against GUDHI's {w:e}"
            );
        }
    }
    assert_eq!(f.dimension as usize + 1, gudhi.len(), "{name}: dimension");
}

#[test]
fn line_plus() {
    check(
        "line_plus",
        &[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [3.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
        ],
        &[
            &[0.0, 0.0, 0.0, 0.0, 0.0],
            &[0.25, 0.25, 0.25, 0.25, 0.5, 0.5, 2.5],
            &[0.5, 0.5, 2.5],
        ],
    );
}

#[test]
fn grid3_tilted() {
    check(
        "grid3_tilted",
        &[
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 1.0],
            [0.0, 2.0, 2.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 2.0],
            [1.0, 2.0, 3.0],
            [2.0, 0.0, 2.0],
            [2.0, 1.0, 3.0],
            [2.0, 2.0, 4.0],
        ],
        &[
            &[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            &[
                0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5,
            ],
            &[
                0.6666666666666667,
                0.6666666666666667,
                0.6666666666666667,
                0.6666666666666667,
                0.6666666666666667,
                0.6666666666666667,
                0.6666666666666667,
                0.6666666666666667,
            ],
        ],
    );
}

#[test]
fn plane_ints30() {
    check(
        "plane_ints30",
        &[
            [0.0, 0.0, 0.0],
            [0.0, 3.0, 6.0],
            [0.0, 4.0, 8.0],
            [0.0, 5.0, 10.0],
            [0.0, 6.0, 12.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 3.0],
            [1.0, 4.0, 9.0],
            [1.0, 5.0, 11.0],
            [2.0, 0.0, 2.0],
            [2.0, 3.0, 8.0],
            [2.0, 6.0, 14.0],
            [3.0, 0.0, 3.0],
            [3.0, 2.0, 7.0],
            [3.0, 3.0, 9.0],
            [3.0, 4.0, 11.0],
            [3.0, 5.0, 13.0],
            [3.0, 6.0, 15.0],
            [4.0, 0.0, 4.0],
            [4.0, 5.0, 14.0],
            [4.0, 6.0, 16.0],
            [5.0, 0.0, 5.0],
            [5.0, 1.0, 7.0],
            [5.0, 2.0, 9.0],
            [5.0, 5.0, 15.0],
            [6.0, 0.0, 6.0],
            [6.0, 2.0, 10.0],
            [6.0, 3.0, 12.0],
            [6.0, 4.0, 14.0],
            [6.0, 5.0, 16.0],
        ],
        &[
            &[
                0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            ],
            &[
                0.5,
                0.5,
                0.5,
                0.5,
                0.5,
                0.5,
                0.5,
                0.5,
                0.5,
                0.5,
                0.5,
                0.5,
                0.5,
                0.5,
                0.5,
                0.75,
                0.75,
                0.75,
                0.75,
                0.75,
                0.75,
                0.75,
                0.75,
                0.75,
                0.75,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                2.0,
                2.0,
                2.0,
                2.0,
                2.0,
                2.75,
                2.75,
                2.75,
                3.125,
                3.125,
                3.125,
                3.5,
                3.5,
                3.5,
                3.5,
                4.583333333333334,
                4.583333333333334,
                4.583333333333334,
                5.25,
                6.875,
                32.08333333333333,
            ],
            &[
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                1.25,
                2.083333333333333,
                2.083333333333333,
                2.083333333333333,
                2.083333333333333,
                2.083333333333333,
                2.083333333333333,
                2.75,
                2.75,
                2.75,
                3.125,
                3.125,
                3.125,
                3.5,
                3.5,
                3.5,
                3.564814814814815,
                3.564814814814815,
                4.583333333333334,
                4.583333333333334,
                4.583333333333334,
                5.390000000000001,
                5.390000000000001,
                6.875,
                32.08333333333333,
            ],
        ],
    );
}
