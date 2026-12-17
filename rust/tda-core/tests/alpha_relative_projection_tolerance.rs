//! Opt-in flattening of nearly flat clouds (`relativeProjectionTolerance`). Off by default: every cloud is built at its exact rank. With a
//! tolerance, a cloud of full exact rank whose least-squares line or plane
//! leaves no point farther than `tolerance * extent` is projected onto it,
//! and the complex is the exact complex of the projected points.

mod exact_reference;

use topolab_tda::alpha::flatten::project;
use topolab_tda::alpha::{
    alpha_bulk, alpha_bulk_flat, delaunay_cech_bulk, delaunay_cech_bulk_flat,
};
use topolab_tda::Error;

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// `o + s a + t b` with orthonormal decimal `a`, `b`: not exactly coplanar.
fn decimal_plane(n: usize, offset: f64) -> Vec<f64> {
    let mut r = Rng(0x2026_1017);
    let (o, a, b) = (
        [0.3 + offset, -0.2, 0.5],
        [0.6, 0.48, 0.0],
        [-0.36, 0.48, 0.8],
    );
    let mut v = Vec::new();
    for _ in 0..n {
        let (s, t) = (r.next(), r.next());
        for d in 0..3 {
            v.push(o[d] + s * a[d] + t * b[d]);
        }
        v.push(0.0);
    }
    v
}

/// Exactly coplanar: `z = x / 4 - y / 2` on dyadic `x`, `y`.
fn dyadic_plane(n: usize) -> Vec<f64> {
    let mut r = Rng(99);
    let mut v = Vec::new();
    for _ in 0..n {
        let x = (r.next() * 1024.0).floor() / 1024.0;
        let y = (r.next() * 1024.0).floor() / 1024.0;
        v.extend_from_slice(&[x, y, 0.25 * x - 0.5 * y, 0.0]);
    }
    v
}

fn top(b: &topolab_tda::alpha::Bulk) -> usize {
    b.filtration.dimension as usize
}

#[test]
fn off_by_default_and_on_with_a_tolerance() {
    let c = decimal_plane(300, 0.0);
    let plain = alpha_bulk(&c, 0.0).unwrap();
    assert_eq!(top(&plain), 3);
    let (same, none) = alpha_bulk_flat(&c, 0.0, None).unwrap();
    assert_eq!((same, none), (plain.clone(), None));

    let (flat, f) = alpha_bulk_flat(&c, 0.0, Some(1e-12)).unwrap();
    let f = f.expect("projection_info");
    assert_eq!(f.rank, 2);
    assert_eq!(top(&flat), 2);
    // The complex is the exact complex of the projected rows [u, v, 0, w].
    let p = project(&c, 3, 1e-12).unwrap();
    assert_eq!((p.rank, p.max_distance), (2, f.max_distance));
    assert!(f.max_distance > 0.0 && f.max_distance <= 1e-12 * p.extent);
    let rows = p.rows(&c);
    assert!(rows.chunks(4).all(|r| r[2] == 0.0));
    assert_eq!(flat, alpha_bulk(&rows, 0.0).unwrap());
    let cells = topolab_tda::alpha::weighted::alpha_cells(&rows).unwrap();
    assert_eq!(cells.rank, 2);
    exact_reference::check_regular_in(&rows, &[0, 1], &cells.cells, &cells.hidden).unwrap();

    // Below the residual: untouched.
    let (tight, none) = alpha_bulk_flat(&c, 0.0, Some(1e-18)).unwrap();
    assert_eq!((tight, none), (plain, None));
}

#[test]
fn the_tolerance_is_relative_to_the_extent() {
    let c = decimal_plane(200, 0.0);
    let p = project(&c, 3, 1e-6).unwrap();
    assert_eq!(p.rank, 2);
    let at = p.max_distance / p.extent;
    // The decision is `max_distance <= tolerance * extent`, in double.
    let tol = if at * p.extent >= p.max_distance {
        at
    } else {
        at * (1.0 + 1e-15)
    };
    assert!(project(&c, 3, tol).is_some());
    assert!(project(&c, 3, tol * 0.5).is_none());
    // Scaling by a power of two scales the projection exactly.
    let s: Vec<f64> = c.iter().map(|x| x * 2f64.powi(600)).collect();
    let q = project(&s, 3, tol).unwrap();
    assert_eq!(q.max_distance, p.max_distance * 2f64.powi(600));
    assert!(q
        .coords
        .iter()
        .zip(&p.coords)
        .all(|(a, b)| *a == b * 2f64.powi(600)));
    // Large coordinates (scaled by 1e200, rounded: still not exactly flat).
    let far: Vec<f64> = c.iter().map(|x| x * 1e200).collect();
    assert_eq!(project(&far, 3, 1e-12).map(|p| p.rank), Some(2));
}

#[test]
fn exactly_flat_input_is_unchanged() {
    let c = dyadic_plane(400);
    assert!(project(&c, 3, 0.5).is_none());
    let plain = alpha_bulk(&c, 0.0).unwrap();
    assert_eq!(alpha_bulk_flat(&c, 0.0, Some(0.5)).unwrap(), (plain, None));
    let pts: Vec<f64> = c.chunks(4).flat_map(|r| [r[0], r[1], r[2]]).collect();
    let dc = delaunay_cech_bulk(&pts, 3, f64::INFINITY, 3, false).unwrap();
    assert_eq!(
        delaunay_cech_bulk_flat(&pts, 3, f64::INFINITY, 3, Some(0.5)).unwrap(),
        (dc, None)
    );
}

#[test]
fn lines_and_delaunay_cech() {
    // A decimal line in 3D: rank 1.
    let mut r = Rng(5);
    let mut line = Vec::new();
    for _ in 0..40 {
        let s = r.next();
        line.extend_from_slice(&[0.1 + 0.6 * s, 0.7 + 0.48 * s, -0.3 + 0.64 * s, 0.0]);
    }
    let (b, f) = alpha_bulk_flat(&line, 0.0, Some(1e-12)).unwrap();
    assert_eq!(f.unwrap().rank, 1);
    assert_eq!(top(&b), 1);

    // Delaunay–Čech: the projected points in dimension 2.
    let c = decimal_plane(150, 0.0);
    let pts: Vec<f64> = c.chunks(4).flat_map(|r| [r[0], r[1], r[2]]).collect();
    let (b, f) = delaunay_cech_bulk_flat(&pts, 3, f64::INFINITY, 3, Some(1e-12)).unwrap();
    let f = f.unwrap();
    let p = project(&c, 3, 1e-12).unwrap();
    assert_eq!((f.rank, f.max_distance), (2, p.max_distance));
    assert_eq!(
        b,
        delaunay_cech_bulk(&p.coords, 2, f64::INFINITY, 3, false).unwrap()
    );
}

#[test]
fn invalid_tolerances_are_refused() {
    let c = decimal_plane(10, 0.0);
    for t in [-1.0, f64::NAN, f64::INFINITY] {
        let Err(Error::InvalidInput(m)) = alpha_bulk_flat(&c, 0.0, Some(t)) else {
            panic!("{t}")
        };
        assert!(
            m.starts_with("relativeProjectionTolerance must be a finite non-negative number"),
            "{m}"
        );
    }
}

#[test]
fn extreme_scale_projection_stays_on_the_scaled_path() {
    let c = decimal_plane(20, 0.0);
    let p = project(&c, 3, 1e-6).unwrap();
    for k in [600, -537, -600, -1000] {
        let s = 2f64.powi(k);
        let scaled: Vec<_> = c.iter().map(|x| x * s).collect();
        let q = project(&scaled, 3, 1e-6).unwrap();
        assert_eq!(q.rank, p.rank);
        assert_eq!(q.coords, p.coords.iter().map(|x| x * s).collect::<Vec<_>>());
        let rows = q.rows(&scaled);
        let err = alpha_bulk_flat(&scaled, 0.0, Some(1e-6)).unwrap_err();
        assert_eq!(err, alpha_bulk(&rows, 0.0).unwrap_err());
        exact_reference::check_range_error(&rows, &err);
    }
}
