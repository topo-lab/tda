//! Unit tests of the alpha module: properties from the definitions and the
//! pieces the differential cannot isolate. Fixture comparisons are in
//! `tests/alpha_dcech_fixtures.rs` and `tests/alpha_native_recorded.rs`.

use super::delaunay_cech::delaunay_cech_filtration;
use super::faces::{faces_from_cells, Cells};
use super::order::filtration_order;
use super::weighted::{regular_1d, weighted_alpha_filtration};
use super::*;
use crate::complex::Complex;
use crate::persistence::{persistence_diagram_auto, FlatComplex};
use crate::sort::radix_sort_by_key;

fn rng(seed: u64) -> impl FnMut() -> f64 {
    let mut s = seed;
    move || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s >> 11) as f64 / 9007199254740992.0
    }
}

fn rows(points: &[[f64; 3]], weights: &[f64]) -> Vec<f64> {
    points
        .iter()
        .enumerate()
        .flat_map(|(i, p)| [p[0], p[1], p[2], weights.get(i).copied().unwrap_or(0.0)])
        .collect()
}

#[test]
fn radix_sort_by_key_is_the_stable_sort_in_every_branch() {
    let mut u = rng(7);
    for n in [
        0usize, 1, 2, 5, 64, 65, 200, 384, 385, 1000, 4096, 4097, 65_535, 65_536, 70_000,
    ] {
        for spread in [1u64, 3, 1 << 20, u64::MAX] {
            let keys: Vec<u64> = (0..n)
                .map(|_| ((u() * 1e18) as u64) % spread.max(1))
                .collect();
            let ids: Vec<u32> = (0..n as u32).collect();
            let mut want: Vec<(u64, u32)> = keys.iter().copied().zip(ids.iter().copied()).collect();
            want.sort_by_key(|&(k, _)| k);
            let (mut k2, mut i2) = (keys.clone(), ids.clone());
            radix_sort_by_key(&mut k2, &mut i2);
            let got: Vec<(u64, u32)> = k2.into_iter().zip(i2).collect();
            assert_eq!(got, want, "n={n} spread={spread}");
        }
    }
}

#[test]
fn the_1d_triangulation_keeps_the_heaviest_then_the_smallest_index() {
    // t: 0, 1, 1, 1, 2; at t = 1 weights 0.2, 0.5, 0.5: index 2 wins.
    let on_x = |t: &[f64], w: &[f64]| -> Vec<f64> {
        t.iter()
            .zip(w)
            .flat_map(|(&t, &w)| [t, 0.0, 0.0, w])
            .collect()
    };
    let t = [0.0, 1.0, 1.0, 1.0, 2.0];
    let w = [0.0, 0.2, 0.5, 0.5, 0.0];
    assert_eq!(regular_1d(&on_x(&t, &w), 0), vec![0, 2, 4]);
    // A heavy middle point hides nothing; a light one between two heavy
    // ones is hidden (its power cell is empty).
    assert_eq!(
        regular_1d(&on_x(&[0.0, 1.0, 2.0], &[1.0, 0.0, 1.0]), 0),
        vec![0, 2]
    );
    // -0 and +0 are one position.
    assert_eq!(
        regular_1d(&on_x(&[0.0, -0.0, 1.0], &[0.0, 0.0, 0.0]), 0),
        vec![0, 2]
    );
    // Exactly on the chord of its neighbours (a tie): hidden. Off it by the
    // rounding of a double: the exact sign.
    assert_eq!(
        regular_1d(&on_x(&[0.0, 1.0, 2.0], &[1.0, 1.0, 1.0]), 0),
        vec![0, 1, 2]
    );
    assert_eq!(
        regular_1d(&on_x(&[0.0, 1.0, 2.0], &[0.0, 1.0, 0.0]), 0),
        vec![0, 1, 2]
    );
    assert_eq!(
        regular_1d(&on_x(&[0.0, 1.0, 2.0], &[0.0, -1.0, 0.0]), 0),
        vec![0, 2]
    );
    let tiny = 2f64.powi(-50);
    assert_eq!(
        regular_1d(&on_x(&[0.0, 1.0, 2.0], &[0.0, -1.0 + tiny, 0.0]), 0),
        vec![0, 1, 2]
    );
    assert_eq!(
        regular_1d(&on_x(&[0.0, 1.0, 2.0], &[0.0, -1.0 - tiny, 0.0]), 0),
        vec![0, 2]
    );
    // A tilted line, parametrised by its dominant coordinate: the heights
    // are those of the points in space.
    let tilted: Vec<f64> = [(0.0, 0.0), (1.0, 0.75), (2.0, 0.0)]
        .iter()
        .flat_map(|&(k, w)| [k, 2.0 * k, -3.0 * k, w])
        .collect();
    // |p|^2 = 14 k^2: the middle point is on the chord at weight -14. The
    // result is in increasing z, the order of the parameter.
    assert_eq!(regular_1d(&tilted, 2), vec![2, 1, 0]);
    let mut hidden = tilted.clone();
    hidden[7] = -14.0 - 4.0 * tiny;
    assert_eq!(regular_1d(&hidden, 2), vec![2, 0]);
    hidden[7] = -14.0 + 4.0 * tiny;
    assert_eq!(regular_1d(&hidden, 2), vec![2, 1, 0]);
}

#[test]
fn faces_of_one_tetrahedron() {
    let mut tri = Cells {
        rank: 3,
        best: 0,
        cells: vec![3, 1, 0, 2],
        hidden: vec![false; 5],
    };
    let mut f = Filtration::default();
    faces_from_cells(5, &mut tri, &mut f).unwrap();
    assert_eq!(f.dimension, 3);
    // Point 4 is in no cell but not hidden: a vertex.
    assert_eq!(f.simplices[0], vec![0, 1, 2, 3, 4]);
    assert_eq!(f.simplices[1], vec![0, 1, 0, 2, 0, 3, 1, 2, 1, 3, 2, 3]);
    assert_eq!(f.simplices[2], vec![0, 1, 2, 0, 1, 3, 0, 2, 3, 1, 2, 3]);
    assert_eq!(f.simplices[3], vec![0, 1, 2, 3]);
    // Facet s of a simplex omits its s-th vertex.
    assert_eq!(f.facets[3], vec![3, 2, 1, 0]);
    assert_eq!(&f.facets[2][..3], &[3, 1, 0]); // {1,2}, {0,2}, {0,1}
    assert_eq!(&f.facets[1][..2], &[1, 0]); // {0,1}: omits 0 -> vertex 1
}

#[test]
fn alpha_values_follow_the_definition_on_a_right_triangle_and_a_tetrahedron() {
    // An obtuse-free triangle: every edge Gabriel, so edges take their own
    // half-length squared and the triangle its circumradius squared.
    let c = rows(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], &[]);
    let f = weighted_alpha_filtration(&c).unwrap();
    assert_eq!(f.dimension, 2);
    assert_eq!(f.values[1], vec![0.25, 0.25, 0.5]);
    assert_eq!(f.values[2], vec![0.5]);
    // An obtuse triangle: the long edge has the third point inside its
    // diametral ball, so it is attached and enters with the triangle.
    let c = rows(&[[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [1.0, 0.2, 0.0]], &[]);
    let f = weighted_alpha_filtration(&c).unwrap();
    assert_eq!(f.values[1][0], f.values[2][0]); // {0, 1}, the first edge
    assert!(f.values[1][1] < f.values[2][0]);
    for d in 1..=2usize {
        let m = d + 1;
        for i in 0..f.count(d) {
            for s in 0..m {
                assert!(f.values[d - 1][f.facets[d][i * m + s] as usize] <= f.values[d][i]);
            }
        }
    }
}

#[test]
fn weights_hide_sites_and_enter_as_minus_the_weight() {
    // A heavy site at the centre of a tetrahedron hides nothing; a light one
    // at the centre of a heavy tetrahedron is hidden.
    let pts = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [0.25, 0.25, 0.25],
    ];
    let f = weighted_alpha_filtration(&rows(&pts, &[1.0, 1.0, 1.0, 1.0, 0.0])).unwrap();
    assert_eq!(f.simplices[0], vec![0, 1, 2, 3]);
    assert_eq!(f.values[0], vec![-1.0; 4]);
    let f = weighted_alpha_filtration(&rows(&pts, &[0.0, 0.0, 0.0, 0.0, 0.5])).unwrap();
    assert_eq!(f.simplices[0], vec![0, 1, 2, 3, 4]);
    assert_eq!(f.values[0][4], -0.5);
}

#[test]
fn refusals_carry_the_cpp_texts_in_their_order() {
    let msg = |r: Result<Bulk, Error>| match r {
        Err(Error::InvalidInput(m)) => m,
        Err(Error::TooLarge(m)) => format!("too large: {m}"),
        Ok(_) => "ok".into(),
    };
    assert_eq!(
        msg(alpha_bulk(&[0.0; 7], 0.0)),
        "coords length must be a multiple of 4 (x,y,z,weight per point), got 7"
    );
    assert_eq!(msg(alpha_bulk(&[], 0.0)), "Need at least 1 point(s), got 0");
    assert_eq!(
        msg(alpha_bulk(&[0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, -0.5], 0.0)),
        "Weight at point 1 must be non-negative, got -0.500000"
    );
    assert_eq!(
        msg(alpha_bulk(&[0.0, 0.0, f64::NAN, 0.0], 0.0)),
        "weighted_alpha_complex_3d: coordinates and weights must be finite"
    );
    let p = [0.0, 0.0, 1.0, 0.5, 0.25, 1.0];
    assert_eq!(
        msg(delaunay_cech_bulk(&p, 0, 1.0, 3, false)),
        "Dimension must be positive, got 0"
    );
    assert_eq!(
        msg(delaunay_cech_bulk(&p, 4, 1.0, 3, false)),
        "Delaunay–Čech complex needs points in dimension 1, 2 or 3, got 4 (cechComplex takes any dimension)"
    );
    assert_eq!(
        msg(delaunay_cech_bulk(&p[..5], 2, 1.0, 3, false)),
        "Points length must be multiple of dimension, got 5 points with dimension 2"
    );
    assert_eq!(
        msg(delaunay_cech_bulk(&[], 2, 1.0, 3, false)),
        "Need at least 1 point for Delaunay–Čech complex, got 0"
    );
    assert_eq!(
        msg(delaunay_cech_bulk(&p, 2, f64::NAN, 3, false)),
        "Max radius must be positive, got nan"
    );
    assert_eq!(
        msg(delaunay_cech_bulk(&p, 2, 0.0, -1, false)),
        "Max radius must be positive, got 0.000000"
    );
    assert_eq!(
        msg(delaunay_cech_bulk(&p, 2, 1.0, -1, false)),
        "max_simplex_dimension must be non-negative, got -1"
    );
    // The Čech checks first on the Čech path; NaN passes its radius check.
    assert_eq!(
        msg(delaunay_cech_bulk(&p[..2], 2, 1.0, 3, true)),
        "Need at least 2 points for Čech complex, got 1"
    );
    assert_eq!(
        msg(delaunay_cech_bulk(&p, 2, 0.0, 3, true)),
        "cech_complex: max_radius must be positive"
    );
    assert_eq!(
        msg(delaunay_cech_bulk(&p, 2, f64::NAN, 3, true)),
        "Max radius must be positive, got nan"
    );
    let mut q = p;
    q[1] = f64::INFINITY;
    assert_eq!(
        msg(delaunay_cech_bulk(&q, 2, 1.0, 3, false)),
        "delaunay_cech: coordinates must be finite"
    );
}

#[test]
fn a_single_overflow_refuses_the_filtration() {
    let mut u = rng(3);
    let pts: Vec<[f64; 3]> = (0..12)
        .map(|_| [1e154 * u(), 1e154 * u(), 1e154 * u()])
        .collect();
    let coords = rows(&pts, &[]);
    let cells = weighted::alpha_cells(&coords).unwrap();
    let (raw, _) = weighted::filtration_with_range(&coords, cells.clone()).unwrap();
    let raw_values: Vec<f64> = raw.values.iter().flatten().copied().collect();
    assert!(raw_values.iter().all(|v| !v.is_nan()));
    assert!(raw_values.contains(&f64::INFINITY));
    assert!(raw_values.iter().any(|v| v.is_finite() && *v > 1e300));
    assert_eq!(
        weighted::filtration_from_cells(&coords, cells).unwrap_err(),
        Error::InvalidInput(OVERFLOW.into())
    );
    assert_eq!(
        weighted_alpha_filtration(&coords).unwrap_err(),
        Error::InvalidInput(OVERFLOW.into())
    );
    let scaled: Vec<_> = coords.iter().map(|x| x / 4.).collect();
    let f = weighted_alpha_filtration(&scaled).unwrap();
    let values = || f.values.iter().flatten();
    assert!(values().any(|x| (x * 16.).is_infinite()));
    assert!(values().any(|x| (x * 16.).is_finite() && *x > 1e300));
    assert_eq!(
        alpha_bulk(&coords, 0.).unwrap_err(),
        Error::InvalidInput(OVERFLOW.into())
    );
}

#[test]
fn delaunay_cech_is_the_cech_value_on_its_simplices_and_monotone() {
    // Every Delaunay–Čech simplex has the value the full Čech builder gives
    // the same vertex set (the shared rule), and the filtration is monotone.
    let mut u = rng(11);
    for dim in 1..=3usize {
        let n = 30;
        let pts: Vec<f64> = (0..n * dim).map(|_| u()).collect();
        let dc = delaunay_cech_filtration(&pts, dim).unwrap();
        let f = &dc.filtration;
        assert_eq!(dc.repairs, 0);
        assert_eq!(dc.merged_points, 0);
        let cech =
            crate::geometry::cech::cech_complex(&pts, dim, 10.0, dim as i32, usize::MAX).unwrap();
        for d in 1..=f.dimension as usize {
            let m = d + 1;
            let level = &cech.levels[d];
            for i in 0..f.count(d) {
                let row = &f.simplices[d][i * m..(i + 1) * m];
                let at = level
                    .vertices
                    .chunks_exact(m)
                    .position(|r| r == row)
                    .expect("a Delaunay simplex is a Čech simplex at a large radius");
                assert_eq!(f.values[d][i].to_bits(), level.values[at].to_bits());
                for s in 0..m {
                    assert!(f.values[d - 1][f.facets[d][i * m + s] as usize] <= f.values[d][i]);
                }
            }
        }
    }
}

/// The 1D path's line order, as the port first wrote it: a comparison sort
/// of (key of t, index), t the line's dominant coordinate. Any faster sort
/// must give the same cells.
fn line_cells_reference(coords: &[f64]) -> (Vec<u32>, Vec<bool>) {
    let n = coords.len() / 4;
    let frame = super::frame::exact_frame(coords);
    assert_eq!(frame.rank, 1);
    let mut line: Vec<(f64, u32)> = (0..n)
        .map(|i| (coords[4 * i + frame.axes[0]], i as u32))
        .collect();
    line.sort_unstable_by_key(|&(t, i)| (super::weighted::sort_key(t), i));
    let (mut cells, mut hidden) = (Vec::new(), vec![false; n]);
    let mut previous: Option<u32> = None;
    for k in 0..n {
        if k > 0 && line[k].0 == line[k - 1].0 {
            hidden[line[k].1 as usize] = true;
            continue;
        }
        if let Some(p) = previous {
            cells.extend_from_slice(&[p, line[k].1]);
        }
        previous = Some(line[k].1);
    }
    (cells, hidden)
}

#[test]
fn the_1d_delaunay_cells_are_the_line_order_with_index_ties() {
    use super::delaunay_cech::delaunay_cells;
    let mut u = rng(11);
    let sizes = [
        2usize, 3, 47, 48, 49, 50, 64, 65, 200, 384, 385, 1000, 5000, 70_000,
    ];
    for &n in &sizes {
        for kind in 0..6 {
            let mut coords = vec![0.0f64; 4 * n];
            for i in 0..n {
                let mut x = match kind {
                    // distinct
                    0 => u() * 2.0 - 1.0,
                    // few positions: long runs of repeats, ±0 among them
                    1 => [-0.0, 0.0, 1.0, -1.0, 0.5][(u() * 5.0) as usize % 5],
                    // repeats on a fine grid
                    2 => ((u() * 64.0).floor() - 32.0) / 8.0,
                    // wide dynamic range, signs mixed
                    3 => (u() - 0.5) * 2f64.powi((u() * 80.0) as i32 - 40),
                    // a line in 3D (dyadic, so exactly a line)
                    4 => (u() * 1024.0).floor() / 256.0,
                    // far from the origin with a small extent
                    _ => 1e7 + (u() * 1024.0).floor() / 256.0,
                };
                if i == 0 {
                    // at least two distinct positions, so the rank is 1
                    x -= 3.0;
                }
                if kind == 4 {
                    coords[4 * i] = 0.25 + x;
                    coords[4 * i + 1] = -0.5 + 2.0 * x;
                    coords[4 * i + 2] = 0.5 - 0.75 * x;
                } else {
                    coords[4 * i] = x;
                }
            }
            let (cells, hidden) = line_cells_reference(&coords);
            let got = delaunay_cells(&coords, if kind == 4 { 3 } else { 1 }).unwrap();
            assert_eq!(got.rank, 1, "n={n} kind={kind}");
            assert_eq!(got.cells, cells, "n={n} kind={kind}");
            assert_eq!(got.hidden, hidden, "n={n} kind={kind}");
        }
    }
}

#[test]
fn repeated_points_are_merged_onto_their_first_copy() {
    let pts = [0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0];
    let dc = delaunay_cech_filtration(&pts, 2).unwrap();
    assert_eq!(dc.merged_points, 2);
    assert_eq!(dc.filtration.simplices[0], vec![0, 1, 2]);
}

/// A filled triangle at 0, 1, 2 / 3, 4, 4.5 / 5, held as the builders hold
/// it (the reducer view the C ABI's `tda_ranked_persistence` had).
fn triangle() -> Bulk {
    let mut f = Filtration {
        dimension: 2,
        ..Filtration::default()
    };
    f.simplices[0] = vec![0, 1, 2];
    f.simplices[1] = vec![0, 1, 0, 2, 1, 2];
    f.simplices[2] = vec![0, 1, 2];
    f.values[0] = vec![0.0, 1.0, 2.0];
    f.values[1] = vec![3.0, 4.0, 4.5];
    f.values[2] = vec![5.0];
    f.facets[1] = vec![1, 0, 2, 0, 2, 1];
    f.facets[2] = vec![2, 1, 0];
    let order = filtration_order(&f, f64::INFINITY, 3).unwrap();
    Bulk {
        filtration: f,
        order,
    }
}

fn flat_pairs(b: &Bulk, field: i32) -> Result<Vec<f64>, Error> {
    let dg = b.persistence(field)?;
    Ok(dg
        .pairs()
        .iter()
        .flat_map(|p| [f64::from(p.dimension), p.birth, p.death])
        .collect())
}

#[test]
fn persistence_reads_the_arrays_in_place() {
    let inf = f64::INFINITY;
    let b = triangle();
    assert_eq!(b.order.order, vec![0, 1, 2, 3, 4, 5, 6]);
    for field in [2, 3] {
        #[rustfmt::skip]
        assert_eq!(flat_pairs(&b, field).unwrap(), vec![
            0.0, 1.0, 3.0,
            0.0, 2.0, 4.0,
            0.0, 0.0, inf,
            1.0, 4.5, 5.0,
        ]);
    }
    // The same complex as the explicit complex builds it: the same diagram.
    let flat = b.flat();
    assert_eq!(flat.offsets, vec![0, 1, 2, 3, 5, 7, 9, 12]);
    let mut core = Complex::from_flat(&flat.vertices, &flat.offsets, &flat.values).unwrap();
    let want = persistence_diagram_auto(&FlatComplex::from_complex(&mut core).unwrap(), 3).unwrap();
    let want: Vec<f64> = want
        .pairs()
        .iter()
        .flat_map(|p| [f64::from(p.dimension), p.birth, p.death])
        .collect();
    assert_eq!(flat_pairs(&b, 3).unwrap(), want);
    // The reducer's texts, without a prefix.
    assert_eq!(
        flat_pairs(&b, 4).unwrap_err(),
        Error::InvalidInput("coefficient field must be a prime, got 4".into())
    );
    // A cutoff below the triangle: its edges stay, and their cycle is
    // essential.
    let mut cut = triangle();
    cut.order = filtration_order(&cut.filtration, 4.9, 3).unwrap();
    let pairs = flat_pairs(&cut, 2).unwrap();
    assert_eq!(&pairs[pairs.len() - 3..], &[1.0, 4.5, inf]);
    // A dimension cap leaves out every simplex above it.
    cut.order = filtration_order(&cut.filtration, f64::INFINITY, 1).unwrap();
    assert_eq!(cut.len(), 6);
}

#[test]
fn the_order_is_by_value_then_dimension_then_lexicographic_with_minus_zero_as_zero() {
    let mut f = Filtration {
        dimension: 1,
        ..Filtration::default()
    };
    f.simplices[0] = vec![0, 1, 2];
    f.simplices[1] = vec![0, 1, 1, 2];
    f.values[0] = vec![0.0, -0.0, 0.0];
    f.values[1] = vec![0.0, -1.0];
    f.facets[1] = vec![1, 0, 2, 1];
    let o = filtration_order(&f, f64::INFINITY, 3).unwrap();
    // Edge {1,2} at -1 first, then the three vertices and the edge {0,1} at 0.
    assert_eq!(o.order, vec![4, 0, 1, 2, 3]);
    f.values[1][0] = f64::NAN;
    assert!(filtration_order(&f, f64::INFINITY, 3).is_err());
    // A NaN above the dimension cap is not looked at.
    assert!(filtration_order(&f, f64::INFINITY, 0).is_ok());
}

#[test]
fn whole_pipelines_on_random_clouds_are_filtrations() {
    let mut u = rng(99);
    for trial in 0..20 {
        let n = 5 + trial * 7;
        let pts: Vec<[f64; 3]> = (0..n).map(|_| [u(), u(), u()]).collect();
        let w: Vec<f64> = (0..n)
            .map(|_| if trial % 2 == 1 { 0.01 * u() } else { 0.0 })
            .collect();
        let b = alpha_bulk(&rows(&pts, &w), 0.0).unwrap();
        let flat = b.flat();
        // The explicit complex accepts it as a filtration (closed, monotone).
        let mut core = Complex::from_flat(&flat.vertices, &flat.offsets, &flat.values).unwrap();
        let want =
            persistence_diagram_auto(&FlatComplex::from_complex(&mut core).unwrap(), 2).unwrap();
        assert_eq!(b.persistence(2).unwrap().pairs().len(), want.pairs().len());
        let p: Vec<f64> = pts.iter().flat_map(|p| *p).collect();
        let d = delaunay_cech_bulk(&p, 3, f64::INFINITY, 3, true).unwrap();
        let flat = d.flat();
        assert!(Complex::from_flat(&flat.vertices, &flat.offsets, &flat.values).is_ok());
    }
}

/// The 4^3 integer lattice and the cube's corners at weight 0, and one heavy
/// site of weight `scale * 4^k` (the inputs of the triangulation's test
/// `weights_far_above_the_extent_give_the_moderate_weight_triangulation`),
/// every coordinate times 2^-s and every weight times 4^-s.
fn heavy_input(case: usize, k: i32, scale: f64, s: i32) -> Vec<f64> {
    let cube: Vec<[f64; 3]> = (0..8)
        .map(|i| {
            [
                if i & 1 == 0 { -1.0 } else { 1.0 },
                if i & 2 == 0 { -1.0 } else { 1.0 },
                if i & 4 == 0 { -1.0 } else { 1.0 },
            ]
        })
        .collect();
    let grid4: Vec<[f64; 3]> = (0..64)
        .map(|i| [(i % 4) as f64, ((i / 4) % 4) as f64, (i / 16) as f64])
        .collect();
    let (light, heavy) = [
        (&cube, [0.0, 0.0, 0.0]),
        (&cube, [0.5, 0.25, 0.0]),
        (&grid4, [2.625, 2.25, 1.125]),
        (&grid4, [1.5, 2.625, 2.625]),
        (&grid4, [2.625, 1.5, 2.25]),
    ][case];
    let c = 2f64.powi(-s);
    let mut out: Vec<f64> = light
        .iter()
        .flat_map(|p| [c * p[0], c * p[1], c * p[2], 0.0])
        .collect();
    out.extend([
        c * heavy[0],
        c * heavy[1],
        c * heavy[2],
        scale * 2f64.powi(2 * (k - s)),
    ]);
    out
}

#[test]
fn huge_weights_give_the_complex_of_the_rescaled_input() {
    // Scaling coordinates by 2^-s and weights by 4^-s is exact.
    // A result outside the double range after scaling back must be refused.
    for case in 0..5 {
        for scale in [1.0, 3.9] {
            for k in [
                32, 100, 255, 256, 300, 400, 480, 490, 494, 495, 496, 497, 498, 499, 500, 505, 511,
            ] {
                let s = k + 10;
                let a = weighted_alpha_filtration(&heavy_input(case, k, scale, 0));
                let b = weighted_alpha_filtration(&heavy_input(case, k, scale, s)).unwrap();
                let what = format!("case {case} W = {scale} * 2^{}", 2 * k);
                if b.values
                    .iter()
                    .flatten()
                    .any(|y| !(y * 2f64.powi(s) * 2f64.powi(s)).is_finite())
                {
                    assert_eq!(
                        a.unwrap_err(),
                        Error::InvalidInput(OVERFLOW.into()),
                        "{what}"
                    );
                    continue;
                }
                let a = a.unwrap();
                assert_eq!(a.dimension, b.dimension, "{what}");
                assert_eq!(a.simplices, b.simplices, "{what}");
                assert_eq!(a.facets, b.facets, "{what}");
                for d in 0..4 {
                    for (i, (&x, &y)) in a.values[d].iter().zip(&b.values[d]).enumerate() {
                        let want = y * 2f64.powi(s) * 2f64.powi(s);
                        if want.abs() < 2f64.powi(1023) {
                            assert_eq!(
                                x.to_bits(),
                                want.to_bits(),
                                "{what}: value {i} of dimension {d}"
                            );
                        } else {
                            assert!(
                                ((x - want) / want).abs() <= 1.2e-13,
                                "{what}: {x:e} vs {want:e}"
                            );
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn huge_weights_give_the_simplices_of_a_weight_of_2_to_the_64() {
    // From W = 2^64 on, the light sites' lifted heights round to W and the
    // heavy one's is |x|^2, so every exact sign of the triangulation is that
    // of a W + b with a, b fixed: one triangulation, and so one set of alpha
    // simplices, for every W from 2^64 to 2^1022 (the argument of the
    // triangulation's test on the same inputs).
    for case in 0..5 {
        for scale in [1.0, 3.9] {
            let want = weighted::alpha_cells(&heavy_input(case, 32, scale, 0)).unwrap();
            for k in [
                100, 255, 256, 300, 400, 480, 490, 494, 495, 496, 497, 498, 499, 500, 505, 511,
            ] {
                let got = weighted::alpha_cells(&heavy_input(case, k, scale, 0)).unwrap();
                let what = format!("case {case} W = {scale} * 2^{}", 2 * k);
                assert_eq!(got.rank, want.rank, "{what}");
                assert_eq!(got.cells, want.cells, "{what}");
                assert_eq!(got.hidden, want.hidden, "{what}");
            }
        }
    }
}

/// Every branch of
/// `radix_sort_by_key` (insertion sort to 64 keys, the comparison sort to
/// 384, 8-bit passes below 2^16 keys, 16-bit passes from 2^16) is the
/// stable sort by key, keys permuted with their ids. The keys come from this
/// file's generator (the property holds for any keys).
#[test]
fn radix_sort_by_key_is_the_stable_sort_at_every_boundary_r1_to_r5() {
    fn matches_stable_sort(keys: &[u64]) -> bool {
        let ids: Vec<u32> = (0..keys.len() as u32).collect();
        let mut want = ids.clone();
        want.sort_by_key(|&i| keys[i as usize]);
        let (mut k, mut got) = (keys.to_vec(), ids);
        radix_sort_by_key(&mut k, &mut got);
        got == want && k.iter().zip(&got).all(|(&x, &i)| x == keys[i as usize])
    }
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    let mut random_keys = |n: usize, mask: u64, distinct: usize| -> Vec<u64> {
        let pool: Vec<u64> = (0..distinct).map(|_| next() & mask).collect();
        (0..n)
            .map(|_| pool[(next() % distinct as u64) as usize])
            .collect()
    };
    // R5: tiny and constant inputs.
    assert!(matches_stable_sort(&[]));
    assert!(matches_stable_sort(&[7]));
    assert!(matches_stable_sort(&[9, 3]));
    assert!(matches_stable_sort(&[3, 3]));
    assert!(matches_stable_sort(&[42; 200]));
    assert!(matches_stable_sort(&vec![42; 70000]));
    // R1: the insertion sort and its 64-key boundary.
    for n in [2usize, 3, 17, 63, 64, 65, 66, 128] {
        for distinct in [1usize, 2, 5, 1000] {
            assert!(
                matches_stable_sort(&random_keys(n, !0, distinct)),
                "R1 n={n} distinct={distinct}"
            );
        }
    }
    // R2: digits that vary (only the top byte, only the bottom byte, every
    // other nibble, bits 0 and 63).
    for n in [100usize, 5000, 70000] {
        for (mask, distinct) in [
            (0xFFu64 << 56, 50usize),
            (0xFF, 50),
            (0xF0F0_F0F0_F0F0_F0F0, 400),
            (0x8000_0000_0000_0001, 4),
        ] {
            assert!(
                matches_stable_sort(&random_keys(n, mask, distinct)),
                "R2 n={n} mask={mask:x}"
            );
        }
    }
    // R3, R4: both widths around 2^16, duplicates across passes.
    for n in [65535usize, 65536, 65537, 200000] {
        assert!(matches_stable_sort(&random_keys(n, !0, n)), "R3 n={n}");
        assert!(matches_stable_sort(&random_keys(n, !0, 100)), "R4 n={n}");
    }
    for n in [1000usize, 20000] {
        assert!(matches_stable_sort(&random_keys(n, !0, n / 3)), "R4 n={n}");
    }
    // The keys of a real filtration: order_key of doubles with ties and both zeros.
    let mut u = rng(3);
    let keys: Vec<u64> = (0..30000)
        .map(|i| {
            let mut v = if i % 7 == 0 {
                0.0
            } else if i % 11 == 0 {
                -0.0
            } else {
                2.0 * u() - 1.0
            };
            if i % 5 == 0 {
                v = 0.25;
            }
            super::order::order_key(v)
        })
        .collect();
    assert!(matches_stable_sort(&keys));
}

#[test]
fn collinear_extreme_scales_preserve_all_simplices_and_values() {
    use crate::geometry::exact_int::{low_exponent, round_quotient, Int};
    for direction in [[1.0, 1.0, 1.0], [1.0, 0.0, 0.0]] {
        for weighted in [false, true] {
            for k in [600, -537, -600, -1000] {
                // Equal finite weights also exercise negative values. Nonzero
                // homogeneous weights are representable only at k = -537.
                let base_w = if !weighted || k <= -600 {
                    0.0
                } else if k == 600 {
                    2f64.powi(-300)
                } else {
                    1.0
                };
                let w = if weighted && k == -537 {
                    f64::from_bits(1)
                } else if weighted && k == 600 {
                    2f64.powi(900)
                } else {
                    0.0
                };
                let points: Vec<[f64; 3]> =
                    (0..4).map(|i| direction.map(|x| x * i as f64)).collect();
                let base = weighted_alpha_filtration(&rows(&points, &[base_w; 4])).unwrap();
                let points: Vec<_> = points.iter().map(|p| p.map(|x| x * 2f64.powi(k))).collect();
                let got = weighted_alpha_filtration(&rows(&points, &[w; 4]));
                let round = |b: f64| {
                    let e = if b == 0.0 { 0 } else { low_exponent(b) };
                    round_quotient(
                        &Int::from_f64_at(b, e),
                        &Int::from_u64(1),
                        e + 2 * i64::from(k),
                    )
                };
                let edge = base.values[1][0];
                if !round(edge).is_finite() {
                    assert_eq!(got.unwrap_err(), Error::InvalidInput(OVERFLOW.into()));
                } else if edge != 0. && round(edge) == 0. {
                    assert_eq!(got.unwrap_err(), Error::InvalidInput(UNDERFLOW.into()));
                } else {
                    let f = got.unwrap();
                    assert_eq!(f.simplices, base.simplices, "k={k}");
                    for d in 0..=1 {
                        for (&a, &b) in f.values[d].iter().zip(&base.values[d]) {
                            assert_eq!(a, round(b), "k={k}, d={d}");
                        }
                    }
                }
                let xyz: Vec<_> = points.iter().flatten().copied().collect();
                let dc = delaunay_cech_filtration(&xyz, 3).unwrap();
                assert_eq!(dc.filtration.simplices, base.simplices);
            }
        }
    }
}

#[test]
fn collinear_extreme_finite_weights_and_mixed_scales() {
    for k in [600, -537, -600, -1000] {
        let s = 2f64.powi(k);
        let p: Vec<_> = (0..4).map(|i| [i as f64 * s; 3]).collect();
        let result = weighted_alpha_filtration(&rows(&p, &[1.0; 4]));
        if k == 600 {
            assert_eq!(result.unwrap_err(), Error::InvalidInput(OVERFLOW.into()));
            continue;
        }
        let f = result.unwrap();
        assert_eq!(f.simplices[0], vec![0, 1, 2, 3]);
        assert_eq!(f.simplices[1], vec![0, 1, 1, 2, 2, 3]);
        assert_eq!(f.values[0], vec![-1.0; 4]);
        assert_eq!(f.values[1], vec![-1.0; 3]);
    }
    // No single floating normalization can preserve both ends of this grid.
    let p = [
        [0.0; 3],
        [2f64.powi(-1000); 3],
        [1.0; 3],
        [2f64.powi(600); 3],
    ];
    assert_eq!(regular_1d(&rows(&p, &[0.0; 4]), 0), vec![0, 1, 2, 3]);
}

#[test]
fn face_builder_rejects_the_reserved_id_before_allocating_buckets() {
    let mut cells = Cells {
        rank: 2,
        ..Cells::default()
    };
    let mut f = Filtration::default();
    assert!(matches!(
        faces_from_cells(u32::MAX as usize, &mut cells, &mut f),
        Err(Error::TooLarge(_))
    ));
}

#[test]
fn equal_value_runs_put_facets_first_in_the_radix_sort() {
    let mut grid = Vec::new();
    for x in 0..7 {
        for y in 0..7 {
            for z in 0..7 {
                grid.extend_from_slice(&[x as f64, y as f64, z as f64, 0.0]);
            }
        }
    }
    let (view, _) = alpha_boundary_flat(&grid, 0., None).unwrap();
    assert!(view.num_cells() > 4096);
    let mut tied = 0;
    let mut buf = Vec::new();
    for k in 0..view.num_cells() {
        for &face in view.facets(k, &mut buf) {
            if view.value(face) == view.value(k) {
                assert!(face < k);
                tied += 1;
            }
        }
    }
    assert!(tied > 0);
}

#[test]
fn spatial_face_storage_tracks_distinct_edges() {
    let mut uniform = rng(241);
    let mut coords = Vec::new();
    for _ in 0..256 {
        coords.extend_from_slice(&[uniform(), uniform(), uniform(), 0.0]);
    }
    let f = weighted_alpha_filtration(&coords).unwrap();
    let edges = &f.simplices[1];
    // Each interior edge can occur in many triangle boundaries. Their
    // repetitions should not determine the retained vertex-array capacity.
    assert!(edges.capacity() <= 2 * edges.len());
    for (vertices, facets) in f.simplices[2]
        .chunks_exact(3)
        .zip(f.facets[2].chunks_exact(3))
    {
        for (skip, &facet) in facets.iter().enumerate() {
            let i = 2 * facet as usize;
            assert_eq!(edges[i], vertices[usize::from(skip == 0)]);
            assert_eq!(edges[i + 1], vertices[if skip == 2 { 1 } else { 2 }]);
        }
    }
}

#[test]
fn owned_alpha_boundary_matches_the_bulk_view_at_every_kept_cell() {
    let mut random = rng(245);
    let cloud: Vec<_> = (0..100)
        .flat_map(|_| [random(), random(), random(), random() * 0.1])
        .collect();
    let plane = rows(
        &[[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [1., 1., 0.]],
        &[],
    );
    for coords in [&cloud[..], &plane, &plane[..4]] {
        for tolerance in [None, Some(1e-10)] {
            for cutoff in [0., 0.05] {
                let (bulk, flat) = alpha_bulk_flat(coords, cutoff, tolerance).unwrap();
                let (view, reduced_flat) = alpha_boundary_flat(coords, cutoff, tolerance).unwrap();
                assert_eq!(flat, reduced_flat);
                let fused = alpha_diagram_and_complex(coords, cutoff, tolerance, 2).unwrap();
                let csr = bulk.flat();
                assert_eq!(fused.vertex_entries() as usize, csr.vertices.len());
                assert_eq!(fused.rows().len(), csr.values.len());
                let (alone, alone_flat) = alpha_complex(coords, cutoff, tolerance).unwrap();
                assert_eq!(alone.vertex_entries(), fused.vertex_entries());
                assert!(alone.rows().eq(fused.rows()));
                for (k, (row, value)) in fused.rows().enumerate() {
                    let expected =
                        &csr.vertices[csr.offsets[k] as usize..csr.offsets[k + 1] as usize];
                    assert!(row
                        .iter()
                        .copied()
                        .map(|v| v as i32)
                        .eq(expected.iter().copied()));
                    assert_eq!(value.to_bits(), csr.values[k].to_bits());
                }
                assert_eq!(fused.projection_info, flat);
                assert_eq!(alone_flat, flat);
                assert_eq!(fused.diagram, bulk.persistence(2).unwrap());
                let oracle = RankedView::new(&bulk);
                assert_eq!(view.num_cells(), oracle.num_cells());
                let (mut actual, mut expected) = (Vec::new(), Vec::new());
                for k in 0..view.num_cells() {
                    assert_eq!(view.dimension(k), oracle.dimension(k));
                    assert_eq!(view.value(k).to_bits(), oracle.value(k).to_bits());
                    assert_eq!(view.facets(k, &mut actual), oracle.facets(k, &mut expected));
                }
                assert_eq!(view.into_diagram(2).unwrap(), bulk.persistence(2).unwrap());
            }
        }
    }
}

#[test]
fn a_complex_is_reduced_in_its_own_arrays() {
    let same = |bulk: &Bulk, field: i32| {
        let expected = bulk.persistence(field);
        let alone = bulk.clone().into_persistence(field, false);
        let both = bulk.clone().into_persistence(field, true);
        let diagram = |r: &Result<(Diagram, Option<AlphaRows>), Error>| {
            r.as_ref().map(|(d, _)| d.clone()).map_err(Error::clone)
        };
        assert_eq!(diagram(&alone), expected);
        assert_eq!(diagram(&both), expected);
        for (result, flat) in [(alone, None), (both, Some(bulk.flat()))] {
            assert!(result.map_or(true, |(_, rows)| rows.map(|r| r.flat()) == flat));
        }
    };
    let mut u = rng(31);
    for dim in 1..=3 {
        // (On a grid: many ties and repeated points.)
        let points: Vec<f64> = (0..60 * dim).map(|_| (u() * 6.).floor()).collect();
        for cap in 0..=3 {
            for radius in [0.8, f64::INFINITY] {
                let bulk = delaunay_cech_bulk(&points, dim, radius, cap, false).unwrap();
                for field in [2, 3, 4] {
                    same(&bulk, field);
                }
            }
        }
    }
    same(&Bulk::default(), 2);
}

#[test]
fn indirect_value_sort_is_stable_with_signed_zeros_and_sparse_cutoffs() {
    let mut sample = rng(245);
    let mut values = (0..80000)
        .map(|_| (sample() * 1000.).floor() - 500.)
        .collect::<Vec<_>>();
    values[4] = -0.;
    values[6] = 0.;
    values[5] = f64::INFINITY;
    for rows in [&values[..12], &values[..5000], &values] {
        for cutoff in [-1000., 0., f64::INFINITY] {
            let ids = super::boundary::value_order(rows, cutoff);
            let mut oracle: Vec<_> = (0..rows.len() as u32)
                .filter(|&i| rows[i as usize] <= cutoff)
                .collect();
            oracle.sort_by_key(|&i| super::order::order_key(rows[i as usize]));
            assert_eq!(ids, oracle);
        }
    }
}
