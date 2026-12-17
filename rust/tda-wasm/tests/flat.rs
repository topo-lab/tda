//! Native checks of the numeric exports and of adapters before JS object creation.
use std::f64::consts::SQRT_2;
const INF: f64 = f64::INFINITY;
use tda_wasm::*;

#[test]
fn the_same_square_from_coordinates_distances_and_prepared_simplices() {
    let points = [0., 0., 1., 0., 1., 1., 0., 1.];
    let d = [
        0., 1., SQRT_2, 1., 1., 0., 1., SQRT_2, SQRT_2, 1., 0., 1., 1., SQRT_2, 1., 0.,
    ];
    let c = api::rips_complex(&points, 2, INF, 2).unwrap();
    assert_eq!(c, api::rips_complex_from_matrix(&d, 4, INF, 2).unwrap());
    assert!(!c.is_empty());
    assert_eq!(c.len(), 14);
    let mut handle = PreparedComplex::new(c.vertices(), c.offsets(), c.filtrations()).unwrap();
    assert_eq!(PreparedComplex::live_count(), 1);
    for p in [2, 3, 7] {
        let pairs = rips_persistence_flat(&points, 2, 1, INF, p).unwrap();
        assert_eq!(
            pairs,
            rips_persistence_from_distance_matrix_flat(&d, 4, 1, INF, p).unwrap()
        );
        let finite_loops = |v: &[f64]| {
            v.chunks_exact(3)
                .filter(|x| x[0] == 1. && x[2].is_finite() && x[1] < x[2])
                .map(|x| (x[1], x[2]))
                .collect::<Vec<_>>()
        };
        assert_eq!(finite_loops(&pairs), [(1., SQRT_2)]);
        let explicit = persistence_flat(c.vertices(), c.offsets(), c.filtrations(), p).unwrap();
        assert_eq!(finite_loops(&explicit), [(1., SQRT_2)]);
        assert_eq!(handle.persistence(p).unwrap(), explicit);
        for kind in [0, 1] {
            let reps =
                api::rips_representatives_from_matrix(&d, 4, 1, INF, p, kind, 2, 0.).unwrap();
            assert_eq!(
                reps,
                api::rips_representatives(&points, 2, 1, INF, p, kind, 2, 0.).unwrap()
            );
            assert_eq!(reps.pair_index.len(), 1);
            let start = 3 * reps.pair_index[0] as usize;
            assert_eq!(&reps.pairs[start..start + 3], &[1., 1., SQRT_2]);
            if kind == 0 {
                assert_eq!(reps.coefficients.len(), 4);
            }
        }
    }
    handle.delete();
    assert_eq!(PreparedComplex::live_count(), 0);
    let err = api::rips_representatives_from_matrix(&d, 4, 1, INF, 2, 9, 2, 0.).unwrap_err();
    assert!(err.range && err.message.contains("cycles"));
}

#[test]
fn images_and_packed_diagrams_use_dimension_major_order_and_half_open_bars() {
    let packed = [2., 4., 2., 0., 2., 0., INF, 1., 3.];
    assert_eq!(
        betti_curve_flat(&packed, &[0., 1., 2., 3., INF]).unwrap(),
        [2., 2., 1., 1., 1., 0., 1., 1., 0., 0.]
    );
    assert_eq!(betti_numbers_flat(&packed, 2.).unwrap(), [1., 1.]);
    for bad in [&[][..], &[2., 0.], &[1., 1.5], &[1., 2., 0.]] {
        assert!(api::betti_curve(bad, &[0.]).unwrap_err().range);
    }
    assert_eq!(
        long_pairs_flat(&[0., 0., INF, 1., 1., 3., 1., 2., 5.], 2.),
        [0., 0., INF, 1., 2., 5.]
    );
    assert_eq!(
        persistence_landscape_flat(&[0., 4., 1., 3.], 1, 2, &[2., 0., 1.]).unwrap(),
        [2., 0., 1., 1., 0., 0.]
    );
    let image = api::persistence_image(&[1., 3.], 1, 1, false, 0., 2., 0., 4., 1., 1.).unwrap();
    assert_eq!(&image[..4], &[0., 2., 0., 4.]);
    // 2 erf(1/√2) erf(2/√2), integrated over the full pixel.
    assert!((image[4] - 1.303253880171155).abs() < 1e-15);
    let auto =
        api::persistence_image(&[0., 1., 2., 5.], 2, 3, true, 0., 0., 0., 0., 1., 0.).unwrap();
    assert_eq!(&auto[..4], &[-0.2, 2.2, 0., 3. * 1.1]);
    assert_eq!(
        auto[4..],
        api::persistence_image(
            &[0., 1., 2., 5.],
            2,
            3,
            false,
            -0.2,
            2.2,
            0.,
            3. * 1.1,
            1.,
            0.
        )
        .unwrap()[4..]
    );
}

#[test]
fn cubical_connected_components_and_shape_errors() {
    let pixels = [0., 2., 1.];
    for dims in [&[3][..], &[3, 1], &[3, 1, 1], &[1, 3, 1, 1]] {
        let pairs = cubical_persistence_flat(dims, &pixels, 3).unwrap();
        assert!(pairs.chunks_exact(3).any(|x| x == [0., 1., 2.]));
        assert!(pairs.chunks_exact(3).any(|x| x == [0., 0., INF]));
    }
    assert_eq!(
        cubical_vertex_persistence_flat(&[1., 1., 1., 1.], 2, 2).unwrap(),
        [0., 1., INF]
    );
    for (dims, values, why) in [
        (&[][..], &pixels[..], "empty"),
        (&[1], &[], "empty"),
        (&[0], &pixels, "positive"),
        (&[1], &pixels, "expected 1"),
        (&[1; 17], &[1.], "16 axes"),
    ] {
        let err = api::cubical_persistence(dims, values, 2).unwrap_err();
        assert!(err.range && err.message.contains(why), "{err:?}");
    }
}

#[test]
fn an_inserted_vertex_has_an_index_bar_and_a_value_bar() {
    let records = [0., 7., 0., 2., 0.];
    let z = api::zigzag(&records, true).unwrap();
    assert_eq!(z.indices, [0., 0., -1.]);
    assert_eq!(z.values.unwrap(), [0., 2., INF]);
    assert_eq!(api::zigzag(&records, false).unwrap().values, None);
}

#[test]
fn the_triangle_is_the_optimal_filling_of_its_boundary() {
    let v = [0, 1, 2, 0, 1, 0, 2, 1, 2, 0, 1, 2];
    let o = [0, 1, 2, 3, 5, 7, 9, 12];
    let f = [0., 0., 0., 1., 1., 1., 3.];
    let all = api::volume_optimal_cycles(&v, &o, &f, 2, false, 0., 0., 0.).unwrap();
    let one = api::volume_optimal_cycles(&v, &o, &f, 2, true, 1., 3., 0.).unwrap();
    assert_eq!(one, all);
    assert_eq!(&one[..7], &[1., 1., 3., 3., 1., 3., 1.]);
    assert_eq!(&one[7..12], &[0., 1., 0., 1., 2.]);
    assert_eq!(
        api::volume_optimal_cycles(&v, &o, &f, 2, false, 0., 0., 2.).unwrap(),
        [0.; 7]
    );
}

#[test]
fn diagram_matches_preserve_indices_and_use_minus_one_for_the_diagonal() {
    let a = [0., 4., 8., 10.];
    let b = [0., 4.5];
    let w = diagram_wasserstein_flat(&a, &b, 1., INF).unwrap();
    assert_eq!(w, [1.5, 0., 0., 1., -1.]);
    assert_eq!(
        diagram_bottleneck_flat(&a, &b).unwrap(),
        [1., 0., 0., 1., -1.]
    );
}

#[test]
fn unit_balls_meet_at_half_the_gap_and_landmarks_span_the_edge() {
    let points = [0., 0., 2., 0.];
    let c = api::ellipsoid::cech_complex(&points, 2, 2, 1., 1, 1.).unwrap();
    assert_eq!(c.filtrations(), &[0., 0., 1.]);
    assert_eq!(
        api::ellipsoid::cech_complex(&points, 2, 2, 1., 1, 0.99)
            .unwrap()
            .len(),
        2
    );
    let w = api::geometry::witness_complex(&points, 2, 2, 0., 1).unwrap();
    assert_eq!(w.offsets(), &[0, 1, 2, 4]);
    assert_eq!(w.filtrations(), &[0., 0., 0.]);
    assert_eq!(
        w,
        api::geometry::witness_complex(&points, 2, 3, 0., 1).unwrap()
    );
}

#[test]
fn an_edge_moving_apart_has_the_same_vines_as_an_explicit_filtration() {
    let times = [0., 0.5, 1.];
    for p in [2, 5] {
        let r = api::rips_vineyard(
            &[0., 1., 0., 3.],
            1,
            2,
            INF,
            0,
            0.,
            p,
            &times,
            true,
            &[0],
            true,
        )
        .unwrap();
        assert_eq!(&r.filtrations, &[0., 0., 1.]);
        let v = api::vineyard(
            &r.vertices,
            &r.offsets,
            &[0., 0., 1., 0., 0., 3.],
            2,
            0.,
            p,
            &times,
            true,
            &[0],
            true,
        )
        .unwrap();
        assert_eq!(v, r.vines);
        let reps = v.representatives.unwrap();
        assert_eq!(
            reps.deaths
                .iter()
                .filter(|x| x.is_finite())
                .copied()
                .collect::<Vec<_>>(),
            [1., 2., 3.]
        );
        // An essential creator is a single vertex. A finite component
        // is represented by the difference of two vertices.
        for (row, &death) in reps.offsets.windows(2).zip(&reps.deaths) {
            let chain = &reps.coefficients[row[0] as usize..row[1] as usize];
            if death.is_finite() {
                assert_eq!(chain.len(), 2);
                assert_eq!(chain.iter().sum::<i32>().rem_euclid(p), 0);
            } else {
                assert_eq!(chain, &[1]);
            }
        }
        let image =
            api::cubical_vineyard(&[1, 1], &[2., 4.], 2, 0., p, &[0.5], true, &[], false).unwrap();
        let mid = image.representatives.unwrap();
        assert_eq!(mid.births, [3.]);
        assert_eq!(mid.deaths, [INF]);
    }
}

#[test]
fn vineyard_errors_identify_the_offending_frames_and_times() {
    for err in [
        api::vineyard(&[0], &[0, 1], &[], 0, 0., 2, &[], false, &[], false),
        api::vineyard(&[0], &[0, 1], &[0.], 2, 0., 2, &[], false, &[], false),
        api::cubical_vineyard(&[1, 1], &[], 0, 0., 2, &[], false, &[], false),
        api::rips_vineyard(&[], 1, 0, INF, 0, 0., 2, &[], false, &[], false).map(|r| r.vines),
        api::rips_vineyard(&[0., 1., 2.], 1, 2, INF, 0, 0., 2, &[], false, &[], false)
            .map(|r| r.vines),
    ] {
        let e = err.unwrap_err();
        assert!(
            e.range
                && ["frame", "image", "cloud"]
                    .iter()
                    .any(|s| e.message.contains(s)),
            "{e:?}"
        );
    }
    let bad = api::vineyard(
        &[0],
        &[0, 1],
        &[0., 1.],
        2,
        0.,
        2,
        &[1., 1.1],
        true,
        &[],
        false,
    )
    .unwrap_err();
    assert!(bad.range && bad.message.contains("times[1]"));
}
