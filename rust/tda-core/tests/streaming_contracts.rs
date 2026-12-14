use topolab_tda::{ellipsoid, representations::betti::betti_curves, rips};

#[test]
fn a_duplicate_and_a_gap_have_the_same_deaths_with_and_without_a_cutoff() {
    // A sorted line has an explicit MST. Duplicate points merge at zero.
    let points: Vec<_> = (0..129).map(|i| f64::from((i / 2) * (i / 2))).collect();
    let distances: Vec<_> = points
        .iter()
        .flat_map(|x| points.iter().map(move |y| (x - y).abs()))
        .collect();
    let mut expected: Vec<_> = (0..64).map(|i| f64::from(2 * i + 1)).collect();
    expected.push(f64::INFINITY);
    for threshold in [127., f64::INFINITY] {
        let opts = rips::RipsOptions {
            max_dim: 0,
            threshold,
            ..Default::default()
        };
        let line = rips::rips_from_points(&points, 1, &opts).unwrap();
        let matrix = rips::rips_from_distance_matrix(&distances, points.len(), &opts).unwrap();
        assert_eq!(matrix, line);
        let mut deaths: Vec<_> = line
            .iter()
            .filter(|p| p.death > p.birth)
            .map(|p| p.death)
            .collect();
        deaths.sort_by(f64::total_cmp);
        assert_eq!(deaths, expected);
    }
}

#[test]
fn the_last_pair_is_validated_even_when_no_sample_intersects_it() {
    for grid in [&[0.][..], &[0., 1., 2.], &[2., 1., 0.], &[2., 0., 1.]] {
        let err = betti_curves(&[0., 1., 4., 5., 7., 6.], &[2, 4], grid).unwrap_err();
        assert!(err.to_string().contains("dimension 1"), "{err}");
        let curves = betti_curves(&[0., 1., 4., 5., 6., 7.], &[2, 4], grid).unwrap();
        assert_eq!(&curves[grid.len()..], vec![0; grid.len()]);
    }
}

#[test]
fn streaming_a_collinear_cloud_keeps_the_minor_axis_across_the_neighbour_cutoff() {
    let points: Vec<_> = (0..1024).flat_map(|i| [f64::from(i), 0.]).collect();
    for k in [32, 33] {
        let fits = ellipsoid::geometry(&points, 2, k, 4.).unwrap();
        assert_eq!(fits.len(), 8 * 1024);
        for (i, fit) in fits.chunks_exact(8).enumerate() {
            assert_eq!(fit[..2], [i as f64, 0.]);
            assert_eq!(fit[2].abs(), 1.);
            assert_eq!(fit[3], 0.);
            assert_eq!(&fit[6..], &[1., 0.25]);
        }
    }
}

#[test]
fn drawing_preserves_centers_and_frames_when_distances_need_rescaling() {
    let line: Vec<_> = (0..1024)
        .flat_map(|i| [f64::from(i), f64::from(i)])
        .collect();
    for k in [32, 33] {
        let reference = ellipsoid::geometry(&line, 2, k, 4.).unwrap();
        for exponent in [-600, 530] {
            let scale = 2f64.powi(exponent);
            let points: Vec<_> = line.iter().map(|x| x * scale).collect();
            let got = ellipsoid::geometry(&points, 2, k, 4.).unwrap();
            assert_eq!(got.len(), 1024 * 8);
            for (i, (fit, want)) in got
                .chunks_exact(8)
                .zip(reference.chunks_exact(8))
                .enumerate()
            {
                assert_eq!(fit[..2], points[2 * i..2 * i + 2]);
                assert_eq!(fit[2..], want[2..], "k={k}, exponent={exponent}, point={i}");
                assert_eq!(&fit[6..], &[1., 0.25]);
            }
        }
    }
}
