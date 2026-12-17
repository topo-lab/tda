//! Exact rational geometry, GUDHI single colours, and independent Čech map ranks.
//! The generator and the identical binding fixtures live under test/fixtures/chromatic_alpha.
use std::collections::BTreeMap;
use topolab_tda::alpha::FlatSimplices;
use topolab_tda::chromatic_alpha::{
    chromatic_alpha_complex, chromatic_alpha_layers, chromatic_subcomplex_indices,
    coupled_alpha_complex, coupled_alpha_subset_x_and_all_points,
};
use topolab_tda::persistence::complex_persistence;

type Probe = (Vec<u32>, f64, f64, [usize; 3], [usize; 3]);

fn vertices(k: &FlatSimplices, i: usize) -> &[i32] {
    &k.vertices[k.offsets[i] as usize..k.offsets[i + 1] as usize]
}

fn compare(k: &FlatSimplices, expected: &BTreeMap<Vec<i32>, f64>, name: &str) {
    assert_eq!(k.values.len(), expected.len(), "{name}");
    for (i, &r) in k.values.iter().enumerate() {
        let v = expected[vertices(k, i)];
        assert!(
            (v - r).abs() <= 2f64.powi(-44) * v,
            "{name} {i}: {r} vs {v}"
        );
    }
}

fn ranks(k: &FlatSimplices, row: &[u32], r: f64, upper: f64) -> ([usize; 3], [usize; 3]) {
    let n = k.values.partition_point(|&v| v <= upper);
    let mut times = vec![1.; n];
    for &i in row {
        if k.values[i as usize] <= r {
            times[i as usize] = 0.;
        }
    }
    let bars = complex_persistence(
        &k.vertices[..k.offsets[n] as usize],
        &k.offsets[..=n],
        &times,
        2,
    )
    .unwrap();
    let mut image = [0; 3];
    let mut betti = [0; 3];
    for p in bars {
        if p.dim < 3 && p.birth == 0. {
            betti[p.dim as usize] += 1;
            if p.death.is_infinite() {
                image[p.dim as usize] += 1;
            }
        }
    }
    (image, betti)
}

#[test]
fn shared_oracle_corpus_and_inclusions() {
    let cases: Vec<serde_json::Value> = serde_json::from_str(include_str!(
        "../../../test/fixtures/chromatic_alpha/cases.json"
    ))
    .unwrap();
    for case in cases {
        let name = case["name"].as_str().unwrap();
        let points: Vec<Vec<f64>> = serde_json::from_value(case["points"].clone()).unwrap();
        let colors: Vec<u32> = serde_json::from_value(case["colors"].clone()).unwrap();
        let simplices: Vec<(Vec<i32>, f64)> =
            serde_json::from_value(case["simplices"].clone()).unwrap();
        let probes: Vec<Probe> = serde_json::from_value(case["probes"].clone()).unwrap();
        let p: Vec<_> = points.iter().flatten().copied().collect();
        let d = points[0].len();
        let build = |p: &[f64], colors: &[u32]| {
            chromatic_alpha_complex(p, d, colors, f64::INFINITY, None).unwrap()
        };
        let k = build(&p, &colors);
        compare(&k, &simplices.into_iter().collect(), name);
        assert_eq!(k, build(&p, &colors));
        let layers: Vec<_> = colors.iter().map(|c| 2 * c + 1).collect();
        let count = layers.iter().max().unwrap() + 2;
        let nested =
            chromatic_alpha_layers(&p, d, &layers, count as usize, f64::INFINITY, None).unwrap();
        assert_eq!(k, nested.complex);
        for (j, row) in nested.rows.iter().enumerate() {
            let wanted: Vec<_> = (0..=j as u32).collect();
            assert_eq!(
                *row,
                chromatic_subcomplex_indices(&k, &layers, &wanted).unwrap()
            );
            if j % 2 == 0 {
                assert_eq!(
                    row.as_slice(),
                    if j == 0 {
                        &[]
                    } else {
                        nested.rows[j - 1].as_slice()
                    }
                );
            }
        }
        let mut rows = BTreeMap::new();
        for (selection, r, upper, image, betti) in &probes {
            let row = rows.entry(selection.clone()).or_insert_with(|| {
                let ids: Vec<_> = (0..colors.len())
                    .filter(|&v| selection.contains(&colors[v]))
                    .collect();
                let coords: Vec<_> = ids
                    .iter()
                    .flat_map(|&v| points[v].iter().copied())
                    .collect();
                let labels: Vec<_> = ids.iter().map(|&v| colors[v]).collect();
                let sub = build(&coords, &labels);
                let row = chromatic_subcomplex_indices(&k, &colors, selection).unwrap();
                let expected: BTreeMap<_, _> = row
                    .iter()
                    .map(|&i| (vertices(&k, i as usize).to_vec(), k.values[i as usize]))
                    .collect();
                let mapped = FlatSimplices {
                    vertices: sub
                        .vertices
                        .iter()
                        .map(|&v| ids[v as usize] as i32)
                        .collect(),
                    ..sub
                };
                compare(&mapped, &expected, name);
                row
            });
            assert_eq!(ranks(&k, row, *r, *upper), (*image, *betti), "{name}");
        }
        if case["kind"] == "generic" && colors.iter().max() == Some(&1) {
            assert_eq!(
                k,
                coupled_alpha_complex(&p, d, &colors, f64::INFINITY, None).unwrap()
            );
            let all_points =
                coupled_alpha_subset_x_and_all_points(&p, d, &colors, f64::INFINITY, None).unwrap();
            let mut expanded: Vec<_> = points
                .iter()
                .zip(&colors)
                .filter(|(_, c)| **c == 0)
                .flat_map(|(point, _)| point.iter().copied())
                .collect();
            let mut labels = vec![0; expanded.len() / d];
            labels.resize(labels.len() + colors.len(), 1);
            expanded.extend_from_slice(&p);
            assert_eq!(all_points, build(&expanded, &labels));
            let source = chromatic_subcomplex_indices(&all_points, &labels, &[0]).unwrap();
            for (_, r, upper, image, betti) in probes.iter().filter(|p| p.0 == [0]) {
                assert_eq!(ranks(&all_points, &source, *r, *upper), (*image, *betti));
            }
        }
    }
}

#[test]
fn planar_boundary_has_h2_and_the_full_simplex_fills_it() {
    let k = chromatic_alpha_complex(
        &[0., 0., 1., 0., 0., 1., 1., 1.],
        2,
        &[0, 1, 2, 3],
        f64::INFINITY,
        None,
    )
    .unwrap();
    let boundary: Vec<_> = (0..k.values.len())
        .filter(|&i| vertices(&k, i).len() < 4)
        .map(|i| i as u32)
        .collect();
    assert_eq!(ranks(&k, &boundary, 1., 1.), ([1, 0, 0], [1, 0, 1]));
}

#[test]
fn coordinates_shapes_colours_and_squared_radius_range() {
    for (coords, d, colors, msg) in [
        (
            vec![0.; 10],
            2,
            vec![0, 1, 2, 3, 4],
            "2D supports at most 4",
        ),
        (vec![0.; 12], 3, vec![0, 1, 2, 3], "3D supports at most 3"),
        (vec![], 2, vec![], "nonempty"),
        (vec![0.; 2], 2, vec![], "one colour"),
        (vec![f64::NAN, 0.], 2, vec![0], "finite"),
        (vec![0., 0., f64::INFINITY], 3, vec![0], "finite"),
        (vec![0.], 1, vec![0], "2D or 3D"),
        (vec![0.; 4], 4, vec![0], "2D or 3D"),
        (
            vec![-1e308, 0., 1e308, 0.],
            2,
            vec![0, 1],
            "squared radius overflows",
        ),
    ] {
        let err = chromatic_alpha_complex(&coords, d, &colors, f64::INFINITY, None).unwrap_err();
        assert!(err.to_string().contains(msg), "{err}");
    }
    for dim in [2, 3] {
        let mut coords = vec![0.; 2 * dim];
        for (x, msg) in [(2f64.powi(-539), "rounds to zero"), (1e308, "overflows")] {
            coords[dim] = x;
            for (cut, cap) in [(0., None), (f64::INFINITY, Some(0)), (1., Some(1))] {
                for build in [
                    chromatic_alpha_complex,
                    coupled_alpha_complex,
                    coupled_alpha_subset_x_and_all_points,
                ] {
                    let err = build(&coords, dim, &[0, 1], cut, cap).unwrap_err();
                    assert!(
                        matches!(err,topolab_tda::Error::InvalidInput(ref m) if m.contains(msg) && m.ends_with("rescale the points")),
                        "{err}"
                    );
                }
                assert!(chromatic_alpha_layers(&coords, dim, &[0, 1], 2, cut, cap)
                    .unwrap_err()
                    .to_string()
                    .contains(msg));
            }
        }
        for (x, expected) in [(0., 0.), (2f64.powi(-536), f64::from_bits(1))] {
            coords[dim] = x;
            let k = chromatic_alpha_complex(&coords, dim, &[0, 1], expected, None).unwrap();
            assert_eq!(k.values, [0., 0., expected]);
        }
    }
}
