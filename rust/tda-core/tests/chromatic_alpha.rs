//! End-to-end checks on the labelled complexes and their inclusions.
use topolab_tda::chromatic_alpha::{
    chromatic_alpha_complex, chromatic_alpha_layers, coupled_alpha_complex,
};

#[test]
fn three_singletons_form_a_triangle_at_its_enclosing_radius() {
    for dim in [2, 3] {
        let points: Vec<_> = [[0., 0., 0.], [2., 0., 0.], [0., 2., 0.]]
            .iter()
            .flat_map(|p| p[..dim].to_vec())
            .collect();
        let k = chromatic_alpha_complex(&points, dim, &[0, 1, 2], f64::INFINITY, None).unwrap();
        assert_eq!(k.values, vec![0., 0., 0., 1., 1., 2., 2.]);
        let rows =
            chromatic_alpha_layers(&points, dim, &[0, 1, 2], 3, f64::INFINITY, None).unwrap();
        assert_eq!(
            rows.rows.iter().map(Vec::len).collect::<Vec<_>>(),
            [1, 3, 7]
        );
        assert!(rows.rows[0].iter().all(|i| rows.rows[1].contains(i)));
        assert_eq!(rows.complex, k);
    }
}

#[test]
fn coupled_builds_more_than_24_points() {
    let coords: Vec<_> = (0..32)
        .flat_map(|i| [i as f64, (i * i % 37) as f64])
        .collect();
    let colors: Vec<_> = (0..32).map(|i| i % 2).collect();
    let k = coupled_alpha_complex(&coords, 2, &colors, f64::INFINITY, None).unwrap();
    assert!(k.values.len() > 32);
    assert!(k.values.windows(2).all(|w| w[0] <= w[1]));
}

fn compare_record(case: &serde_json::Value, relative: f64) {
    use std::collections::BTreeMap;
    let points: Vec<Vec<f64>> = serde_json::from_value(case["points"].clone()).unwrap();
    let colors: Vec<u32> = serde_json::from_value(case["colors"].clone()).unwrap();
    let rows: Vec<(Vec<i32>, f64)> = serde_json::from_value(case["simplices"].clone()).unwrap();
    let mut expected: BTreeMap<_, _> = rows.into_iter().collect();
    let xy: Vec<_> = points.into_iter().flatten().collect();
    let got = coupled_alpha_complex(&xy, 2, &colors, f64::INFINITY, None).unwrap();
    assert_eq!(got.values.len(), expected.len());
    for (w, &r) in got.offsets.windows(2).zip(&got.values) {
        let ids = &got.vertices[w[0] as usize..w[1] as usize];
        let v = expected
            .remove(ids)
            .unwrap_or_else(|| panic!("unexpected or duplicate simplex {ids:?}"));
        assert!((v - r).abs() <= relative * v, "{ids:?}: {r} vs {v}");
    }
}

#[test]
fn agrees_with_the_exhaustive_planar_oracle() {
    let cases: Vec<_> = serde_json::from_str(include_str!(
        "../../../test/fixtures/chromatic_alpha/planar-rational.json"
    ))
    .unwrap();
    for case in cases {
        compare_record(&case, 2f64.powi(-44));
    }
}

#[test]
fn agrees_with_chromatic_tda() {
    let case: serde_json::Value = serde_json::from_str(include_str!(
        "../../../test/fixtures/chromatic_alpha/chromatic-tda.json"
    ))
    .unwrap();
    assert_eq!(case["chromatic_tda"], "1.1.8");
    // chromatic_tda uses a lift perturbation of 1e-9 by default.
    compare_record(&case, 2e-5);
}

#[test]
fn tied_sites_have_consistent_restrictions_and_stable_labels() {
    use topolab_tda::chromatic_alpha::chromatic_subcomplex_indices;
    let p = [0., 0., 0., 0., 0., 0., 0., 0., 0., 2., 0., 0., 1., 0., 0.];
    let labels = [4, 4, 9, 4, 9];
    let k = chromatic_alpha_complex(&p, 3, &labels, f64::INFINITY, None).unwrap();
    assert!(k.vertices.contains(&1));
    assert!(chromatic_subcomplex_indices(&k, &labels, &[])
        .unwrap()
        .is_empty());
    let ids = chromatic_subcomplex_indices(&k, &labels, &[4]).unwrap();
    let values: Vec<_> = ids.iter().map(|&i| k.values[i as usize]).collect();
    assert_eq!(values, [0., 0., 0., 0., 1.]);
    for d in [0, 1, 2] {
        let cut = chromatic_alpha_complex(&p, 3, &labels, 0.25, Some(d)).unwrap();
        let expected: Vec<_> = k
            .offsets
            .windows(2)
            .zip(&k.values)
            .filter(|(w, r)| w[1] - w[0] <= d as u32 + 1 && **r <= 0.25)
            .map(|(w, &r)| (k.vertices[w[0] as usize..w[1] as usize].to_vec(), r))
            .collect();
        let actual: Vec<_> = cut
            .offsets
            .windows(2)
            .zip(&cut.values)
            .map(|(w, &r)| (cut.vertices[w[0] as usize..w[1] as usize].to_vec(), r))
            .collect();
        assert_eq!(actual, expected);
    }
}
