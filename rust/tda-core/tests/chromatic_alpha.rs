//! End-to-end checks on the labelled complexes and their inclusions.
use topolab_tda::chromatic_alpha::{
    chromatic_alpha_complex, coupled_alpha_complex, nested_alpha_complex,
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
        let rows = nested_alpha_complex(&points, dim, &[0, 1, 2], 3, f64::INFINITY, None).unwrap();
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

#[allow(dead_code)]
#[path = "support/bounded_coupled_alpha/mod.rs"]
mod bounded_coupled_alpha;

#[test]
fn agrees_with_the_exhaustive_planar_oracle() {
    use std::collections::BTreeMap;
    let mut seed = 125u64;
    for n in 5..=14 {
        let xy: Vec<_> = (0..2 * n)
            .map(|_| {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                (seed >> 11) as f64 / (1u64 << 53) as f64
            })
            .collect();
        let colors: Vec<_> = (0..n).map(|i| i as u32 % 2).collect();
        let labels: Vec<_> = colors.iter().map(|&i| i as f64).collect();
        let reference =
            bounded_coupled_alpha::coupled_alpha_complex_2d(&xy, &labels, f64::INFINITY, 3)
                .unwrap();
        let got = coupled_alpha_complex(&xy, 2, &colors, f64::INFINITY, None).unwrap();
        let values: BTreeMap<_, _> = reference
            .offsets
            .windows(2)
            .zip(&reference.values)
            .map(|(w, &r)| (&reference.vertices[w[0] as usize..w[1] as usize], r))
            .collect();
        assert_eq!(values.len(), got.values.len());
        for (w, &r) in got.offsets.windows(2).zip(&got.values) {
            let expected = values[&got.vertices[w[0] as usize..w[1] as usize]];
            assert!(
                (expected - r).abs() <= 1e-11 * expected.max(1.),
                "{expected} vs {r}"
            );
        }
    }
}

#[test]
fn tied_sites_have_consistent_restrictions_and_stable_labels() {
    use topolab_tda::chromatic_alpha::color_subcomplex;
    let p = [0., 0., 0., 0., 0., 0., 0., 0., 0., 2., 0., 0., 1., 0., 0.];
    let labels = [4, 4, 9, 4, 9];
    let k = chromatic_alpha_complex(&p, 3, &labels, f64::INFINITY, None).unwrap();
    assert!(k.vertices.contains(&1));
    assert!(color_subcomplex(&k, &labels, &[]).unwrap().is_empty());
    let ids = color_subcomplex(&k, &labels, &[4]).unwrap();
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
