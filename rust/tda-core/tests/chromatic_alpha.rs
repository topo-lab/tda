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
