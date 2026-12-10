//! End-to-end checks on the labelled complexes and their inclusions.
use topolab_tda::chromatic_alpha::{chromatic_alpha_complex, coupled_alpha_complex, nested_alpha_complex};

#[test]
fn three_singletons_form_a_triangle_at_its_enclosing_radius() {
    for dim in [2, 3] {
        let points: Vec<_> = [[0.,0.,0.], [2.,0.,0.], [0.,2.,0.]].iter()
            .flat_map(|p| p[..dim].to_vec()).collect();
        let k = chromatic_alpha_complex(&points, dim, &[0,1,2], f64::INFINITY, None).unwrap();
        assert_eq!(k.values, vec![0.,0.,0.,1.,1.,2.,2.]);
        let rows = nested_alpha_complex(&points, dim, &[0,1,2], 3, f64::INFINITY, None).unwrap();
        assert_eq!(rows.rows.iter().map(Vec::len).collect::<Vec<_>>(), [1,3,7]);
        assert!(rows.rows[0].iter().all(|i| rows.rows[1].contains(i)));
        assert_eq!(rows.complex, k);
    }
}

#[test]
fn coupled_builds_more_than_24_points() {
    let coords: Vec<_> = (0..32).flat_map(|i| [i as f64, (i*i%37) as f64]).collect();
    let colors: Vec<_> = (0..32).map(|i| i % 2).collect();
    let k = coupled_alpha_complex(&coords, 2, &colors, f64::INFINITY, None).unwrap();
    assert!(k.values.len() > 32);
    assert!(k.values.windows(2).all(|w| w[0] <= w[1]));
}
