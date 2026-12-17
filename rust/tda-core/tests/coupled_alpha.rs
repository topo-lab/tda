use topolab_tda::chromatic_alpha::coupled_alpha_complex;

#[test]
fn square_closed_forms() {
    // Four points of X on a square around a centre point outside X.
    let coords = [1.0, 0.0, 0.0, 1.0, -1.0, 0.0, 0.0, -1.0, 0.0, 0.0];
    let s = coupled_alpha_complex(&coords, 2, &[0, 0, 0, 0, 1], f64::INFINITY, Some(2)).unwrap();
    let value = |v: &[i32]| {
        (0..s.values.len())
            .find(|&k| &s.vertices[s.offsets[k] as usize..s.offsets[k + 1] as usize] == v)
            .map(|k| s.values[k])
    };
    assert_eq!(s.values.len(), 21);
    assert_eq!(value(&[0, 1]), Some(0.5));
    assert_eq!(value(&[0, 1, 3]), Some(1.0));
    assert_eq!(value(&[0, 4]), Some(0.25));
    assert_eq!(value(&[0, 1, 4]), Some(0.5));
}

#[test]
fn triangulated_tie_counts() {
    let square = [1., 0., 0., 1., -1., 0., 0., -1.];
    let grid = [2., 1., 1., 1., 2., 1., 0., 3., 0., 3., 1., 0., 3., 1.];
    for (coords, labels, expected) in [
        (&square[..], &[0, 0, 0, 0][..], [4, 5, 2, 0]),
        (&grid[..], &[0, 0, 0, 0, 0, 0, 1][..], [7, 12, 9, 3]),
    ] {
        let k = coupled_alpha_complex(coords, 2, labels, f64::INFINITY, Some(3)).unwrap();
        let mut counts = [0; 4];
        for w in k.offsets.windows(2) {
            counts[(w[1] - w[0] - 1) as usize] += 1;
        }
        assert_eq!(counts, expected);
    }
}
