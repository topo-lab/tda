use topolab_tda::chromatic_alpha::coupled_alpha_complex;

#[test]
fn square_closed_forms() {
    // Four survivors on a square around one deleted centre point.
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
