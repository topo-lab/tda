//! Independent exact-reference evidence for the deliberately corrected fixture.
mod exact_reference;

#[test]
fn overflowing_centroid_fixture_has_all_four_power_cells() {
    let coords: Vec<f64> = [1.5e308, 1.6e308, 1.7e308, -1e308]
        .into_iter()
        .flat_map(|x| [x, 0.0, 0.0, 0.0])
        .collect();
    let cells = topolab_tda::alpha::weighted::alpha_cells(&coords).unwrap();
    assert_eq!(cells.cells, [3, 0, 0, 1, 1, 2]);
    assert_eq!(cells.hidden, [false; 4]);
    exact_reference::check_regular_in(&coords, &[0], &cells.cells, &cells.hidden).unwrap();
    let err = topolab_tda::alpha::weighted::weighted_alpha_filtration(&coords).unwrap_err();
    exact_reference::check_range_error(&coords, &err);
}
