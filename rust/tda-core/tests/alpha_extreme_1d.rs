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
    let f = topolab_tda::alpha::weighted::weighted_alpha_filtration(&coords).unwrap();
    let cx = exact_reference::Complex {
        top: 1,
        simplices: std::array::from_fn(|d| f.simplices[d].as_slice()),
        facets: std::array::from_fn(|d| f.facets[d].as_slice()),
    };
    assert_eq!(
        exact_reference::check_alpha_values(
            &coords,
            &cx,
            std::array::from_fn(|d| f.values[d].as_slice())
        )
        .unwrap(),
        0
    );
    assert_eq!(f.values[0], [-0.0; 4]);
    assert_eq!(f.values[1], [f64::INFINITY; 3]);
}
