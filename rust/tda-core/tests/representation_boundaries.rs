use topolab_tda::representations::betti::betti_curves;
use topolab_tda::Error;

#[test]
fn even_dimension_lengths_can_overflow_their_sum() {
    // Each length separately describes whole pairs, but their sum wraps to
    // zero. It must not match the empty input.
    assert!(matches!(
        betti_curves(&[], &[usize::MAX - 1, 2], &[1.0]),
        Err(Error::InvalidInput(message)) if message.contains("overflow")
    ));
}

#[test]
fn empty_dimensions_still_count_towards_the_output_limit() {
    // The two small inputs describe exactly 2^32 output entries.
    let dimensions = vec![0; 1 << 16];
    let grid = vec![0.0; 1 << 16];
    assert!(matches!(
        betti_curves(&[], &dimensions, &grid),
        Err(Error::TooLarge(_))
    ));
    assert!(betti_curves(&[], &dimensions, &[]).unwrap().is_empty());
}

#[test]
fn invalid_intervals_are_rejected_even_when_no_value_would_be_returned() {
    for grid in [&[][..], &[1.0], &[0.0, 1.0], &[2.0, 0.0, 1.0]] {
        assert!(matches!(
            betti_curves(&[0.0, 1.0, 3.0, 2.0], &[2, 0, 2], grid),
            Err(Error::InvalidInput(message)) if message.contains("dimension 2, pair 0")
        ));
    }
}

#[test]
fn auto_bounds_ignore_essential_bars_and_pad_a_single_birth() {
    use topolab_tda::representations::image::auto_bounds;

    let bounds = auto_bounds(&[100.0, f64::INFINITY, -0.0, 2.0, 0.0, 1.0]).unwrap();
    assert_eq!((bounds.birth_min, bounds.birth_max), (-0.5, 0.5));
    assert_eq!((bounds.pers_min, bounds.pers_max), (0.0, 2.2));
}

#[test]
fn rips_checks_dimensions_before_reading_coordinates_or_distances() {
    use topolab_tda::rips::{rips_from_distance_matrix, rips_from_points, RipsOptions};

    let opts = RipsOptions::default();
    assert!(matches!(
        rips_from_points(&[1.0], 0, &opts),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        rips_from_distance_matrix(&[], 0, &opts),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        rips_from_distance_matrix(&[], usize::MAX, &opts),
        Err(Error::TooLarge(_))
    ));
}

#[test]
fn sparse_edges_do_not_make_an_oversized_simplex_key_safe() {
    use topolab_tda::rips::{rips_from_points, RipsOptions};

    // Only the first edge survives, but C(600, 4) exceeds a 32-bit index.
    let mut points: Vec<_> = (0..600).map(f64::from).collect();
    points[0] = 0.5;
    let mut opts = RipsOptions {
        max_dim: 4,
        threshold: 0.5,
        ..RipsOptions::default()
    };
    assert!(matches!(
        rips_from_points(&points, 1, &opts),
        Err(Error::TooLarge(message)) if message.contains("C(600, 4)")
    ));
    opts.max_dim = 3;
    let pairs = rips_from_points(&points, 1, &opts).unwrap();
    assert_eq!(pairs.len(), 600);
    assert_eq!(pairs.iter().filter(|p| p.death == 0.5).count(), 1);
    assert_eq!(
        pairs.iter().filter(|p| p.death == f64::INFINITY).count(),
        599
    );
}
