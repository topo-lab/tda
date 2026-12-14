use topolab_tda::ellipsoid::{cech, fit_ellipsoids, Error, Options};

#[test]
fn rescaling_does_not_mask_a_singular_shape() {
    let fit = Options {
        neighborhood_size: 2,
        axes_ratio: 2f64.powi(550),
        ..Options::default()
    };
    // The squared minor axis 2^-1100 rounds to zero even in rescaled units.
    for scale in [1., 2f64.powi(600), 2f64.powi(-600)] {
        let points = [0., 0., scale, 0.];
        let err = fit_ellipsoids(&points, 2, &fit).unwrap_err();
        assert!(
            matches!(err, Error::Failed(ref msg) if msg.contains("too thin")),
            "{err:?}"
        );
        let ordinary = fit_ellipsoids(
            &points,
            2,
            &Options {
                axes_ratio: 2.,
                ..fit.clone()
            },
        )
        .unwrap();
        assert_eq!(ordinary[1].center, [scale, 0.]);
        assert_eq!(ordinary[1].semi_axes, [1., 0.5]);
    }
}

#[test]
fn two_horizontal_neighbourhoods_reject_unrepresentable_vertical_contact() {
    // The two rows are gap apart. The two closest points at each site
    // lie on its row. Vertical contact needs radius gap * ratio / 2.
    let gap = 2f64.powi(1000);
    let points = [0., 0., gap / 4., 0., 0., gap, gap / 4., gap];
    let mut opts = cech::CechOptions {
        max_simplex_dimension: 1,
        fit: Options {
            neighborhood_size: 2,
            axes_ratio: 2f64.powi(515),
            ..Options::default()
        },
        ..Default::default()
    };
    let err = cech::simplices(&points, 2, &opts).unwrap_err();
    assert!(
        matches!(err,Error::Invalid(ref msg) if msg.contains("rescale the points")),
        "{err:?}"
    );
    opts.fit.axes_ratio = 2.;
    let ok = cech::simplices(&points, 2, &opts).unwrap();
    assert_eq!(ok.offsets.len(), 11);
    assert!(ok.values.contains(&(2. * gap)));
}
