use topolab_tda::representations::image::{image, Bounds};
use topolab_tda::rips::{rips_from_points, RipsOptions};

#[test]
fn rips_separates_tiny_points() {
    for gap in [1e-200, 1e-154, 1., 1e200] {
        for threshold in [0., gap, f64::INFINITY] {
            let opts = RipsOptions {
                threshold,
                ..Default::default()
            };
            let pairs = rips_from_points(&[0., gap], 1, &opts).unwrap();
            assert_eq!(pairs.len(), 2);
            assert!(pairs.iter().all(|p| p.dim == 0 && p.birth == 0.));
            let end = pairs.iter().map(|p| p.death).fold(f64::INFINITY, f64::min);
            assert_eq!(end, if threshold == 0. { f64::INFINITY } else { gap });
        }
    }
}

#[test]
fn image_peak_for_tiny_sigma() {
    let bounds = Bounds {
        birth_min: -1.,
        birth_max: 1.,
        pers_min: 0.,
        pers_max: 2.,
    };
    for sigma in [1e-200, 1e-300] {
        for (x, expected) in [(0., 1.), (0.5, 1.), (sigma, 1.), (2., 0.)] {
            let pixel = image(&[x, x + 1.], 1, 1, bounds, sigma, 1.).unwrap()[0];
            assert_eq!(pixel, expected);
        }
    }
}

#[test]
fn adams_pixel_integrates_the_normalized_surface() {
    let bounds = Bounds {
        birth_min: -0.5,
        birth_max: 0.5,
        pers_min: 0.5,
        pers_max: 1.5,
    };
    let v = image(&[0., 1., 0., 0., 0., f64::INFINITY], 1, 1, bounds, 1., 0.).unwrap()[0];
    assert!((v - 0.1466314963084118).abs() < 1e-15, "{v}");
    // Standard normal CDF from 9 to 10, times erf(0.5 / sqrt(2)).
    for (lo, hi) in [(9., 10.), (-10., -9.)] {
        let tail = image(
            &[0., 1.],
            1,
            1,
            Bounds {
                birth_min: lo,
                birth_max: hi,
                ..bounds
            },
            1.,
            1.,
        )
        .unwrap()[0];
        assert!((tail / 4.3213544962218436e-20 - 1.).abs() < 5e-14, "{tail}");
    }
}
