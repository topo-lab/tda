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
        for (x, expected) in [(0., 1.), (0.5, 0.), (sigma, (-0.5_f64).exp())] {
            let pixel = image(&[x, x + 1.], 1, 1, bounds, sigma, 1.).unwrap()[0];
            assert_eq!(pixel, expected);
        }
    }
}
