//! Persistence images ([1](https://topolab.ai/tda/docs/references/#adams-et-al-2017)),
//! sampled at pixel centres.
//!
//! Every finite pair `(b, d)` with `d > b` adds `(d - b)^weight_power` times
//! the Gaussian `exp(-((x - b)^2 + (y - (d - b))^2) / (2 sigma^2))` at the
//! centre `(x, y)` of every pixel of a `rows x cols` grid over
//! `[birth_min, birth_max] x [pers_min, pers_max]`, row-major, row `r` at
//! persistence `pers_min + (r + 1/2) (pers_max - pers_min) / rows` (row 0
//! the lowest), column `c` at birth `birth_min + (c + 1/2) (birth_max -
//! birth_min) / cols`.
//!
//! A pixel is a sum, so its value depends on the order of its terms. Pairs
//! are added in input order, starting from `+0`. Only loop-invariant values
//! are hoisted (the pixel centres, each pair's squared column distances),
//! which are the same doubles computed once. Recorded outputs are in
//! `tests/fixtures/representations_recorded/` and `test/fixtures/landscape/`;
//! the binding is `persistence_image` in `rust/tda-wasm/src/api.rs`.
//!
//! [`auto_bounds`] computes the region for `bounds: 'auto'`.

use super::{check_pairs, MAX_VALUES};
use crate::Error;

/// The region of the (birth, persistence) plane an image covers.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bounds {
    /// Left edge of column 0.
    pub birth_min: f64,
    /// Right edge of the last column.
    pub birth_max: f64,
    /// Lower edge of row 0.
    pub pers_min: f64,
    /// Upper edge of the last row.
    pub pers_max: f64,
}

/// JavaScript's `Math.min` on two numbers that are not NaN: `-0` below `+0`.
fn js_min(a: f64, b: f64) -> f64 {
    if a < b || (a == b && a.is_sign_negative()) {
        a
    } else {
        b
    }
}

/// JavaScript's `Math.max` on two numbers that are not NaN: `+0` above `-0`.
fn js_max(a: f64, b: f64) -> f64 {
    if a > b || (a == b && a.is_sign_positive()) {
        a
    } else {
        b
    }
}

/// The bounds `'auto'`: the finite pairs' births and persistences (death -
/// birth) padded by 10 %, persistence from 0. A birth range below `1e-10`
/// becomes the unit interval around its centre; a largest persistence below
/// `1e-10` becomes 1. Pairs as for [`image`].
///
/// # Errors
/// [`Error::InvalidInput`] for pairs outside the contract, or no finite pair.
pub fn auto_bounds(pairs: &[f64]) -> Result<Bounds, Error> {
    check_pairs(pairs)?;
    let mut birth_min = f64::INFINITY;
    let mut birth_max = f64::NEG_INFINITY;
    let mut pers_max = f64::NEG_INFINITY;
    for p in pairs.chunks_exact(2) {
        if p[1] == f64::INFINITY {
            continue;
        }
        let birth = p[0];
        let pers = p[1] - birth;
        birth_min = js_min(birth_min, birth);
        birth_max = js_max(birth_max, birth);
        pers_max = js_max(pers_max, pers);
    }
    if birth_min == f64::INFINITY {
        return Err(Error::InvalidInput(
            "bounds 'auto' needs a finite pair; give the bounds for a diagram without one".into(),
        ));
    }
    let birth_range = birth_max - birth_min;
    if birth_range < 1e-10 {
        let centre = (birth_min + birth_max) / 2.0;
        birth_min = centre - 0.5;
        birth_max = centre + 0.5;
    } else {
        birth_min -= birth_range * 0.1;
        birth_max += birth_range * 0.1;
    }
    let pers_max = if pers_max < 1e-10 {
        1.0
    } else {
        pers_max * 1.1
    };
    Ok(Bounds {
        birth_min,
        birth_max,
        pers_min: 0.0,
        pers_max,
    })
}

/// The persistence image of `pairs` (`[birth, death, ...]`, one dimension's
/// pairs: births finite, deaths at least the births or `+inf`), row-major,
/// `rows * cols` values. Essential pairs and pairs of length zero add
/// nothing.
///
/// # Errors
/// [`Error::InvalidInput`] for pairs outside the contract, `rows` or `cols`
/// zero, `sigma` not positive and finite, `weight_power` not finite;
/// [`Error::TooLarge`] above [`MAX_VALUES`] pixels. The bounds are used as
/// given: the wrapper refuses explicit bounds that are
/// not finite with `birthMax > birthMin` and `persMax > persMin`, and
/// [`auto_bounds`] can give an empty range (births near 1e300, where
/// `centre +- 0.5` rounds to `centre`), drawn as given.
pub fn image(
    pairs: &[f64],
    rows: usize,
    cols: usize,
    bounds: Bounds,
    sigma: f64,
    weight_power: f64,
) -> Result<Vec<f64>, Error> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(20);
    check_pairs(pairs)?;
    if rows == 0 || cols == 0 {
        return Err(Error::InvalidInput(format!(
            "rows and cols must be positive, got {rows} and {cols}"
        )));
    }
    let pixels = rows
        .checked_mul(cols)
        .filter(|&p| p <= MAX_VALUES)
        .ok_or_else(|| Error::TooLarge(format!("{rows} x {cols} pixels exceed {MAX_VALUES}")))?;
    let Bounds {
        birth_min,
        birth_max,
        pers_min,
        pers_max,
    } = bounds;
    if !(sigma > 0.0 && sigma.is_finite()) {
        return Err(Error::InvalidInput(format!(
            "sigma must be positive and finite, got {sigma}"
        )));
    }
    if !weight_power.is_finite() {
        return Err(Error::InvalidInput(format!(
            "weight_power must be finite, got {weight_power}"
        )));
    }
    // Include the int-to-double conversions in the expressions.
    let dx = (birth_max - birth_min) / cols as f64;
    let dy = (pers_max - pers_min) / rows as f64;
    let gaussian_factor = 1.0 / (2.0 * sigma * sigma);
    // Scale offsets first when the inverse variance or the squared
    // offsets near the peak would overflow or lose precision.
    // exp(-x) rounds to zero before x reaches 1024. If even that
    // exponent could require an unrepresentable distance squared,
    // divide by sigma first.
    let scale_first = !gaussian_factor.is_normal() || gaussian_factor < 1024.0 / f64::MAX;
    let squared_offset = |d: f64| {
        let d = if scale_first { d / sigma } else { d };
        d * d
    };
    let gaussian_factor = if scale_first { 0.5 } else { gaussian_factor };
    let pixel_x: Vec<f64> =
        memory_phase::capacity_collect!((0..cols).map(|ix| birth_min + (ix as f64 + 0.5) * dx));
    let pixel_y: Vec<f64> =
        memory_phase::capacity_collect!((0..rows).map(|iy| pers_min + (iy as f64 + 0.5) * dy));
    let mut image = memory_phase::capacity_repeat!(0.0, pixels, (pixels) as u64);
    let mut dist_x2 = memory_phase::capacity_repeat!(0.0, cols, (cols) as u64);
    // musl's exp, bit for bit, with the table's address taken once
    // (musl_math::Exp).
    let e = musl_math::Exp::new();
    for p in pairs.chunks_exact(2) {
        let (birth, death) = (p[0], p[1]);
        if death.is_infinite() {
            continue;
        }
        let persistence = death - birth;
        if persistence <= 0.0 {
            continue;
        }
        let weight = musl_math::pow(persistence, weight_power);
        for (d2, &x) in dist_x2.iter_mut().zip(&pixel_x) {
            let dist_x = x - birth;
            *d2 = squared_offset(dist_x);
        }
        for (row, &y) in image.chunks_exact_mut(cols).zip(&pixel_y) {
            let dist_y = y - persistence;
            let dy2 = squared_offset(dist_y);
            for (v, &d2) in row.iter_mut().zip(&dist_x2) {
                *v += weight * e.eval(-(d2 + dy2) * gaussian_factor);
            }
        }
    }
    Ok(image)
}

#[cfg(test)]
mod tests {
    use super::*;

    const BOX: Bounds = Bounds {
        birth_min: 0.0,
        birth_max: 1.0,
        pers_min: 0.0,
        pers_max: 1.0,
    };

    /// Loop order: pair, row, column, no hoisting.
    fn reference(
        pairs: &[f64],
        rows: usize,
        cols: usize,
        b: Bounds,
        sigma: f64,
        wp: f64,
    ) -> Vec<f64> {
        let dx = (b.birth_max - b.birth_min) / cols as f64;
        let dy = (b.pers_max - b.pers_min) / rows as f64;
        let mut image = vec![0.0; rows * cols];
        let gaussian_factor = 1.0 / (2.0 * sigma * sigma);
        for p in pairs.chunks_exact(2) {
            let (birth, death) = (p[0], p[1]);
            if death.is_infinite() {
                continue;
            }
            let persistence = death - birth;
            if persistence <= 0.0 {
                continue;
            }
            let weight = musl_math::pow(persistence, wp);
            for iy in 0..rows {
                let pixel_y = b.pers_min + (iy as f64 + 0.5) * dy;
                for ix in 0..cols {
                    let pixel_x = b.birth_min + (ix as f64 + 0.5) * dx;
                    let dist_x = pixel_x - birth;
                    let dist_y = pixel_y - persistence;
                    image[iy * cols + ix] += weight
                        * musl_math::exp(-(dist_x * dist_x + dist_y * dist_y) * gaussian_factor);
                }
            }
        }
        image
    }

    #[test]
    fn hoisting_changes_no_bit() {
        fn same_pixel(a: f64, b: f64) -> bool {
            a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan())
        }
        assert!(same_pixel(f64::NAN, -f64::NAN));
        assert!(!same_pixel(-0., 0.));
        assert!(!same_pixel(f64::NAN, 0.));
        assert!(!same_pixel(0., f64::NAN));
        let mut s = 0x2545_f491_4f6c_dd1du64;
        let mut rand = move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        for case in 0..400 {
            let n = case % 37;
            let mut pairs = Vec::new();
            for j in 0..n {
                let b = rand() * 1.2 - 0.1;
                let d = match j % 13 {
                    5 => f64::INFINITY,
                    7 => b,
                    _ => b + rand() * rand(),
                };
                pairs.extend([b, d]);
            }
            let (rows, cols) = (1 + case % 9, 1 + (case / 9) % 11);
            let sigma = [0.1, 0.05, 1.0, 1e-3, 1e-300][case % 5];
            let wp = [1.0, 0.0, 2.0, -1.0, 0.5][(case / 5) % 5];
            let got = image(&pairs, rows, cols, BOX, sigma, wp).unwrap();
            let want = reference(&pairs, rows, cols, BOX, sigma, wp);
            let same = got.iter().zip(&want).all(|(&a, &b)| same_pixel(a, b));
            assert!(same, "case {case}");
        }
    }

    #[test]
    fn auto_bounds_cases() {
        assert_eq!(
            auto_bounds(&[0.]).unwrap_err(),
            Error::InvalidInput(
                "pairs must hold [birth, death] pairs (an even length), got length 1".into()
            )
        );
        let b = auto_bounds(&[0.3, 0.5, 0.3, 0.9, 0.3, f64::INFINITY]).unwrap();
        assert_eq!(
            (b.birth_min, b.birth_max, b.pers_min),
            (0.3 - 0.5, 0.3 + 0.5, 0.0)
        );
        assert_eq!(b.pers_max, 0.6000000000000001 * 1.1);
        assert_eq!(auto_bounds(&[0.2, 0.2]).unwrap().pers_max, 1.0);
        // -0 is Math.min's answer between -0 and +0.
        let b = auto_bounds(&[0.0, 1.0, -0.0, 1.0]).unwrap();
        assert!(b.birth_min == -0.5 && b.birth_max == 0.5);
        assert_eq!(
            auto_bounds(&[0.0, f64::INFINITY]).unwrap_err(),
            Error::InvalidInput(
                "bounds 'auto' needs a finite pair; give the bounds for a diagram without one"
                    .into()
            )
        );
        assert_eq!(
            auto_bounds(&[]).unwrap_err(),
            Error::InvalidInput(
                "bounds 'auto' needs a finite pair; give the bounds for a diagram without one"
                    .into()
            )
        );
    }

    #[test]
    fn refusals() {
        let ok = [0.0, 1.0];
        assert_eq!(
            image(&[0.0], 1, 1, BOX, 0.1, 1.0).unwrap_err(),
            Error::InvalidInput(
                "pairs must hold [birth, death] pairs (an even length), got length 1".into()
            )
        );
        assert_eq!(
            image(&ok, 0, 1, BOX, 0.1, 1.0).unwrap_err(),
            Error::InvalidInput("rows and cols must be positive, got 0 and 1".into())
        );
        assert_eq!(
            image(&ok, 1 << 14, 1 << 14, BOX, 0.1, 1.0).unwrap_err(),
            Error::TooLarge("16384 x 16384 pixels exceed 134217728".into())
        );
        // Degenerate bounds are drawn as they are.
        let flat = Bounds {
            pers_max: 0.0,
            ..BOX
        };
        assert_eq!(image(&ok, 1, 2, flat, 0.1, 1.0).unwrap().len(), 2);
        assert_eq!(
            image(&ok, 1, 1, BOX, 0.0, 1.0).unwrap_err(),
            Error::InvalidInput("sigma must be positive and finite, got 0".into())
        );
        assert_eq!(
            image(&ok, 1, 1, BOX, f64::INFINITY, 1.0).unwrap_err(),
            Error::InvalidInput("sigma must be positive and finite, got inf".into())
        );
        assert_eq!(
            image(&ok, 1, 1, BOX, 0.1, f64::NAN).unwrap_err(),
            Error::InvalidInput("weight_power must be finite, got NaN".into())
        );
    }
}
