//! Persistence images ([1](https://topolab.ai/tda/docs/references/#adams-et-al-2017)),
//! integrated over pixel areas (Adams et al., §4, Definitions 1–2).
//!
//! A finite interval with positive persistence p adds p^weight_power times
//! the probability mass of a normal centred at (birth, p), with independent
//! coordinates of standard deviation sigma. The bounds give the outer edges.
//! Rows run from low to high persistence and columns from low to high birth.
//! For example, the unit pixel centred at (0, 1) receives 0.1466314963084118
//! from [0, 1) with sigma = 1. Terms accumulate in input order.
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

// Integrate a standard normal over a pixel. In a tail subtract survival
// probabilities on the near side of zero, never two numbers close to one.
// For narrow bins use the local integral through order width^3 to avoid
// losing the entire difference to rounding of the CDF at the two edges.
fn mass(lo: f64, hi: f64) -> f64 {
    use std::f64::consts::FRAC_1_SQRT_2;
    let width = hi - lo;
    let mid = 0.5 * (lo + hi);
    if lo == hi {
        return 0.;
    }
    if width.abs() * (1. + mid.abs()) < 1e-3 {
        return width
            * 0.398_942_280_401_432_7
            * libm::exp(-0.5 * mid * mid)
            * (1. + (mid * mid - 1.) * width * width / 24.);
    }
    let (a, b) = (lo * FRAC_1_SQRT_2, hi * FRAC_1_SQRT_2);
    0.5 * if lo >= 0. {
        libm::erfc(a) - libm::erfc(b)
    } else if hi <= 0. {
        libm::erfc(-b) - libm::erfc(-a)
    } else {
        libm::erf(b) - libm::erf(a)
    }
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
    let dx = (birth_max - birth_min) / cols as f64;
    let dy = (pers_max - pers_min) / rows as f64;
    let mut image = memory_phase::capacity_repeat!(0.0, pixels, (pixels) as u64);
    let mut columns = memory_phase::capacity_repeat!(0.0, cols, (cols) as u64);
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
        let x = |i: usize| (birth_min + i as f64 * dx - birth) / sigma;
        let y = |i: usize| (pers_min + i as f64 * dy - persistence) / sigma;
        for (i, col) in columns.iter_mut().enumerate() {
            *col = mass(x(i), x(i + 1));
        }
        for (j, row) in image.chunks_exact_mut(cols).enumerate() {
            let vertical = mass(y(j), y(j + 1));
            for (v, &horizontal) in row.iter_mut().zip(&columns) {
                *v += weight * (horizontal * vertical);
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
                let y = |i: usize| (b.pers_min + i as f64 * dy - persistence) / sigma;
                for ix in 0..cols {
                    let x = |i: usize| (b.birth_min + i as f64 * dx - birth) / sigma;
                    image[iy * cols + ix] +=
                        weight * (mass(x(ix), x(ix + 1)) * mass(y(iy), y(iy + 1)));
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
    fn tiny_bins_retain_mass() {
        assert!((mass(-1e-200, 1e-200) / 1e-200 - 0.7978845608028654).abs() < 1e-15);
        assert_eq!(mass(1e200, 1e200), 0.);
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
