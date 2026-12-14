//! Coarsening a presented module onto a grid, as RIVET does to keep its
//! augmented arrangement small ([32](https://topolab.ai/tda/docs/references/#lesnick-and-wright-2015),
//! section 8.2).
//!
//! For a grid `G = X x Y` whose largest point is above every grade, the
//! coarsened module at a point `p` is the module at the largest grid point
//! below `p` (zero below the grid). A grade `g` is at most that point exactly
//! when its round-up to the grid (the least grid point above `g`) is at most
//! `p`, so the presentation of the coarsened module is the presentation with
//! every grade rounded up, made minimal again. On a bifiltration this is
//! rounding every cell's grade up, which is what RIVET's `--xbins` and
//! `--ybins` do; [`uniform_grid`] is its grid.
//!
//! RIVET's grid values are exact rationals of the decimals of its input. A
//! grade is rounded onto RIVET's grid the same way: the grade, the ends of
//! the range and the number of bins are compared exactly, each double as
//! the shortest decimal that reads as it (the decimal of a file), so that a
//! grade equal to a grid value in decimal (0.1 on the grid 0.1, 0.2, 0.3 of
//! three bins over `[0, 0.3]`) is rounded to that value even where the
//! double of the grid value is below it.

use core::cmp::Ordering;

use super::{minimal_presentation, Firep, GradedMatrix, Presentation};
use crate::Error;

/// RIVET's grid of `bins` values over `[lo, hi]`: `lo + k (hi - lo) / bins`
/// for `k = 1 ..= bins`, the last exactly `hi` (`lo` itself is rounded up
/// to the first value). `lo <= hi`, both finite, and `bins >= 1`.
pub fn uniform_grid(lo: f64, hi: f64, bins: usize) -> Result<Vec<f64>, Error> {
    check_range(lo, hi, bins)?;
    let mut grid: Vec<f64> = (1..=bins).map(|k| grid_value(lo, hi, k, bins)).collect();
    grid.dedup();
    Ok(grid)
}

fn check_range(lo: f64, hi: f64, bins: usize) -> Result<(), Error> {
    if !(lo.is_finite() && hi.is_finite() && lo <= hi) || bins == 0 {
        return Err(Error::InvalidInput(format!(
            "grid: need finite lo <= hi and at least one bin, got [{lo}, {hi}] and {bins} bins"
        )));
    }
    Ok(())
}

/// Value `k` (1-based) of RIVET's grid as a double; the last is `hi`.
fn grid_value(lo: f64, hi: f64, k: usize, bins: usize) -> f64 {
    if k == bins {
        hi
    } else {
        let v = lo + (hi - lo) * (k as f64) / (bins as f64);
        if v.is_finite() {
            v
        } else {
            // The span or its product with k overflowed. Weight the finite
            // endpoints separately and bound rounding at the two ends.
            let t = k as f64 / bins as f64;
            (lo * (1.0 - t) + hi * t).clamp(lo, hi)
        }
    }
}

/// The least value of `grid` at least `v`, if any.
fn round_up(grid: &[f64], v: f64) -> Option<f64> {
    grid.get(grid.partition_point(|&g| g < v)).copied()
}

// ---------------------------------------------------------------------------
// Exact comparisons with RIVET's grid
// ---------------------------------------------------------------------------

/// A finite double as the shortest decimal that reads as it,
/// `±digits · 10^exp` (at most 17 digits).
#[derive(Clone, Copy, Debug)]
struct Decimal {
    negative: bool,
    digits: u128,
    exp: i32,
}

impl Decimal {
    fn of(v: f64) -> Decimal {
        // `{:e}` writes the shortest decimal that reads as v: "-1.2345e-7".
        let s = format!("{v:e}");
        let (mantissa, exp) = s.split_once('e').expect("{:e} has an exponent");
        let negative = mantissa.starts_with('-');
        let mantissa = mantissa.trim_start_matches('-');
        let (int, frac) = mantissa.split_once('.').unwrap_or((mantissa, ""));
        let mut digits = 0u128;
        for b in int.bytes().chain(frac.bytes()) {
            digits = digits * 10 + u128::from(b - b'0');
        }
        let exp: i32 = exp.parse().expect("{:e} writes an integer exponent");
        Decimal {
            negative,
            digits,
            exp: exp - frac.len() as i32,
        }
    }
}

/// A non-negative integer, base 2^32, least significant limb first, no
/// high zero limbs.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
struct Natural(Vec<u32>);

impl Natural {
    fn of(mut v: u128) -> Natural {
        let mut limbs = Vec::new();
        while v != 0 {
            limbs.push(v as u32);
            v >>= 32;
        }
        Natural(limbs)
    }

    fn times(&mut self, m: u32) {
        let mut carry = 0u64;
        for limb in &mut self.0 {
            let t = u64::from(*limb) * u64::from(m) + carry;
            *limb = t as u32;
            carry = t >> 32;
        }
        if carry != 0 {
            self.0.push(carry as u32);
        }
        if m == 0 {
            self.0.clear();
        }
    }

    fn times_pow10(&mut self, mut n: u32) {
        while n >= 9 {
            self.times(1_000_000_000);
            n -= 9;
        }
        self.times(10u32.pow(n));
    }

    fn add(&mut self, other: &Natural) {
        if self.0.len() < other.0.len() {
            self.0.resize(other.0.len(), 0);
        }
        let mut carry = 0u64;
        for (i, limb) in self.0.iter_mut().enumerate() {
            let t = u64::from(*limb) + u64::from(other.0.get(i).copied().unwrap_or(0)) + carry;
            *limb = t as u32;
            carry = t >> 32;
        }
        if carry != 0 {
            self.0.push(carry as u32);
        }
    }

    fn compare(&self, other: &Natural) -> Ordering {
        self.0
            .len()
            .cmp(&other.0.len())
            .then_with(|| self.0.iter().rev().cmp(other.0.iter().rev()))
    }
}

/// RIVET's grid of `bins` values over `[lo, hi]` on one axis, a grade
/// rounded up to it exactly (see the module documentation).
struct UniformGrid {
    lo: f64,
    hi: f64,
    bins: usize,
    lo_decimal: Decimal,
    hi_decimal: Decimal,
}

impl UniformGrid {
    fn new(lo: f64, hi: f64, bins: usize) -> Result<UniformGrid, Error> {
        check_range(lo, hi, bins)?;
        Ok(UniformGrid {
            lo,
            hi,
            bins,
            lo_decimal: Decimal::of(lo),
            hi_decimal: Decimal::of(hi),
        })
    }

    /// Whether `v <= lo + k (hi - lo) / bins` exactly, that is
    /// `bins·v <= k·hi + (bins - k)·lo`, every double its shortest decimal.
    fn at_most(&self, v: Decimal, k: usize) -> bool {
        // (coefficient, negated, number): bins·v - k·hi - (bins - k)·lo <= 0.
        let terms = [
            (self.bins, false, v),
            (k, true, self.hi_decimal),
            (self.bins - k, true, self.lo_decimal),
        ];
        let live = || terms.iter().filter(|&&(c, _, d)| c != 0 && d.digits != 0);
        let Some(low) = live().map(|t| t.2.exp).min() else {
            return true;
        };
        let (mut above, mut below) = (Natural::default(), Natural::default());
        for &(c, negated, d) in live() {
            // At most 2^64 · 10^17 < 2^121.
            let mut n = Natural::of(c as u128 * d.digits);
            n.times_pow10((d.exp - low) as u32);
            if negated != d.negative {
                below.add(&n);
            } else {
                above.add(&n);
            }
        }
        above.compare(&below) != Ordering::Greater
    }

    /// The least grid value at least `v`, as a double; `None` above `hi`.
    fn round_up(&self, v: f64) -> Option<f64> {
        let d = Decimal::of(v);
        if !self.at_most(d, self.bins) {
            return None;
        }
        // The least k in 1..=bins with v at most value k.
        let (mut low, mut high) = (1, self.bins);
        while low < high {
            let mid = low + (high - low) / 2;
            if self.at_most(d, mid) {
                high = mid;
            } else {
                low = mid + 1;
            }
        }
        Some(grid_value(self.lo, self.hi, low, self.bins))
    }
}

impl Presentation {
    /// The minimal presentation of the module coarsened onto the grid
    /// `x_grid` x `y_grid`: every grade rounded up to the least grid point
    /// above it (see the module documentation). Each grid must be finite and
    /// strictly increasing, with its last value at least the largest grade
    /// on its axis; an empty grid leaves that axis as it is.
    pub fn coarsen(&self, x_grid: &[f64], y_grid: &[f64]) -> Result<Presentation, Error> {
        for (grid, axis, top) in [(x_grid, "x", self.xs.last()), (y_grid, "y", self.ys.last())] {
            if grid.iter().any(|v| !v.is_finite()) || grid.windows(2).any(|w| w[0] >= w[1]) {
                return Err(Error::InvalidInput(format!(
                    "coarsen: the {axis} grid must be finite and strictly increasing"
                )));
            }
            if let (Some(&last), Some(&top)) = (grid.last(), top) {
                if last < top {
                    return Err(Error::InvalidInput(format!(
                        "coarsen: the {axis} grid ends at {last}, below the largest grade {top}"
                    )));
                }
            }
        }
        let snap = |axis: &[f64], grid: &[f64]| -> Vec<f64> {
            axis.iter()
                .map(|&v| {
                    if grid.is_empty() {
                        v
                    } else {
                        round_up(grid, v).expect("checked above")
                    }
                })
                .collect()
        };
        self.with_axes(&snap(&self.xs, x_grid), &snap(&self.ys, y_grid))
    }

    /// [`Presentation::coarsen`] onto RIVET's grids: `xbins` bins over
    /// `x_range` (default: the range of the grades' first coordinates) and
    /// `ybins` over `y_range` (see [`uniform_grid`]). As in RIVET, an axis is
    /// left as it is when its number of bins is 0 or it has at most that
    /// many distinct grades (here, the presentation's). A grade equal to a
    /// grid value, the numbers compared as their shortest decimals, is
    /// rounded to that value (see the module documentation).
    pub fn coarsen_bins(
        &self,
        xbins: usize,
        ybins: usize,
        x_range: Option<[f64; 2]>,
        y_range: Option<[f64; 2]>,
    ) -> Result<Presentation, Error> {
        let axis = |values: &[f64], bins: usize, range: Option<[f64; 2]>| {
            (bins != 0 && values.len() > bins)
                .then(|| (bins, range.unwrap_or([values[0], values[values.len() - 1]])))
        };
        self.coarsen_uniform(
            axis(&self.xs, xbins, x_range),
            axis(&self.ys, ybins, y_range),
        )
    }

    /// The module coarsened onto RIVET's grid of `bins` values over `[lo,
    /// hi]` on each axis given as `(bins, [lo, hi])`, every grade rounded up
    /// exactly (see the module documentation); an axis given as `None` is
    /// left as it is. `hi` must be at least the largest grade on its axis.
    pub(super) fn coarsen_uniform(
        &self,
        x: Option<(usize, [f64; 2])>,
        y: Option<(usize, [f64; 2])>,
    ) -> Result<Presentation, Error> {
        if x.is_none() && y.is_none() {
            return Ok(self.clone());
        }
        let grid = |axis: Option<(usize, [f64; 2])>| {
            axis.map(|(bins, [lo, hi])| UniformGrid::new(lo, hi, bins))
                .transpose()
        };
        let (x_grid, y_grid) = (grid(x)?, grid(y)?);
        let snap = |values: &[f64], grid: &Option<UniformGrid>, axis: &str| match grid {
            None => Ok(values.to_vec()),
            Some(g) => values
                .iter()
                .map(|&v| {
                    g.round_up(v).ok_or_else(|| {
                        let top = values[values.len() - 1];
                        Error::InvalidInput(format!(
                            "coarsen: the {axis} grid ends at {}, below the largest grade {top}",
                            g.hi
                        ))
                    })
                })
                .collect(),
        };
        let xs = snap(&self.xs, &x_grid, "x")?;
        let ys = snap(&self.ys, &y_grid, "y")?;
        self.with_axes(&xs, &ys)
    }

    /// The presentation with the grades' coordinates `xs[i]` for `self.xs[i]`
    /// and `ys[j]` for `self.ys[j]` (non-decreasing), made minimal again.
    fn with_axes(&self, xs: &[f64], ys: &[f64]) -> Result<Presentation, Error> {
        let grade = |g: &(u32, u32)| [xs[g.0 as usize], ys[g.1 as usize]];
        // The presentation as a chain complex relations -> generators -> 0.
        let firep = Firep {
            high: GradedMatrix {
                grades: self.col_grades.iter().map(grade).collect(),
                offsets: self.offsets.clone(),
                rows: self.rows.clone(),
            },
            low: GradedMatrix {
                grades: self.row_grades.iter().map(grade).collect(),
                offsets: vec![0; self.row_grades.len() + 1],
                rows: Vec::new(),
            },
            low_rank: 0,
        };
        minimal_presentation(&firep)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shortest_decimals() {
        for (v, negative, digits, exp) in [
            (0.1, false, 1, -1),
            (0.3, false, 3, -1),
            (123.45, false, 12345, -2),
            (-2.5, true, 25, -1),
            (0.0, false, 0, 0),
            (-0.0, true, 0, 0),
            (1e21, false, 1, 21),
            (0.30000000000000004, false, 30000000000000004, -17),
            (5e-324, false, 5, -324),
        ] {
            let d = Decimal::of(v);
            assert_eq!(
                (d.negative, d.digits, d.exp),
                (negative, digits, exp),
                "{v}"
            );
        }
    }

    #[test]
    fn naturals() {
        let mut a = Natural::of(u128::MAX);
        a.add(&Natural::of(1));
        assert_eq!(a, Natural(vec![0, 0, 0, 0, 1]));
        let mut b = Natural::of(7);
        b.times_pow10(20);
        assert_eq!(b, Natural::of(700_000_000_000_000_000_000));
        assert_eq!(b.compare(&a), Ordering::Less);
        assert_eq!(a.compare(&a.clone()), Ordering::Equal);
        let mut z = Natural::of(5);
        z.times(0);
        assert_eq!(z, Natural::default());
    }

    #[test]
    fn a_grade_equal_to_a_grid_value_in_decimal_is_rounded_to_it() {
        // Three bins over [0, 0.3]: 0.1, 0.2, 0.3 in decimal; the double of
        // 0.3 / 3 is below the double of 0.1.
        assert_eq!(uniform_grid(0.0, 0.3, 3).unwrap()[0], 0.09999999999999999);
        let g = UniformGrid::new(0.0, 0.3, 3).unwrap();
        let up = |v: f64| g.round_up(v).unwrap();
        assert_eq!(up(0.0), 0.3 / 3.0);
        assert_eq!(up(0.1), 0.3 / 3.0);
        assert_eq!(up(0.10000000000000002), 0.3 * 2.0 / 3.0);
        assert_eq!(up(0.2), 0.3 * 2.0 / 3.0);
        assert_eq!(up(0.3), 0.3);
        assert_eq!(g.round_up(0.30000000000000004), None);
        // Below the range: the first value.
        assert_eq!(up(-7.0), 0.3 / 3.0);
        // Negative ranges, and a range of one value.
        let g = UniformGrid::new(-4.0, 0.0, 4).unwrap();
        assert_eq!(
            [-4.0, -3.5, -3.0, -0.5, 0.0].map(|v| g.round_up(v).unwrap()),
            [-3.0, -3.0, -3.0, 0.0, 0.0]
        );
        let g = UniformGrid::new(2.5, 2.5, 3).unwrap();
        assert_eq!(g.round_up(1.0), Some(2.5));
        assert_eq!(g.round_up(2.5), Some(2.5));
        assert_eq!(g.round_up(2.6), None);
        // Exponents far apart.
        let g = UniformGrid::new(1e-300, 1e300, 2).unwrap();
        assert_eq!(g.round_up(5e299), Some(1e-300 + (1e300 - 1e-300) / 2.0));
        assert_eq!(g.round_up(5.000000000000001e299), Some(1e300));
        // The double of a grid value that is not a short decimal is a
        // decimal of its own: 10 / 3 as a double is above 10 / 3.
        let grid = uniform_grid(0.0, 10.0, 3).unwrap();
        let g = UniformGrid::new(0.0, 10.0, 3).unwrap();
        assert_eq!(g.round_up(3.333333333333333), Some(grid[0]));
        assert_eq!(g.round_up(grid[0]), Some(grid[1]));
        assert_eq!(g.round_up(grid[2]), Some(grid[2]));
        assert!(UniformGrid::new(1.0, 0.0, 2).is_err());
        assert!(UniformGrid::new(0.0, 1.0, 0).is_err());
    }
}

#[cfg(test)]
#[test]
fn grid_contracts_extreme_finite_endpoints_and_invalid_axes() {
    let hi = f64::MAX;
    assert_eq!(uniform_grid(-hi, hi, 2).unwrap(), [0., hi]);
    assert_eq!(
        uniform_grid(0., hi, 4).unwrap(),
        [hi / 4., hi / 2., (hi / 4.) * 3., hi]
    );
    let p = Presentation::from_parts(
        vec![-hi, 0., hi],
        vec![0., 1.],
        vec![(0, 0), (1, 0), (2, 1)],
        vec![],
        vec![0],
        vec![],
    )
    .unwrap();
    let snapped = p.coarsen_uniform(Some((2, [-hi, hi])), None).unwrap();
    assert_eq!(snapped.xs, [0., hi]);
    assert_eq!(snapped.row_grades, [(0, 0), (0, 0), (1, 1)]);
    for bad in [(Some((0, [0., 1.])), None), (None, Some((1, [2., 1.])))] {
        assert!(
            matches!(p.coarsen_uniform(bad.0,bad.1), Err(Error::InvalidInput(m)) if m.contains("grid:"))
        );
    }
    let short = Some((1, [0., 0.5]));
    for (x, y, axis) in [(short, None, "x"), (None, short, "y")] {
        assert!(
            matches!(p.coarsen_uniform(x,y),Err(Error::InvalidInput(m)) if m.contains(&format!("the {axis} grid ends at 0.5")))
        );
    }
}
