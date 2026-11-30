//! Coarsening a presented module onto a grid, as RIVET does to keep its
//! augmented arrangement small (Lesnick and Wright, arXiv:1512.00180,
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

use super::{minimal_presentation, Firep, GradedMatrix, Presentation};
use crate::Error;

/// RIVET's grid of `bins` values over `[lo, hi]`: `lo + k (hi - lo) / bins`
/// for `k = 1 ..= bins`, the last exactly `hi` (`lo` itself is rounded up
/// to the first value). `lo <= hi`, both finite, and `bins >= 1`.
pub fn uniform_grid(lo: f64, hi: f64, bins: usize) -> Result<Vec<f64>, Error> {
    if !(lo.is_finite() && hi.is_finite() && lo <= hi) || bins == 0 {
        return Err(Error::InvalidInput(format!(
            "grid: need finite lo <= hi and at least one bin, got [{lo}, {hi}] and {bins} bins"
        )));
    }
    let mut grid: Vec<f64> = (1..=bins)
        .map(|k| lo + (hi - lo) * (k as f64) / (bins as f64))
        .collect();
    grid[bins - 1] = hi;
    grid.dedup();
    Ok(grid)
}

/// The least value of `grid` at least `v`, if any.
fn round_up(grid: &[f64], v: f64) -> Option<f64> {
    grid.get(grid.partition_point(|&g| g < v)).copied()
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
        let xs = snap(&self.xs, x_grid);
        let ys = snap(&self.ys, y_grid);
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

    /// [`Presentation::coarsen`] onto RIVET's grids: `xbins` bins over
    /// `x_range` (default: the range of the grades' first coordinates) and
    /// `ybins` over `y_range` (see [`uniform_grid`]). As in RIVET, an axis is
    /// left as it is when its number of bins is 0 or it has at most that
    /// many distinct grades (here, the presentation's).
    pub fn coarsen_bins(
        &self,
        xbins: usize,
        ybins: usize,
        x_range: Option<[f64; 2]>,
        y_range: Option<[f64; 2]>,
    ) -> Result<Presentation, Error> {
        let grid = |axis: &[f64], bins: usize, range: Option<[f64; 2]>| {
            if bins == 0 || axis.len() <= bins {
                return Ok(Vec::new());
            }
            let [lo, hi] = range.unwrap_or([axis[0], axis[axis.len() - 1]]);
            uniform_grid(lo, hi, bins)
        };
        self.coarsen(
            &grid(&self.xs, xbins, x_range)?,
            &grid(&self.ys, ybins, y_range)?,
        )
    }
}
