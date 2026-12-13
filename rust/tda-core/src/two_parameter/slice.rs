//! The fibered barcode: the barcode of a presented module along a line.
//!
//! A line of non-negative slope is a totally ordered subset of the plane, so
//! the module restricted to it is a one-parameter persistence module. Its
//! presentation is the module's with every grade `g` replaced by the first
//! point of the line that is `>= g` (the push of `g`; Lesnick and Wright,
//! [32](https://topolab.ai/tda/docs/references/#lesnick-and-wright-2015), section 3.2), and its barcode is the reduction of that
//! matrix with the relations in the order of the line and the generators
//! eldest first.

use super::bit_tree::BitTree;
use super::grid::NONE;
use super::Presentation;
use crate::Error;

/// A line `point + t * direction`, `t` real, the direction a unit vector
/// with non-negative coordinates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Line {
    point: [f64; 2],
    direction: [f64; 2],
}

impl Line {
    /// The line through `point` along `direction`, which must be finite,
    /// with non-negative coordinates not both zero; it is normalised.
    pub fn new(point: [f64; 2], direction: [f64; 2]) -> Result<Line, Error> {
        let ok = point.iter().chain(&direction).all(|v| v.is_finite())
            && direction[0] >= 0.0
            && direction[1] >= 0.0
            && (direction[0] > 0.0 || direction[1] > 0.0);
        if !ok {
            return Err(Error::InvalidInput(
                "line: the point must be finite and the direction finite, non-negative and not \
                 zero"
                    .into(),
            ));
        }
        let norm = musl_math::hypot(direction[0], direction[1]);
        Ok(Line {
            point,
            direction: [direction[0] / norm, direction[1] / norm],
        })
    }

    /// The line through `point` at `degrees` from the first axis, between 0
    /// (horizontal) and 90 (vertical).
    pub fn from_angle(point: [f64; 2], degrees: f64) -> Result<Line, Error> {
        if !(0.0..=90.0).contains(&degrees) {
            return Err(Error::InvalidInput(format!(
                "line: the angle must be between 0 and 90 degrees, got {degrees}"
            )));
        }
        let direction = if degrees == 0.0 {
            [1.0, 0.0]
        } else if degrees == 90.0 {
            [0.0, 1.0]
        } else if degrees == 45.0 {
            // The same number twice, which cos and sin of the rounded
            // angle are not: the pushes of (a, b) and (b, a) then agree.
            [1.0, 1.0]
        } else {
            let r = degrees.to_radians();
            [libm::cos(r), libm::sin(r)]
        };
        Line::new(point, direction)
    }

    /// The point of the line the parameters are measured from.
    pub fn point(&self) -> [f64; 2] {
        self.point
    }

    /// The unit direction.
    pub fn direction(&self) -> [f64; 2] {
        self.direction
    }

    /// The point at parameter `t`.
    pub fn at(&self, t: f64) -> [f64; 2] {
        [
            self.point[0] + t * self.direction[0],
            self.point[1] + t * self.direction[1],
        ]
    }

    /// The parameter of the first point of the line that is `>= grade` in
    /// both coordinates; `+inf` when no point is (a horizontal or vertical
    /// line that stays below or left of the grade).
    pub fn push(&self, grade: [f64; 2]) -> f64 {
        let along = |g: f64, p: f64, d: f64| {
            if d > 0.0 {
                (g - p) / d
            } else if g <= p {
                f64::NEG_INFINITY
            } else {
                f64::INFINITY
            }
        };
        let tx = along(grade[0], self.point[0], self.direction[0]);
        let ty = along(grade[1], self.point[1], self.direction[1]);
        tx.max(ty)
    }
}

impl Presentation {
    /// The barcode of the module along `line`: intervals `[birth, death)` in
    /// the line's parameter ([`Line::at`] gives the points), `death = +inf`
    /// for a class that is never destroyed; intervals of length zero are left out.
    /// Sorted by birth, then death. The pushes are computed in double
    /// precision: when the line passes through a point `(x of one grade, y
    /// of another)`, the two pushes are equal on paper and can differ by a
    /// rounding error here, which shows as an interval of that length.
    pub fn slice(&self, line: &Line) -> Vec<[f64; 2]> {
        let rows = self.row_grades.len();
        let birth: Vec<f64> = self
            .row_grades
            .iter()
            .map(|&g| line.push([self.xs[g.0 as usize], self.ys[g.1 as usize]]))
            .collect();
        // Generators eldest first: the pivot of a relation is its youngest.
        let mut by_birth: Vec<u32> = (0..rows as u32).collect();
        by_birth.sort_unstable_by(|&a, &b| {
            birth[a as usize]
                .total_cmp(&birth[b as usize])
                .then(a.cmp(&b))
        });
        let mut rank = vec![0u32; rows];
        for (k, &r) in by_birth.iter().enumerate() {
            rank[r as usize] = k as u32;
        }
        let mut cols: Vec<(f64, u32)> = self
            .col_grades
            .iter()
            .enumerate()
            .map(|(j, &g)| {
                (
                    line.push([self.xs[g.0 as usize], self.ys[g.1 as usize]]),
                    j as u32,
                )
            })
            .filter(|c| c.0 < f64::INFINITY)
            .collect();
        cols.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));

        let mut bars: Vec<[f64; 2]> = Vec::new();
        let mut pivots = vec![NONE; rows];
        let mut reduced: Vec<Vec<u32>> = Vec::with_capacity(cols.len());
        let mut acc = BitTree::new(rows);
        for &(death, j) in &cols {
            for &r in self.relation(j as usize) {
                acc.toggle(rank[r as usize]);
            }
            while let Some(p) = acc.max() {
                let k = pivots[p as usize];
                if k != NONE {
                    acc.add(&reduced[k as usize]);
                    continue;
                }
                pivots[p as usize] = reduced.len() as u32;
                let b = birth[by_birth[p as usize] as usize];
                if death > b {
                    bars.push([b, death]);
                }
                break;
            }
            let mut stored = Vec::new();
            acc.drain_into(&mut stored);
            reduced.push(stored);
        }
        for (k, &r) in by_birth.iter().enumerate() {
            let b = birth[r as usize];
            if pivots[k] == NONE && b < f64::INFINITY {
                bars.push([b, f64::INFINITY]);
            }
        }
        bars.sort_unstable_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
        bars
    }
}
