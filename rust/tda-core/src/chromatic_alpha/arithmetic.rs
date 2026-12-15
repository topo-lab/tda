//! Polynomial filters over input doubles. Ambiguous signs are evaluated on
//! the common integer grid of the input. No floating point division is
//! involved in a combinatorial predicate.
use crate::geometry::exact_int::Int;

pub(super) trait Number: Clone + Default {
    fn one() -> Self;
    fn plus(&self, b: &Self) -> Self;
    fn minus(&self, b: &Self) -> Self;
    fn times(&self, b: &Self) -> Self;
}

impl Number for Int {
    fn one() -> Self {
        Self::from_u64(1)
    }
    fn plus(&self, b: &Self) -> Self {
        self.add(b)
    }
    fn minus(&self, b: &Self) -> Self {
        self.sub(b)
    }
    fn times(&self, b: &Self) -> Self {
        self.mul(b)
    }
}

#[derive(Clone, Copy, Default)]
pub(super) struct Ball {
    pub v: f64,
    pub err: f64,
}

impl Ball {
    pub fn new(v: f64) -> Self {
        Self { v, err: 0. }
    }
    pub fn sign(self) -> Option<i32> {
        if self.v.abs() > self.err && self.v.is_finite() {
            Some(if self.v > 0. { 1 } else { -1 })
        } else {
            None
        }
    }
    // Each nonnegative error expression below has at most six elementary
    // operations. Inflate for rounding in those operations and underflow.
    fn rounded(v: f64, propagated: f64) -> Self {
        Self {
            v,
            err: (propagated + v.abs() * f64::EPSILON) * (1. + 8. * f64::EPSILON)
                + 8. * f64::from_bits(1),
        }
    }
}

impl Number for Ball {
    fn one() -> Self {
        Self::new(1.)
    }
    fn plus(&self, b: &Self) -> Self {
        Self::rounded(self.v + b.v, self.err + b.err)
    }
    fn minus(&self, b: &Self) -> Self {
        Self::rounded(self.v - b.v, self.err + b.err)
    }
    fn times(&self, b: &Self) -> Self {
        Self::rounded(
            self.v * b.v,
            self.v.abs() * b.err + b.v.abs() * self.err + self.err * b.err,
        )
    }
}

pub(super) type Vector<N> = [N; 3];

pub(super) fn diff<N: Number>(a: &Vector<N>, b: &Vector<N>) -> Vector<N> {
    std::array::from_fn(|i| a[i].minus(&b[i]))
}
pub(super) fn dot<N: Number>(a: &Vector<N>, b: &Vector<N>) -> N {
    a[0].times(&b[0])
        .plus(&a[1].times(&b[1]))
        .plus(&a[2].times(&b[2]))
}
pub(super) fn cross<N: Number>(a: &Vector<N>, b: &Vector<N>) -> Vector<N> {
    std::array::from_fn(|i| {
        let j = (i + 1) % 3;
        let k = (i + 2) % 3;
        a[j].times(&b[k]).minus(&a[k].times(&b[j]))
    })
}

/// Oriented volume in the selected coordinate minor.
pub(super) fn det<N: Number>(rows: &[Vector<N>], axes: &[usize]) -> N {
    match axes {
        [] => N::one(),
        &[x] => rows[0][x].clone(),
        &[x, y] => rows[0][x]
            .times(&rows[1][y])
            .minus(&rows[0][y].times(&rows[1][x])),
        _ => {
            assert_eq!(axes, &[0, 1, 2]);
            dot(&rows[0], &cross(&rows[1], &rows[2]))
        }
    }
}
