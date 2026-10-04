//! Dense linear algebra over GF(p).
//!
//! Used by the representation-theoretic side of the crate — explicit
//! representations of CL(n), tours, Hom spaces — where every matrix is small.
//! The zigzag engine does not use this module; it has its own sparse reducer.

use crate::field::Field;

/// A dense `rows × cols` matrix over GF(p), row-major, entries reduced.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Mat {
    rows: usize,
    cols: usize,
    data: Vec<u32>,
}

impl Mat {
    pub fn zeros(rows: usize, cols: usize) -> Self {
        Mat {
            rows,
            cols,
            data: vec![0; rows * cols],
        }
    }

    pub fn identity(n: usize) -> Self {
        let mut m = Mat::zeros(n, n);
        for i in 0..n {
            m.data[i * n + i] = 1;
        }
        m
    }

    /// Build from row-major data already reduced into the field.
    pub fn from_data(rows: usize, cols: usize, data: Vec<u32>) -> Self {
        assert_eq!(data.len(), rows * cols, "Mat::from_data: wrong length");
        Mat { rows, cols, data }
    }

    /// Build from small integers, reducing them into the field.
    pub fn from_i64(field: Field, rows: usize, cols: usize, data: &[i64]) -> Self {
        assert_eq!(data.len(), rows * cols, "Mat::from_i64: wrong length");
        Mat {
            rows,
            cols,
            data: data.iter().map(|&x| field.from_i64(x)).collect(),
        }
    }

    #[inline]
    pub fn rows(&self) -> usize {
        self.rows
    }

    #[inline]
    pub fn cols(&self) -> usize {
        self.cols
    }

    #[inline]
    pub fn get(&self, i: usize, j: usize) -> u32 {
        self.data[i * self.cols + j]
    }

    #[inline]
    pub fn set(&mut self, i: usize, j: usize, v: u32) {
        self.data[i * self.cols + j] = v;
    }

    pub fn data(&self) -> &[u32] {
        &self.data
    }

    pub fn is_zero(&self) -> bool {
        self.data.iter().all(|&x| x == 0)
    }

    /// `self · other`.
    pub fn mul(&self, field: Field, other: &Mat) -> Mat {
        assert_eq!(
            self.cols, other.rows,
            "mul: {}x{} by {}x{}",
            self.rows, self.cols, other.rows, other.cols
        );
        let p = field.p() as u64;
        let mut out = vec![0u64; self.rows * other.cols];
        for i in 0..self.rows {
            for k in 0..self.cols {
                let a = self.data[i * self.cols + k] as u64;
                if a == 0 {
                    continue;
                }
                let row = &other.data[k * other.cols..(k + 1) * other.cols];
                let acc = &mut out[i * other.cols..(i + 1) * other.cols];
                for (o, &b) in acc.iter_mut().zip(row) {
                    *o = (*o + a * b as u64) % p;
                }
            }
        }
        Mat {
            rows: self.rows,
            cols: other.cols,
            data: out.into_iter().map(|x| x as u32).collect(),
        }
    }

    pub fn transpose(&self) -> Mat {
        let mut t = Mat::zeros(self.cols, self.rows);
        for i in 0..self.rows {
            for j in 0..self.cols {
                t.data[j * self.rows + i] = self.data[i * self.cols + j];
            }
        }
        t
    }

    /// `[self | other]`.
    pub fn hcat(&self, other: &Mat) -> Mat {
        assert_eq!(
            self.rows, other.rows,
            "hcat: {} vs {} rows",
            self.rows, other.rows
        );
        let cols = self.cols + other.cols;
        let mut m = Mat::zeros(self.rows, cols);
        for i in 0..self.rows {
            m.data[i * cols..i * cols + self.cols]
                .copy_from_slice(&self.data[i * self.cols..(i + 1) * self.cols]);
            m.data[i * cols + self.cols..(i + 1) * cols]
                .copy_from_slice(&other.data[i * other.cols..(i + 1) * other.cols]);
        }
        m
    }

    /// `[self ; other]` (stacked).
    pub fn vcat(&self, other: &Mat) -> Mat {
        assert_eq!(
            self.cols, other.cols,
            "vcat: {} vs {} cols",
            self.cols, other.cols
        );
        let mut data = self.data.clone();
        data.extend_from_slice(&other.data);
        Mat {
            rows: self.rows + other.rows,
            cols: self.cols,
            data,
        }
    }

    /// Write `block` into `self` at `(r0, c0)`, multiplied by `scale`.
    pub fn place(&mut self, field: Field, block: &Mat, r0: usize, c0: usize, scale: u32) {
        for i in 0..block.rows {
            for j in 0..block.cols {
                let v = field.mul(block.get(i, j), scale);
                self.set(r0 + i, c0 + j, v);
            }
        }
    }

    /// The columns `cols` of `self`, in that order.
    pub fn select_cols(&self, cols: &[usize]) -> Mat {
        let mut m = Mat::zeros(self.rows, cols.len());
        for i in 0..self.rows {
            for (k, &j) in cols.iter().enumerate() {
                m.data[i * cols.len() + k] = self.data[i * self.cols + j];
            }
        }
        m
    }

    /// Reduced row echelon form of a copy; returns it with its pivot columns.
    pub fn rref(&self, field: Field) -> (Mat, Vec<usize>) {
        let mut m = self.clone();
        let mut pivots = Vec::new();
        let (rows, cols) = (m.rows, m.cols);
        let mut row = 0;
        for col in 0..cols {
            if row == rows {
                break;
            }
            let Some(piv) = (row..rows).find(|&i| m.data[i * cols + col] != 0) else {
                continue;
            };
            if piv != row {
                for j in 0..cols {
                    m.data.swap(piv * cols + j, row * cols + j);
                }
            }
            let inv = field.inv(m.data[row * cols + col]);
            for j in col..cols {
                m.data[row * cols + j] = field.mul(m.data[row * cols + j], inv);
            }
            for i in 0..rows {
                if i == row {
                    continue;
                }
                let f = m.data[i * cols + col];
                if f == 0 {
                    continue;
                }
                for j in col..cols {
                    let v = field.mul(f, m.data[row * cols + j]);
                    m.data[i * cols + j] = field.sub(m.data[i * cols + j], v);
                }
            }
            pivots.push(col);
            row += 1;
        }
        (m, pivots)
    }

    pub fn rank(&self, field: Field) -> usize {
        if self.rows == 0 || self.cols == 0 {
            return 0;
        }
        self.rref(field).1.len()
    }

    /// A basis of `{x : self · x = 0}` as the columns of a `cols × k` matrix.
    pub fn nullspace(&self, field: Field) -> Mat {
        let n = self.cols;
        let (r, pivots) = self.rref(field);
        let mut is_pivot = vec![false; n];
        for &c in &pivots {
            is_pivot[c] = true;
        }
        let free: Vec<usize> = (0..n).filter(|&j| !is_pivot[j]).collect();
        let mut k = Mat::zeros(n, free.len());
        for (t, &f) in free.iter().enumerate() {
            k.set(f, t, 1);
            for (row, &pc) in pivots.iter().enumerate() {
                k.set(pc, t, field.neg(r.get(row, f)));
            }
        }
        k
    }

    /// A solution `X` of `self · X = b`, or `None` when the system is
    /// inconsistent. `b` may have several columns.
    pub fn solve(&self, field: Field, b: &Mat) -> Option<Mat> {
        assert_eq!(self.rows, b.rows, "solve: {} vs {} rows", self.rows, b.rows);
        let aug = self.hcat(b);
        let (r, pivots) = aug.rref(field);
        if pivots.iter().any(|&c| c >= self.cols) {
            return None;
        }
        let mut x = Mat::zeros(self.cols, b.cols);
        for (row, &pc) in pivots.iter().enumerate() {
            for j in 0..b.cols {
                x.set(pc, j, r.get(row, self.cols + j));
            }
        }
        Some(x)
    }

    /// The inverse of a square matrix, or `None` when it is singular.
    pub fn inverse(&self, field: Field) -> Option<Mat> {
        assert_eq!(self.rows, self.cols, "inverse of a non-square matrix");
        if self.rank(field) != self.rows {
            return None;
        }
        self.solve(field, &Mat::identity(self.rows))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rank_nullspace_solve() {
        let f = Field::new(7).unwrap();
        let a = Mat::from_i64(f, 3, 4, &[1, 2, 3, 4, 2, 4, 6, 8, 0, 1, 1, 0]);
        assert_eq!(a.rank(f), 2);
        let k = a.nullspace(f);
        assert_eq!(k.cols(), 2);
        assert!(a.mul(f, &k).is_zero());
        let x = Mat::from_i64(f, 4, 1, &[1, 0, 2, 5]);
        let b = a.mul(f, &x);
        let y = a.solve(f, &b).unwrap();
        assert_eq!(a.mul(f, &y), b);
        let bad = Mat::from_i64(f, 3, 1, &[1, 0, 0]);
        assert!(a.solve(f, &bad).is_none());
    }

    #[test]
    fn inverse_over_gf2() {
        let f = Field::gf2();
        let a = Mat::from_i64(f, 3, 3, &[1, 1, 0, 0, 1, 1, 0, 0, 1]);
        let inv = a.inverse(f).unwrap();
        assert_eq!(a.mul(f, &inv), Mat::identity(3));
        let s = Mat::from_i64(f, 2, 2, &[1, 1, 1, 1]);
        assert!(s.inverse(f).is_none());
    }

    #[test]
    fn empty_shapes() {
        let f = Field::new(3).unwrap();
        let a = Mat::zeros(0, 3);
        assert_eq!(a.rank(f), 0);
        assert_eq!(a.nullspace(f).cols(), 3);
        let b = Mat::zeros(2, 0);
        assert_eq!(b.rank(f), 0);
        assert_eq!(b.nullspace(f).cols(), 0);
        let c = Mat::zeros(0, 0).mul(f, &Mat::zeros(0, 5));
        assert_eq!((c.rows(), c.cols()), (0, 5));
    }
}
