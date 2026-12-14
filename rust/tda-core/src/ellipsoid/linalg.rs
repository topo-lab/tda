//! Dense linear algebra on row-major `dim x dim` blocks (`dim <= 3`).
//! Hand-written on purpose: a linear-algebra crate would change the order
//! of the sums.
//!
//! Each kernel is written once, inlined into a `match` on the dimension
//! ([`by_dim`]), so that the dimensions 2 and 3 get copies with the loop
//! bounds known: unrolled, without bounds checks, the same operations in the
//! same order.

/// Calls `f(dim)` with `dim` a constant in the arms for 2 and 3, so that an
/// `#[inline(always)]` kernel is specialised for each.
#[inline(always)]
pub(crate) fn by_dim<R>(dim: usize, mut f: impl FnMut(usize) -> R) -> R {
    match dim {
        2 => f(2),
        3 => f(3),
        d => f(d),
    }
}

/// Largest ambient dimension.
pub(crate) const MAX_DIM: usize = 3;

/// `out = A x` for a row-major `dim x dim` block, row by row.
pub(crate) fn mat_vec(a: &[f64], x: &[f64], dim: usize, out: &mut [f64]) {
    for i in 0..dim {
        let mut s = 0.0;
        for j in 0..dim {
            s += a[i * dim + j] * x[j];
        }
        out[i] = s;
    }
}

/// `a . b` over the first `dim` entries.
#[inline(always)]
pub(crate) fn dot(a: &[f64], b: &[f64], dim: usize) -> f64 {
    let (a, b) = (&a[..dim], &b[..dim]);
    let mut s = 0.0;
    for i in 0..dim {
        s += a[i] * b[i];
    }
    s
}

/// `x^T A x` for symmetric `A`, row by row.
#[inline(always)]
pub(crate) fn quad_form(a: &[f64], x: &[f64], dim: usize) -> f64 {
    let (a, x) = (&a[..dim * dim], &x[..dim]);
    let mut s = 0.0;
    for i in 0..dim {
        let mut row = 0.0;
        for j in 0..dim {
            row += a[i * dim + j] * x[j];
        }
        s += x[i] * row;
    }
    s
}

/// The lower Cholesky factor `L` of a symmetric positive definite `A`;
/// `false` (with `L` partly written) when a pivot is not positive.
#[inline(always)]
pub(crate) fn cholesky(a: &[f64], dim: usize, l: &mut [f64]) -> bool {
    let (a, l) = (&a[..dim * dim], &mut l[..dim * dim]);
    for v in l.iter_mut() {
        *v = 0.0;
    }
    for i in 0..dim {
        for j in 0..=i {
            let mut s = a[i * dim + j];
            for k in 0..j {
                s -= l[i * dim + k] * l[j * dim + k];
            }
            if i == j {
                if !(s > 0.0) {
                    return false;
                }
                l[i * dim + i] = s.sqrt();
            } else {
                l[i * dim + j] = s / l[j * dim + j];
            }
        }
    }
    true
}

/// Solves `A x = b` from the Cholesky factor `L` of `A`.
#[inline(always)]
pub(crate) fn cholesky_solve(l: &[f64], b: &[f64], dim: usize, x: &mut [f64]) {
    let (l, b, x) = (&l[..dim * dim], &b[..dim], &mut x[..dim]);
    let mut y = [0.0; MAX_DIM];
    for i in 0..dim {
        let mut s = b[i];
        for k in 0..i {
            s -= l[i * dim + k] * y[k];
        }
        y[i] = s / l[i * dim + i];
    }
    for i in (0..dim).rev() {
        let mut s = y[i];
        for k in i + 1..dim {
            s -= l[k * dim + i] * x[k];
        }
        x[i] = s / l[i * dim + i];
    }
}

/// Sorts eigenpairs (values, row-major vector rows) by descending value,
/// then makes the entry of largest magnitude of every vector positive.
fn sort_and_flip(dim: usize, values: &mut [f64], vectors: &mut [f64]) {
    for i in 0..dim {
        let mut best = i;
        for j in i + 1..dim {
            if values[j] > values[best] {
                best = j;
            }
        }
        if best != i {
            values.swap(i, best);
            for d in 0..dim {
                vectors.swap(i * dim + d, best * dim + d);
            }
        }
    }
    for i in 0..dim {
        let mut lead = 0;
        for d in 1..dim {
            if vectors[i * dim + d].abs() > vectors[i * dim + lead].abs() {
                lead = d;
            }
        }
        if vectors[i * dim + lead] < 0.0 {
            for d in 0..dim {
                vectors[i * dim + d] = -vectors[i * dim + d];
            }
        }
    }
}

/// Closed-form symmetric 2x2 eigensolve; `vectors` receives the rows. The
/// `hypot` is the `libm` crate's port of musl.
fn eigen_symmetric_2x2(m: &[f64], values: &mut [f64], vectors: &mut [f64]) {
    let (a, b, c) = (m[0], 0.5 * (m[1] + m[2]), m[3]);
    let mid = 0.5 * (a + c);
    let half_diff = 0.5 * (a - c);
    let disc = libm::hypot(half_diff, b);
    values[0] = mid + disc;
    values[1] = mid - disc;
    let (mut x, mut y);
    if b == 0.0 {
        // Already diagonal: the dominant axis carries the larger entry.
        x = if a >= c { 1.0 } else { 0.0 };
        y = if a >= c { 0.0 } else { 1.0 };
    } else if half_diff >= 0.0 {
        x = half_diff + disc;
        y = b;
    } else {
        x = b;
        y = -half_diff + disc;
    }
    let norm = libm::hypot(x, y);
    x /= norm;
    y /= norm;
    vectors[0] = x;
    vectors[1] = y;
    vectors[2] = -y;
    vectors[3] = x;
    sort_and_flip(2, values, vectors);
}

/// Cyclic-by-row Jacobi (Golub and Van Loan, 4th ed., 8.5.3), at most 32
/// sweeps.
fn eigen_symmetric_jacobi(m: &[f64], dim: usize, values: &mut [f64], vectors: &mut [f64]) {
    let mut a = [0.0; MAX_DIM * MAX_DIM];
    for i in 0..dim {
        for j in 0..dim {
            a[i * dim + j] = 0.5 * (m[i * dim + j] + m[j * dim + i]);
        }
    }
    for i in 0..dim {
        for j in 0..dim {
            vectors[i * dim + j] = if i == j { 1.0 } else { 0.0 };
        }
    }
    for _sweep in 0..32 {
        let mut off = 0.0;
        for p in 0..dim {
            for q in p + 1..dim {
                off += a[p * dim + q] * a[p * dim + q];
            }
        }
        let mut diag = 0.0;
        for p in 0..dim {
            diag += a[p * dim + p] * a[p * dim + p];
        }
        if off <= 1e-32 * (diag + 1e-300) {
            break;
        }
        for p in 0..dim {
            for q in p + 1..dim {
                let apq = a[p * dim + q];
                if apq == 0.0 {
                    continue;
                }
                let theta = 0.5 * (a[q * dim + q] - a[p * dim + p]) / apq;
                let t = (if theta >= 0.0 { 1.0 } else { -1.0 })
                    / (theta.abs() + (theta * theta + 1.0).sqrt());
                let cs = 1.0 / (t * t + 1.0).sqrt();
                let sn = t * cs;
                for k in 0..dim {
                    let (akp, akq) = (a[k * dim + p], a[k * dim + q]);
                    a[k * dim + p] = cs * akp - sn * akq;
                    a[k * dim + q] = sn * akp + cs * akq;
                }
                for k in 0..dim {
                    let (apk, aqk) = (a[p * dim + k], a[q * dim + k]);
                    a[p * dim + k] = cs * apk - sn * aqk;
                    a[q * dim + k] = sn * apk + cs * aqk;
                }
                for k in 0..dim {
                    let (vpk, vqk) = (vectors[p * dim + k], vectors[q * dim + k]);
                    vectors[p * dim + k] = cs * vpk - sn * vqk;
                    vectors[q * dim + k] = sn * vpk + cs * vqk;
                }
            }
        }
    }
    for i in 0..dim {
        values[i] = a[i * dim + i];
    }
    sort_and_flip(dim, values, vectors);
}

/// Eigenvalues descending and the eigenvectors as rows, sign-normalised.
pub(crate) fn eigen_symmetric(a: &[f64], dim: usize, values: &mut [f64], vectors: &mut [f64]) {
    if dim == 2 {
        eigen_symmetric_2x2(a, values, vectors);
    } else {
        eigen_symmetric_jacobi(a, dim, values, vectors);
    }
}

#[cfg(test)]
#[path = "linalg_recorded_tests.rs"]
mod cpp_tests;

#[test]
fn dimension_dispatch_contracts_apply_the_supplied_form() {
    for dim in 1..=3 {
        let x = [2., 3., 4.];
        let mut diagonal = vec![0.; dim * dim];
        for i in 0..dim {
            diagonal[i * dim + i] = (i + 1) as f64;
        }
        let got = by_dim(dim, |d| quad_form(&diagonal, &x[..dim], d));
        assert_eq!(got, [4., 22., 70.][dim - 1]);
    }
}
