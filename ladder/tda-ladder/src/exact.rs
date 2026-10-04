//! Exact solution of a square integer linear system.
//!
//! The CL(4) decomposition solves `A d = r` where `A` is the 76 × 76 integer
//! course-rank matrix of the indecomposables and `r` the course ranks of the
//! data. The solution must be an integer vector; anything else is a bug and is
//! refused. Rather than carrying rationals, the system is solved modulo a
//! 61-bit prime, lifted to the symmetric range, and the lift is checked
//! against the original system in exact `i128` arithmetic. That check is a
//! proof: if `A` is invertible over Q and the integer vector `d` satisfies
//! `A d = r` over Z, then `d` is the unique rational solution. If the rational
//! solution is not integral, no integer vector passes the check.

/// The Mersenne prime 2^61 − 1.
const P61: u64 = (1u64 << 61) - 1;
/// Primes tried in turn, in case `A` is singular modulo the first: 2^61 − 1,
/// 2^62 − 57 and 2^60 − 93 (each checked prime by Miller–Rabin).
const PRIMES: [u64; 3] = [P61, 4_611_686_018_427_387_847, 1_152_921_504_606_846_883];

fn mulmod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

fn powmod(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = mulmod(r, a, p);
        }
        a = mulmod(a, a, p);
        e >>= 1;
    }
    r
}

fn to_mod(x: i64, p: u64) -> u64 {
    (x as i128).rem_euclid(p as i128) as u64
}

/// Why an exact solve failed.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SolveError {
    /// `A` is singular (modulo every prime tried; for the matrices used here
    /// this means singular over Q).
    Singular,
    /// The unique rational solution is not an integer vector.
    NotIntegral,
}

/// Gaussian elimination modulo `p`; `None` if singular mod `p`.
fn solve_mod(a: &[Vec<i64>], b: &[i64], p: u64) -> Option<Vec<u64>> {
    let n = a.len();
    let mut m: Vec<Vec<u64>> = a
        .iter()
        .zip(b)
        .map(|(row, &bi)| {
            let mut r: Vec<u64> = row.iter().map(|&x| to_mod(x, p)).collect();
            r.push(to_mod(bi, p));
            r
        })
        .collect();
    for col in 0..n {
        let piv = (col..n).find(|&i| m[i][col] != 0)?;
        m.swap(col, piv);
        let inv = powmod(m[col][col], p - 2, p);
        for x in m[col][col..].iter_mut() {
            *x = mulmod(*x, inv, p);
        }
        let pivot = m[col].clone();
        for (i, row) in m.iter_mut().enumerate() {
            if i == col || row[col] == 0 {
                continue;
            }
            let f = row[col];
            for (x, &y) in row[col..].iter_mut().zip(&pivot[col..]) {
                *x = (*x + p - mulmod(f, y, p)) % p;
            }
        }
    }
    Some(m.iter().map(|row| row[n]).collect())
}

/// The integer solution of `A x = b` for a square integer `A` invertible over
/// Q, or why there is none.
pub fn solve_integer_system(a: &[Vec<i64>], b: &[i64]) -> Result<Vec<i64>, SolveError> {
    let n = a.len();
    assert!(
        a.iter().all(|r| r.len() == n),
        "solve_integer_system: A is not square"
    );
    assert_eq!(b.len(), n, "solve_integer_system: b has the wrong length");
    for &p in &PRIMES {
        let Some(xm) = solve_mod(a, b, p) else {
            continue;
        };
        let half = p / 2;
        let x: Vec<i128> = xm
            .iter()
            .map(|&v| {
                if v > half {
                    v as i128 - p as i128
                } else {
                    v as i128
                }
            })
            .collect();
        let exact = a.iter().zip(b).all(|(row, &bi)| {
            let s: i128 = row.iter().zip(&x).map(|(&aij, &xj)| aij as i128 * xj).sum();
            s == bi as i128
        });
        if !exact
            || x.iter()
                .any(|&v| v > i64::MAX as i128 || v < i64::MIN as i128)
        {
            return Err(SolveError::NotIntegral);
        }
        return Ok(x.into_iter().map(|v| v as i64).collect());
    }
    Err(SolveError::Singular)
}

/// `det A mod 2^61−1` — non-zero certifies that `A` is invertible over Q.
pub fn det_mod_p61(a: &[Vec<i64>]) -> u64 {
    let n = a.len();
    let p = P61;
    let mut m: Vec<Vec<u64>> = a
        .iter()
        .map(|r| r.iter().map(|&x| to_mod(x, p)).collect())
        .collect();
    let mut det = 1u64;
    for col in 0..n {
        let Some(piv) = (col..n).find(|&i| m[i][col] != 0) else {
            return 0;
        };
        if piv != col {
            m.swap(col, piv);
            det = (p - det) % p;
        }
        det = mulmod(det, m[col][col], p);
        let inv = powmod(m[col][col], p - 2, p);
        let pivot = m[col].clone();
        for row in m.iter_mut().skip(col + 1) {
            if row[col] == 0 {
                continue;
            }
            let f = mulmod(row[col], inv, p);
            for (x, &y) in row[col..].iter_mut().zip(&pivot[col..]) {
                *x = (*x + p - mulmod(f, y, p)) % p;
            }
        }
    }
    det
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn integral_solution() {
        let a = vec![vec![2, 1], vec![1, 1]];
        assert_eq!(solve_integer_system(&a, &[5, 3]), Ok(vec![2, 1]));
        assert_eq!(solve_integer_system(&a, &[-1, -2]), Ok(vec![1, -3]));
    }

    #[test]
    fn non_integral_is_refused() {
        let a = vec![vec![2, 0], vec![0, 1]];
        assert_eq!(
            solve_integer_system(&a, &[1, 1]),
            Err(SolveError::NotIntegral)
        );
    }

    #[test]
    fn singular_is_refused() {
        let a = vec![vec![1, 2], vec![2, 4]];
        assert_eq!(solve_integer_system(&a, &[1, 2]), Err(SolveError::Singular));
        assert_eq!(det_mod_p61(&a), 0);
        assert_eq!(det_mod_p61(&[vec![2, 1], vec![1, 1]]), 1);
    }
}
