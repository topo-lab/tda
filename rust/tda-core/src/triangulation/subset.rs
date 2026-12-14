//! Exact lifted subset sites. Instead of dividing by j, use
//! (sum p, j sum |p|^2): a positive affine scaling of the lifted mosaic.
//! The k-fold range check puts input bits within 177 binary places; sums
//! involve fewer than 2^32 terms. Degree-five expansion products therefore
//! neither underflow (lowest bit >= -885) nor overflow (< 2^180).
use super::expansion::Expansion as E;

#[derive(Clone, Copy)]
struct Ball {
    v: f64,
    e: f64,
}
trait Ring: Clone {
    fn add(&self, b: &Self) -> Self;
    fn sub(&self, b: &Self) -> Self;
    fn mul(&self, b: &Self) -> Self;
}
impl Ring for f64 {
    fn add(&self, b: &Self) -> Self {
        *self + *b
    }
    fn sub(&self, b: &Self) -> Self {
        *self - *b
    }
    fn mul(&self, b: &Self) -> Self {
        *self * *b
    }
}
impl Ring for E {
    fn add(&self, b: &Self) -> Self {
        self.add(b)
    }
    fn sub(&self, b: &Self) -> Self {
        self.sub(b)
    }
    fn mul(&self, b: &Self) -> Self {
        self.mul(b)
    }
}
fn det3<T: Ring>(a: &[[T; 3]; 3]) -> T {
    a[0][0]
        .mul(&a[1][1].mul(&a[2][2]).sub(&a[1][2].mul(&a[2][1])))
        .sub(&a[0][1].mul(&a[1][0].mul(&a[2][2]).sub(&a[1][2].mul(&a[2][0]))))
        .add(&a[0][2].mul(&a[1][0].mul(&a[2][1]).sub(&a[1][1].mul(&a[2][0]))))
}
fn det4<T: Ring>(a: &[[T; 4]; 4]) -> T {
    let term = |c: usize| {
        let cols: [usize; 3] = std::array::from_fn(|i| if i < c { i } else { i + 1 });
        a[0][c].mul(&det3(&std::array::from_fn(|i| {
            std::array::from_fn(|j| a[i + 1][cols[j]].clone())
        })))
    };
    term(0).sub(&term(1)).add(&term(2)).sub(&term(3))
}
pub(crate) struct SubsetSites {
    sets: Vec<Vec<i32>>,
    rows: Vec<[E; 4]>,
    balls: Vec<[Ball; 4]>,
}
impl SubsetSites {
    pub(crate) fn new(pts: &[f64], sets: &[&[i32]], j: usize) -> Self {
        let rows: Vec<[E; 4]> = memory_phase::capacity_collect!(sets.iter().map(|v| {
            let mut r = std::array::from_fn(|_| E::zero());
            for &a in v.iter() {
                for d in 0..3 {
                    let x = pts[3 * a as usize + d];
                    r[d] = r[d].add(&E::from_f64(x));
                    r[3] = r[3].add(&E::product(x, x));
                }
            }
            r[3] = r[3].scale(j as f64);
            r
        }));
        let mut out = Self::from_rows(rows);
        out.sets = memory_phase::capacity_collect!(sets.iter().map(|v| v.to_vec()));
        out
    }
    fn from_rows(mut rows: Vec<[E; 4]>) -> Self {
        for r in &mut rows {
            for e in r {
                let mut out = memory_phase::capacity_repeat!(
                    0.0,
                    e.components().len(),
                    (e.components().len()) as u64
                );
                let n = super::expansion::fixed::compress(e.components(), &mut out);
                *e = out[..n]
                    .iter()
                    .fold(E::zero(), |acc, &x| acc.add(&E::from_f64(x)));
            }
        }
        let balls = memory_phase::capacity_collect!(rows.iter().map(|r| {
            std::array::from_fn(|d| {
                let v = r[d].estimate();
                let abs: f64 = r[d].components().iter().map(|x| x.abs()).sum();
                Ball {
                    v,
                    e: abs * (r[d].components().len() as f64 + 1.0) * f64::EPSILON * 2.0,
                }
            })
        }));
        Self {
            rows,
            balls,
            sets: Vec::new(),
        }
    }
    pub(crate) fn reordered(&self, order: &[u32]) -> Self {
        Self {
            rows: memory_phase::capacity_collect!(order
                .iter()
                .map(|&i| self.rows[i as usize].clone())),
            balls: memory_phase::capacity_collect!(order.iter().map(|&i| self.balls[i as usize])),
            sets: memory_phase::capacity_collect!(order
                .iter()
                .map(|&i| self.sets[i as usize].clone())),
        }
    }
    pub(crate) fn points(&self) -> Vec<[f64; 3]> {
        memory_phase::capacity_collect!(self.balls.iter().map(|r| [r[0].v, r[1].v, r[2].v]))
    }
    pub(crate) fn equal(&self, a: u32, b: u32) -> bool {
        (0..3).all(|d| {
            self.rows[a as usize][d]
                .sub(&self.rows[b as usize][d])
                .sign()
                == 0
        })
    }
    pub(crate) fn collinear(&self, ids: [u32; 3]) -> bool {
        let a: [E; 3] = std::array::from_fn(|d| {
            self.rows[ids[1] as usize][d].sub(&self.rows[ids[0] as usize][d])
        });
        let b: [E; 3] = std::array::from_fn(|d| {
            self.rows[ids[2] as usize][d].sub(&self.rows[ids[0] as usize][d])
        });
        [(0, 1), (0, 2), (1, 2)]
            .iter()
            .all(|&(i, j)| a[i].mul(&b[j]).sub(&a[j].mul(&b[i])).sign() == 0)
    }
    // A dependence between subset incidence rows is an exact polynomial
    // identity for both coordinates and heights, for every input cloud.
    // It occurs frequently on higher-generation cells (parallelograms).
    fn dependent<const N: usize>(&self, ids: [u32; N]) -> bool {
        let mut cursor = [0usize; N];
        // At most four elimination columns, with original entries in
        // {-1,0,1}: even unreduced intermediate magnitudes stay below
        // 2^16 (successive bounds 1,2,8,128), safely within i64.
        let mut basis = [[0i64; 4]; 4];
        let mut rank = 0;
        loop {
            let next = (0..N)
                .filter_map(|i| self.sets[ids[i] as usize].get(cursor[i]).copied())
                .min();
            let Some(next) = next else { break };
            let has: [bool; N] = std::array::from_fn(|i| {
                if self.sets[ids[i] as usize].get(cursor[i]) == Some(&next) {
                    cursor[i] += 1;
                    true
                } else {
                    false
                }
            });
            let mut v = [0i64; 4];
            for i in 0..N - 1 {
                v[i] = i64::from(has[i + 1]) - i64::from(has[0]);
            }
            for i in 0..N - 1 {
                if v[i] == 0 {
                    continue;
                }
                if basis[i][i] == 0 {
                    basis[i] = v;
                    rank += 1;
                    break;
                }
                let (a, b) = (basis[i][i], v[i]);
                for d in i..N - 1 {
                    v[d] = v[d] * a - basis[i][d] * b;
                }
            }
            if rank == N - 1 {
                return false;
            }
        }
        true
    }
    pub(crate) fn orient(&self, ids: [u32; 4]) -> i32 {
        let a: [[f64; 3]; 3] = std::array::from_fn(|i| {
            std::array::from_fn(|d| {
                self.balls[ids[i + 1] as usize][d].v - self.balls[ids[0] as usize][d].v
            })
        });
        let m = a.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs()));
        let e = ids
            .iter()
            .flat_map(|&i| &self.balls[i as usize][..3])
            .fold(0.0f64, |m, b| m.max(b.e))
            * 2.0;
        let bound = (18.0 * e * (m + e) * (m + e) + 64.0 * f64::EPSILON * m * m * m)
            * (1.0 + 64.0 * f64::EPSILON);
        let v = det3(&a);
        if v.abs() > bound && v.abs() > 1e-200 {
            return if v > 0.0 { 1 } else { -1 };
        }
        if self.dependent(ids) {
            return 0;
        }
        det3(&std::array::from_fn(|i| {
            std::array::from_fn(|d| {
                self.rows[ids[i + 1] as usize][d].sub(&self.rows[ids[0] as usize][d])
            })
        }))
        .sign()
    }
    pub(crate) fn side(&self, ids: [u32; 5]) -> i32 {
        // det of (x,y,z,h) differences is negative below a positively
        // oriented tetrahedron, as is side4h.
        let a: [[f64; 4]; 4] = std::array::from_fn(|i| {
            std::array::from_fn(|d| {
                self.balls[ids[i + 1] as usize][d].v - self.balls[ids[0] as usize][d].v
            })
        });
        let x = a
            .iter()
            .flat_map(|r| &r[..3])
            .fold(0.0f64, |m, v| m.max(v.abs()));
        let h = a.iter().fold(0.0f64, |m, r| m.max(r[3].abs()));
        let ex = ids
            .iter()
            .flat_map(|&i| &self.balls[i as usize][..3])
            .fold(0.0f64, |m, b| m.max(b.e))
            * 2.0;
        let eh = ids
            .iter()
            .fold(0.0f64, |m, &i| m.max(self.balls[i as usize][3].e))
            * 2.0;
        // Multilinearity: 24 monomials, three coordinate factors and
        // one height. Telescope the perturbation of each product. The
        // 512 eps term also bounds rounding of the differences and det.
        let t = x + ex;
        let bound = (24.0 * (3.0 * ex * t * t * (h + eh) + t * t * t * eh)
            + 512.0 * f64::EPSILON * x * x * x * h)
            * (1.0 + 64.0 * f64::EPSILON);
        let v = det4(&a);
        if v.abs() > bound && v.abs() > 1e-200 {
            return if v > 0.0 { 1 } else { -1 };
        }
        let s = if self.dependent(ids) {
            0
        } else {
            let m = std::array::from_fn(|i| {
                std::array::from_fn(|d| {
                    self.rows[ids[i + 1] as usize][d].sub(&self.rows[ids[0] as usize][d])
                })
            });
            det4(&m).sign()
        };
        if s != 0 {
            return s;
        }
        self.height_tie(ids)
            .expect("nonflat tetrahedron has a nonzero height cofactor")
    }

    fn height_tie(&self, ids: [u32; 5]) -> Option<i32> {
        let mut priority = [0, 1, 2, 3, 4];
        priority.sort_by_key(|&i| ids[i]);
        for i in priority {
            let other: Vec<_> =
                memory_phase::capacity_collect!((0..5).filter(|&v| v != i).map(|v| ids[v]));
            let o = self.orient(other.try_into().unwrap());
            if o != 0 {
                return Some(if i % 2 == 0 { -o } else { o });
            }
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_bigint::BigInt;
    use num_traits::{Signed, Zero};
    #[test]
    fn planar_height_contracts_have_no_nonzero_cofactor() {
        let pts = [0., 0., 0., 1., 0., 0., 0., 1., 0., 1., 1., 0., 2., 3., 0.];
        let sites = SubsetSites::new(&pts, &[&[0], &[1], &[2], &[3], &[4]], 1);
        assert_eq!(sites.height_tie([0, 1, 2, 3, 4]), None);
    }

    // Independent permutation determinant, using arbitrary-precision
    // integers on the input grid, without either production filter.
    fn determinant(a: &[Vec<BigInt>]) -> BigInt {
        if a.len() == 1 {
            return a[0][0].clone();
        }
        let mut out = BigInt::zero();
        for c in 0..a.len() {
            let minor: Vec<_> = a[1..]
                .iter()
                .map(|r| {
                    r.iter()
                        .enumerate()
                        .filter(|(d, _)| *d != c)
                        .map(|(_, x)| x.clone())
                        .collect()
                })
                .collect();
            let v = &a[0][c] * determinant(&minor);
            if c % 2 == 0 {
                out += v
            } else {
                out -= v
            }
        }
        out
    }
    fn sign(v: BigInt) -> i32 {
        if v.is_zero() {
            0
        } else if v.is_positive() {
            1
        } else {
            -1
        }
    }
    #[test]
    fn subset_filters_and_symbolic_ties_agree_with_integer_determinants() {
        let mut rng = 0x20261017u64;
        let mut next = || {
            rng ^= rng << 13;
            rng ^= rng >> 7;
            rng ^= rng << 17;
            rng
        };
        for bits in [8, 53, 150] {
            let mut ints = Vec::new();
            let mut pts = Vec::new();
            for _ in 0..10 {
                let row: [i64; 3] = std::array::from_fn(|_| (next() >> 12) as i64 - (1i64 << 51));
                for &x in &row {
                    pts.push(x as f64 * 2.0f64.powi(-bits));
                }
                ints.push(row.map(BigInt::from));
            }
            for j in [2usize, 3, 4] {
                let mut sets: Vec<Vec<i32>> = Vec::new();
                for _ in 0..30 {
                    let mut v = Vec::new();
                    while v.len() < j {
                        let a = (next() % 10) as i32;
                        if !v.contains(&a) {
                            v.push(a);
                        }
                    }
                    v.sort();
                    sets.push(v);
                }
                let refs: Vec<_> = sets.iter().map(Vec::as_slice).collect();
                let sites = SubsetSites::new(&pts, &refs, j);
                let exact: Vec<Vec<BigInt>> = sets
                    .iter()
                    .map(|v| {
                        let mut r = vec![BigInt::zero(); 4];
                        for &a in v {
                            for d in 0..3 {
                                r[d] += &ints[a as usize][d];
                                r[3] += &ints[a as usize][d] * &ints[a as usize][d] * j;
                            }
                        }
                        r
                    })
                    .collect();
                let det = |ids: &[u32], dim: usize| {
                    determinant(
                        &ids[1..]
                            .iter()
                            .map(|&i| {
                                (0..dim)
                                    .map(|d| &exact[i as usize][d] - &exact[ids[0] as usize][d])
                                    .collect()
                            })
                            .collect::<Vec<_>>(),
                    )
                };
                for _ in 0..200 {
                    let mut ids: [u32; 5] = std::array::from_fn(|_| (next() % 30) as u32);
                    let o = sign(det(&ids[..4], 3));
                    assert_eq!(sites.orient(ids[..4].try_into().unwrap()), o);
                    if o == 0 {
                        continue;
                    }
                    if o < 0 {
                        ids.swap(0, 1);
                    }
                    let mut want = sign(det(&ids, 4));
                    if want == 0 {
                        let mut priority = [0, 1, 2, 3, 4];
                        priority.sort_by_key(|&i| ids[i]);
                        for i in priority {
                            let others: Vec<_> = ids
                                .iter()
                                .enumerate()
                                .filter(|(p, _)| *p != i)
                                .map(|(_, &x)| x)
                                .collect();
                            let o = sign(det(&others, 3));
                            if o != 0 {
                                want = if i % 2 == 0 { -o } else { o };
                                break;
                            }
                        }
                    }
                    assert_eq!(sites.side(ids), want, "j={j} bits={bits} ids={ids:?}");
                }
            }
        }
    }
}
