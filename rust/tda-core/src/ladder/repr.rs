//! Explicit representations of CL(n) over GF(p), and the course functions
//! evaluated on them by dense linear algebra.
//!
//! This is the representation-theoretic side of the crate: a module is a
//! vector space at each of the 2n vertices and a matrix on each of the 3n − 2
//! arrows (Definition 2.12 of [26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023)). The data path of the
//! engine never builds one of these; it computes the same course functions by
//! zigzag persistence of subcomplexes instead. Here they serve as
//! (a) the independent oracle the tests compare the zigzag path against, and
//! (b) the indecomposables of CL(4) the decomposition matrix is built from.

// The explicit representations: the oracle of the tests, and of the engine
// only what the CL(4) course matrix needs.
#![cfg_attr(not(test), allow(dead_code))]

use crate::ladder::field::Field;
use crate::ladder::linalg::Mat;
use crate::ladder::quiver::{Interval, Vertex};

/// A representation of the equi-oriented commutative ladder CL(n).
///
/// Arrows: `horizontal[r−1][c−1]` is `(c, r) → (c+1, r)` for `c = 1..n−1`,
/// and `vertical[c−1]` is `(c, 1) → (c, 2)`. A matrix for `u → v` is
/// `dim M_v × dim M_u` (it acts on column vectors).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Module {
    n: u32,
    dims: Vec<usize>,
    horizontal: [Vec<Mat>; 2],
    vertical: Vec<Mat>,
}

impl Module {
    /// The zero representation.
    pub fn zero(n: u32) -> Self {
        let nn = n as usize;
        Module {
            n,
            dims: vec![0; 2 * nn],
            horizontal: [
                vec![Mat::zeros(0, 0); nn.saturating_sub(1)],
                vec![Mat::zeros(0, 0); nn.saturating_sub(1)],
            ],
            vertical: vec![Mat::zeros(0, 0); nn],
        }
    }

    /// Build from dimensions and arrow matrices, checking shapes.
    pub fn new(
        n: u32,
        dims: Vec<usize>,
        horizontal: [Vec<Mat>; 2],
        vertical: Vec<Mat>,
    ) -> Result<Self, String> {
        let nn = n as usize;
        if n == 0 || dims.len() != 2 * nn {
            return Err(format!("expected {} dimensions", 2 * nn));
        }
        if horizontal[0].len() != nn - 1 || horizontal[1].len() != nn - 1 || vertical.len() != nn {
            return Err("wrong number of arrow matrices".into());
        }
        let m = Module {
            n,
            dims,
            horizontal,
            vertical,
        };
        for (u, v, a) in m.arrows() {
            let want = (m.dim(v), m.dim(u));
            if (a.rows(), a.cols()) != want {
                return Err(format!(
                    "arrow {u}→{v} is {}×{}, expected {}×{}",
                    a.rows(),
                    a.cols(),
                    want.0,
                    want.1
                ));
            }
        }
        Ok(m)
    }

    pub fn n(&self) -> u32 {
        self.n
    }

    #[inline]
    pub fn dim(&self, v: Vertex) -> usize {
        self.dims[v.index(self.n)]
    }

    pub fn dims(&self) -> &[usize] {
        &self.dims
    }

    /// Every arrow with its matrix.
    pub fn arrows(&self) -> Vec<(Vertex, Vertex, &Mat)> {
        let mut out = Vec::new();
        for r in 1..=2u8 {
            for c in 1..self.n {
                out.push((
                    Vertex::new(c, r),
                    Vertex::new(c + 1, r),
                    &self.horizontal[r as usize - 1][c as usize - 1],
                ));
            }
        }
        for c in 1..=self.n {
            out.push((
                Vertex::new(c, 1),
                Vertex::new(c, 2),
                &self.vertical[c as usize - 1],
            ));
        }
        out
    }

    pub fn horizontal(&self, row: u8, col: u32) -> &Mat {
        &self.horizontal[row as usize - 1][col as usize - 1]
    }

    pub fn vertical(&self, col: u32) -> &Mat {
        &self.vertical[col as usize - 1]
    }

    /// Every square commutes: `v_{c+1} h_{c,1} = h_{c,2} v_c`.
    pub fn is_commutative(&self, field: Field) -> bool {
        (1..self.n).all(|c| {
            let a = self.vertical(c + 1).mul(field, self.horizontal(1, c));
            let b = self.horizontal(2, c).mul(field, self.vertical(c));
            a == b
        })
    }

    /// `M(u → v)`, the map along any path from `u` to `v` (well defined by
    /// full commutativity). Panics unless `u ≤ v`.
    pub fn path_map(&self, field: Field, u: Vertex, v: Vertex) -> Mat {
        assert!(u.leq(v), "no path from {u} to {v}");
        let mut m = Mat::identity(self.dim(u));
        let mut cur = u;
        while cur.col < v.col {
            m = self.horizontal(cur.row, cur.col).mul(field, &m);
            cur = Vertex::new(cur.col + 1, cur.row);
        }
        if cur.row < v.row {
            m = self.vertical(cur.col).mul(field, &m);
        }
        m
    }

    /// The interval representation `V_I` (Definition 2.15).
    pub fn interval(n: u32, iv: &Interval) -> Self {
        let nn = n as usize;
        let mut dims = vec![0; 2 * nn];
        for v in iv.vertices() {
            dims[v.index(n)] = 1;
        }
        let arrow = |u: Vertex, v: Vertex| {
            let (r, c) = (dims[v.index(n)], dims[u.index(n)]);
            let mut m = Mat::zeros(r, c);
            if iv.contains_vertex(u) && iv.contains_vertex(v) {
                m.set(0, 0, 1);
            }
            m
        };
        let horizontal = [1u8, 2].map(|r| {
            (1..n)
                .map(|c| arrow(Vertex::new(c, r), Vertex::new(c + 1, r)))
                .collect::<Vec<_>>()
        });
        let vertical = (1..=n)
            .map(|c| arrow(Vertex::new(c, 1), Vertex::new(c, 2)))
            .collect();
        Module {
            n,
            dims,
            horizontal,
            vertical,
        }
    }

    /// The same module on CL(n) for `n ≥ self.n() + offset`, supported on
    /// columns `offset+1 ..= offset+self.n()` and zero elsewhere.
    pub fn embed(&self, n: u32, offset: u32) -> Module {
        assert!(
            n >= self.n + offset,
            "CL({}) does not fit in CL({n}) at offset {offset}",
            self.n
        );
        let nn = n as usize;
        let mut dims = vec![0usize; 2 * nn];
        for r in 1..=2u8 {
            for c in 1..=self.n {
                dims[Vertex::new(c + offset, r).index(n)] = self.dim(Vertex::new(c, r));
            }
        }
        let shape = |u: Vertex, v: Vertex| Mat::zeros(dims[v.index(n)], dims[u.index(n)]);
        let horizontal = [1u8, 2].map(|r| {
            (1..n)
                .map(|c| {
                    if c > offset && c < offset + self.n {
                        self.horizontal(r, c - offset).clone()
                    } else {
                        shape(Vertex::new(c, r), Vertex::new(c + 1, r))
                    }
                })
                .collect::<Vec<_>>()
        });
        let vertical = (1..=n)
            .map(|c| {
                if c > offset && c <= offset + self.n {
                    self.vertical(c - offset).clone()
                } else {
                    shape(Vertex::new(c, 1), Vertex::new(c, 2))
                }
            })
            .collect();
        Module {
            n,
            dims,
            horizontal,
            vertical,
        }
    }

    /// The restriction to the columns `first..=last`, renumbered from 1: the
    /// representation of the full subquiver CL(last − first + 1).
    pub fn columns(&self, first: u32, last: u32) -> Module {
        assert!(
            1 <= first && first <= last && last <= self.n,
            "columns {first}..={last} are not in CL({})",
            self.n
        );
        let dims = (1..=2u8)
            .flat_map(|r| (first..=last).map(move |c| Vertex::new(c, r)))
            .map(|v| self.dim(v))
            .collect();
        let horizontal = [1u8, 2].map(|r| {
            (first..last)
                .map(|c| self.horizontal(r, c).clone())
                .collect::<Vec<_>>()
        });
        let vertical = (first..=last).map(|c| self.vertical(c).clone()).collect();
        Module {
            n: last - first + 1,
            dims,
            horizontal,
            vertical,
        }
    }

    /// `self ⊕ other` (block diagonal).
    pub fn direct_sum(&self, other: &Module) -> Module {
        assert_eq!(
            self.n, other.n,
            "direct sum of ladders of different lengths"
        );
        let block = |a: &Mat, b: &Mat| {
            let mut m = Mat::zeros(a.rows() + b.rows(), a.cols() + b.cols());
            for i in 0..a.rows() {
                for j in 0..a.cols() {
                    m.set(i, j, a.get(i, j));
                }
            }
            for i in 0..b.rows() {
                for j in 0..b.cols() {
                    m.set(a.rows() + i, a.cols() + j, b.get(i, j));
                }
            }
            m
        };
        Module {
            n: self.n,
            dims: self
                .dims
                .iter()
                .zip(&other.dims)
                .map(|(a, b)| a + b)
                .collect(),
            horizontal: [0, 1].map(|r| {
                self.horizontal[r]
                    .iter()
                    .zip(&other.horizontal[r])
                    .map(|(a, b)| block(a, b))
                    .collect()
            }),
            vertical: self
                .vertical
                .iter()
                .zip(&other.vertical)
                .map(|(a, b)| block(a, b))
                .collect(),
        }
    }

    /// `k` copies of `self`.
    pub fn power(&self, k: usize) -> Module {
        let mut m = Module::zero(self.n);
        for _ in 0..k {
            m = m.direct_sum(self);
        }
        m
    }

    /// The isomorphic module `P · M · P⁻¹`: new basis `p[v]` (an invertible
    /// `dim M_v × dim M_v` matrix) at every vertex. Each arrow `u → v` becomes
    /// `p_v · M(u→v) · p_u⁻¹`.
    pub fn change_basis(&self, field: Field, p: &[Mat]) -> Module {
        let n = self.n;
        let inv: Vec<Mat> = p
            .iter()
            .map(|m| m.inverse(field).expect("basis change must be invertible"))
            .collect();
        let conj = |u: Vertex, v: Vertex, a: &Mat| {
            p[v.index(n)].mul(field, a).mul(field, &inv[u.index(n)])
        };
        Module {
            n,
            dims: self.dims.clone(),
            horizontal: [1u8, 2].map(|r| {
                (1..n)
                    .map(|c| {
                        conj(
                            Vertex::new(c, r),
                            Vertex::new(c + 1, r),
                            self.horizontal(r, c),
                        )
                    })
                    .collect()
            }),
            vertical: (1..=n)
                .map(|c| conj(Vertex::new(c, 1), Vertex::new(c, 2), self.vertical(c)))
                .collect(),
        }
    }

    /// The course function (4.1): the multiplicity of the longest interval in
    /// the tour of `self` along the alternating zigzag course `labels`
    /// (Definitions 3.10 and 4.2: `F(1) → F(2) ← F(3) → …`).
    ///
    /// For a zigzag module that multiplicity is the rank of the canonical map
    /// from its limit to its colimit ([14](https://topolab.ai/tda/docs/references/#dey-kim-and-mémoli-2022),
    /// Definition 2.5 and Theorem 2.6, after Chambers and Letscher). The limit
    /// is the space of compatible tuples on the sources; the colimit is the
    /// direct sum of the sinks modulo the relations from two-sided sources;
    /// the canonical map sends a tuple to the image of its first entry in the
    /// first sink.
    pub fn tour_rank(&self, field: Field, labels: &[Vertex]) -> usize {
        let m = labels.len();
        assert!(m > 0, "a course has at least one label");
        if m == 1 {
            return self.dim(labels[0]);
        }
        for (i, w) in labels.windows(2).enumerate() {
            let ok = if i % 2 == 0 {
                w[0].leq(w[1])
            } else {
                w[1].leq(w[0])
            };
            assert!(ok, "labels {labels:?} are not an alternating zigzag course");
        }
        let dim = |i: usize| self.dim(labels[i]);
        // Arrow i joins labels i and i+1; its source is the even one.
        let map = |i: usize| -> Mat {
            if i % 2 == 0 {
                self.path_map(field, labels[i], labels[i + 1])
            } else {
                self.path_map(field, labels[i + 1], labels[i])
            }
        };
        let maps: Vec<Mat> = (0..m - 1).map(map).collect();
        let sources: Vec<usize> = (0..m).step_by(2).collect();
        let sinks: Vec<usize> = (1..m).step_by(2).collect();
        let offsets = |list: &[usize]| {
            let mut off = vec![0usize; m];
            let mut t = 0;
            for &i in list {
                off[i] = t;
                t += dim(i);
            }
            (off, t)
        };
        let (s_off, s_total) = offsets(&sources);
        let (t_off, t_total) = offsets(&sinks);
        // Limit: kernel of x ↦ (f(x_{j−1}) − f(x_{j+1}))_j over two-sided sinks j.
        let two_sided_sinks: Vec<usize> = sinks.iter().copied().filter(|&j| j + 1 < m).collect();
        let lim = if two_sided_sinks.is_empty() {
            Mat::identity(s_total)
        } else {
            let rows: usize = two_sided_sinks.iter().map(|&j| dim(j)).sum();
            let mut phi = Mat::zeros(rows, s_total);
            let mut r0 = 0;
            for &j in &two_sided_sinks {
                phi.place(field, &maps[j - 1], r0, s_off[j - 1], 1);
                phi.place(field, &maps[j], r0, s_off[j + 1], field.neg(1));
                r0 += dim(j);
            }
            phi.nullspace(field)
        };
        if t_total == 0 || lim.cols() == 0 {
            return 0;
        }
        // Relations of the colimit: (f(y) at sink i−1, −f(y) at sink i+1) for
        // every two-sided source i.
        let mut rel = Mat::zeros(t_total, 0);
        for &i in sources.iter().filter(|&&i| i >= 1 && i + 1 < m) {
            let mut col = Mat::zeros(t_total, dim(i));
            col.place(field, &maps[i - 1], t_off[i - 1], 0, 1);
            col.place(field, &maps[i], t_off[i + 1], 0, field.neg(1));
            rel = rel.hcat(&col);
        }
        // Canonical map: the first source's component, pushed to the first sink.
        let mut a = Mat::zeros(t_total, s_total);
        a.place(field, &maps[0], t_off[1], s_off[0], 1);
        let image = a.mul(field, &lim);
        image.hcat(&rel).rank(field) - rel.rank(field)
    }
}

/// The multiplicity of the full interval in a zigzag module of any
/// orientation, as the rank of the canonical map from its limit to its
/// colimit ([14](https://topolab.ai/tda/docs/references/#dey-kim-and-mémoli-2022), Definition 2.5 and Theorem 2.6).
///
/// `dims[k]` is the dimension at position `k`; `arrows[k]` joins positions
/// `k` and `k+1` and is `(true, f)` for `f: V_k → V_{k+1}` or `(false, g)` for
/// `g: V_{k+1} → V_k`. The limit is the kernel of the compatibility map on
/// `⊕ V_k`; the colimit is `⊕ V_k` modulo `x − f(x)`; the canonical map sends
/// a compatible tuple to the class of its first entry.
pub fn zigzag_rank(field: Field, dims: &[usize], arrows: &[(bool, Mat)]) -> usize {
    let m = dims.len();
    assert!(
        m >= 1 && arrows.len() + 1 == m,
        "a zigzag of {m} spaces has {} arrows",
        m - 1
    );
    let mut off = vec![0usize; m + 1];
    for k in 0..m {
        off[k + 1] = off[k] + dims[k];
    }
    let total = off[m];
    if total == 0 {
        return 0;
    }
    // Compatibility rows: f(x_k) − x_{k+1} = 0, or g(x_{k+1}) − x_k = 0.
    let rows: usize = arrows
        .iter()
        .enumerate()
        .map(|(k, (fwd, _))| if *fwd { dims[k + 1] } else { dims[k] })
        .sum();
    let mut phi = Mat::zeros(rows, total);
    let mut rel = Mat::zeros(total, 0);
    let mut r0 = 0;
    for (k, (fwd, a)) in arrows.iter().enumerate() {
        let (src, dst) = if *fwd { (k, k + 1) } else { (k + 1, k) };
        assert_eq!(
            (a.rows(), a.cols()),
            (dims[dst], dims[src]),
            "arrow {k} has the wrong shape"
        );
        phi.place(field, a, r0, off[src], 1);
        let neg_id = {
            let mut i = Mat::zeros(dims[dst], dims[dst]);
            for t in 0..dims[dst] {
                i.set(t, t, field.neg(1));
            }
            i
        };
        phi.place(field, &neg_id, r0, off[dst], 1);
        r0 += dims[dst];
        // Relations e − a(e) for the basis vectors e of the source.
        let mut col = Mat::zeros(total, dims[src]);
        for t in 0..dims[src] {
            col.set(off[src] + t, t, 1);
        }
        col.place(field, a, off[dst], 0, field.neg(1));
        rel = rel.hcat(&col);
    }
    let lim = phi.nullspace(field);
    if lim.cols() == 0 {
        return 0;
    }
    // x ↦ ι_0(x_0): keep only the first block of each limit vector.
    let mut image = Mat::zeros(total, lim.cols());
    for t in 0..dims[0] {
        for j in 0..lim.cols() {
            image.set(t, j, lim.get(t, j));
        }
    }
    image.hcat(&rel).rank(field) - rel.rank(field)
}

/// `dim Hom(l, m)`: the solution space of `m_α φ_s = φ_t l_α` over all arrows.
pub fn hom_dim(field: Field, l: &Module, m: &Module) -> usize {
    assert_eq!(l.n, m.n);
    let n = l.n;
    let nv = 2 * n as usize;
    let mut offset = vec![0usize; nv + 1];
    for v in 0..nv {
        offset[v + 1] = offset[v] + l.dims[v] * m.dims[v];
    }
    let total = offset[nv];
    if total == 0 {
        return 0;
    }
    // φ_v is dim M_v × dim L_v, entry (i, j) at offset[v] + i·dim L_v + j.
    let mut rows: Vec<Vec<i64>> = Vec::new();
    for ((u, v, la), (_, _, ma)) in l.arrows().into_iter().zip(m.arrows()) {
        let (su, tv) = (u.index(n), v.index(n));
        let (dls, dlt, dms, dmt) = (l.dims[su], l.dims[tv], m.dims[su], m.dims[tv]);
        // (m_α φ_s − φ_t l_α)[i][j], i < dim M_t, j < dim L_s.
        for i in 0..dmt {
            for j in 0..dls {
                let mut row = vec![0i64; total];
                for k in 0..dms {
                    let c = ma.get(i, k) as i64;
                    if c != 0 {
                        row[offset[su] + k * dls + j] += c;
                    }
                }
                for k in 0..dlt {
                    let c = la.get(k, j) as i64;
                    if c != 0 {
                        row[offset[tv] + i * dlt + k] -= c;
                    }
                }
                rows.push(row);
            }
        }
    }
    if rows.is_empty() {
        return total;
    }
    let flat: Vec<i64> = rows.iter().flatten().copied().collect();
    let sys = Mat::from_i64(field, rows.len(), total, &flat);
    total - sys.rank(field)
}

/// `dim End(m)`; a module with `dim End = 1` is a brick, hence indecomposable.
pub fn end_dim(field: Field, m: &Module) -> usize {
    hom_dim(field, m, m)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ladder::quiver::intervals;

    #[test]
    fn interval_modules_are_commutative_bricks() {
        let f = Field::new(3).unwrap();
        for n in 1..=4 {
            for iv in intervals(n) {
                let m = Module::interval(n, &iv);
                assert!(m.is_commutative(f), "{iv}");
                assert_eq!(end_dim(f, &m), 1, "{iv}");
            }
        }
    }

    /// Proposition 3.21: the source-sink function of I on V_J is [I ≤ J].
    #[test]
    fn proposition_3_21() {
        for p in [2u32, 3, 5] {
            let f = Field::new(p).unwrap();
            for n in 1..=4 {
                let all = intervals(n);
                for i in &all {
                    let c = i.ss_course();
                    for j in &all {
                        let got = Module::interval(n, j).tour_rank(f, &c);
                        assert_eq!(got, usize::from(i.leq(j)), "p={p} I={i} J={j}");
                    }
                }
            }
        }
    }

    /// The general zigzag rank agrees with the alternating tour rank.
    #[test]
    fn zigzag_rank_agrees_with_tour_rank() {
        let f = Field::new(5).unwrap();
        let mut rng = crate::ladder::rng::SplitMix64::new(4);
        for _ in 0..200 {
            let n = 3u32;
            let ivs = intervals(n);
            let mut m = Module::zero(n);
            for _ in 0..rng.range(1, 4) {
                let iv = ivs[rng.below(ivs.len() as u64) as usize];
                m = m.direct_sum(&Module::interval(n, &iv));
            }
            let courses = crate::ladder::courses::enumerate_courses(n, 4);
            let c = &courses[rng.below(4) as usize];
            let labels = &c[rng.below(c.len() as u64) as usize];
            let dims: Vec<usize> = labels.iter().map(|&v| m.dim(v)).collect();
            let arrows: Vec<(bool, Mat)> = labels
                .windows(2)
                .enumerate()
                .map(|(i, w)| {
                    if i % 2 == 0 {
                        (true, m.path_map(f, w[0], w[1]))
                    } else {
                        (false, m.path_map(f, w[1], w[0]))
                    }
                })
                .collect();
            assert_eq!(
                zigzag_rank(f, &dims, &arrows),
                m.tour_rank(f, labels),
                "{labels:?}"
            );
        }
    }

    #[test]
    fn hom_between_intervals() {
        let f = Field::gf2();
        // Hom(V_[1,2]_1, V_[1,1]_1) ≠ 0 (a quotient), Hom(V_[1,1]_1, V_[1,2]_1) = 0.
        let a = Module::interval(2, &Interval::lower_row(1, 2));
        let b = Module::interval(2, &Interval::lower_row(1, 1));
        assert_eq!(hom_dim(f, &a, &b), 1);
        assert_eq!(hom_dim(f, &b, &a), 0);
        let s = a.direct_sum(&b);
        assert_eq!(end_dim(f, &s), 3);
    }
}
