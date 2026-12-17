//! Ladder filtrations: the input of the engine.
//!
//! A ladder filtration is the general model (5.1) of [26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023) §5.1: one simplicial complex `K` and, for every simplex
//! `σ`, the column `lower(σ)` at which it enters the lower row and the column
//! `upper(σ)` at which it enters the upper row. The complex at vertex
//! `(c, r)` of CL(n) is
//!
//! ```text
//! X_(c,1) = { σ : lower(σ) ≤ c },    X_(c,2) = { σ : upper(σ) ≤ c }.
//! ```
//!
//! Columns are `1..=n`; the value `0` means "never". For these to be
//! subcomplexes forming a commutative ladder of inclusions we need, for every
//! simplex `σ` and every face `τ` of `σ`:
//!
//! - closure: `τ` is in the list;
//! - monotonicity: `upper(τ) ≤ upper(σ)` and `lower(τ) ≤ lower(σ)`;
//! - upper contains lower: `upper(σ) ≤ lower(σ)` (an upward arrow is an
//!   inclusion, the condition `f_1 ≥ f_2` of (5.1));
//!
//! with "never" larger than every column. All three are checked.
//!
//! Simplices are stored with their vertices sorted ascending; the boundary of
//! `[v_0 < … < v_k]` is `Σ_i (−1)^i [v_0 … v̂_i … v_k]`, and the faces are kept
//! in the order of the removed vertex `i`, so the sign is implicit.

use std::collections::HashMap;

use crate::ladder::error::LadderError;
use crate::ladder::quiver::Vertex;

/// "Never" in an entry column.
pub const NEVER: u32 = 0;

/// A validated ladder filtration.
#[derive(Clone, Debug)]
pub struct LadderFiltration {
    n: u32,
    dims: Vec<u8>,
    vert_offsets: Vec<u32>,
    verts: Vec<u32>,
    lower: Vec<u32>,
    upper: Vec<u32>,
    face_offsets: Vec<u32>,
    faces: Vec<u32>,
}

fn rank(entry: u32) -> u64 {
    if entry == NEVER {
        u64::MAX
    } else {
        entry as u64
    }
}

impl LadderFiltration {
    /// Build and validate. Simplex `i` has vertices
    /// `vertices[offsets[i]..offsets[i+1]]` (any order, no repeats) and entry
    /// columns `lower[i]`, `upper[i]` in `0..=n` (0 = never).
    pub fn new(
        n: u32,
        offsets: &[u32],
        vertices: &[u32],
        lower: &[u32],
        upper: &[u32],
    ) -> Result<Self, LadderError> {
        if n == 0 {
            return Err(LadderError::invalid(
                "the ladder length n must be at least 1",
            ));
        }
        if offsets.is_empty() {
            return Err(LadderError::invalid(
                "offsets must have length (number of simplices + 1)",
            ));
        }
        let count = offsets.len() - 1;
        if offsets[0] != 0 || *offsets.last().unwrap() as usize != vertices.len() {
            return Err(LadderError::invalid(
                "offsets must start at 0 and end at the length of the vertex array",
            ));
        }
        if lower.len() != count || upper.len() != count {
            return Err(LadderError::invalid(format!(
                "{count} simplices but {} lower and {} upper entries",
                lower.len(),
                upper.len()
            )));
        }
        let mut dims = Vec::with_capacity(count);
        let mut vert_offsets = Vec::with_capacity(count + 1);
        let mut verts = Vec::with_capacity(vertices.len());
        vert_offsets.push(0u32);
        for i in 0..count {
            let (a, b) = (offsets[i] as usize, offsets[i + 1] as usize);
            if b <= a {
                return Err(LadderError::invalid(format!("simplex {i} has no vertices")));
            }
            if b - a > 64 {
                return Err(LadderError::invalid(format!(
                    "simplex {i} has {} vertices; dimensions above 63 are not supported",
                    b - a
                )));
            }
            let mut vs: Vec<u32> = vertices[a..b].to_vec();
            vs.sort_unstable();
            if vs.windows(2).any(|w| w[0] == w[1]) {
                return Err(LadderError::invalid(format!(
                    "simplex {i} repeats a vertex"
                )));
            }
            dims.push((vs.len() - 1) as u8);
            verts.extend_from_slice(&vs);
            vert_offsets.push(verts.len() as u32);
            for (what, e) in [("lower", lower[i]), ("upper", upper[i])] {
                if e > n {
                    return Err(LadderError::invalid(format!(
                        "simplex {i}: {what} entry column {e} is outside 1..={n} (0 = never)"
                    )));
                }
            }
            if rank(upper[i]) > rank(lower[i]) {
                return Err(LadderError::invalid(format!(
                    "simplex {i} enters the lower row (column {}) before the upper row ({}); \
                     the upper row must contain the lower row",
                    show(lower[i]),
                    show(upper[i])
                )));
            }
        }
        let mut lf = LadderFiltration {
            n,
            dims,
            vert_offsets,
            verts,
            lower: lower.to_vec(),
            upper: upper.to_vec(),
            face_offsets: Vec::new(),
            faces: Vec::new(),
        };
        lf.link_faces()?;
        Ok(lf)
    }

    /// Convenience constructor from explicit vertex lists.
    pub fn from_simplices(
        n: u32,
        simplices: &[Vec<u32>],
        lower: &[u32],
        upper: &[u32],
    ) -> Result<Self, LadderError> {
        let mut offsets = vec![0u32];
        let mut verts = Vec::new();
        for s in simplices {
            verts.extend_from_slice(s);
            offsets.push(verts.len() as u32);
        }
        Self::new(n, &offsets, &verts, lower, upper)
    }

    /// Resolve every codimension-1 face to its index and check closure and
    /// monotonicity.
    fn link_faces(&mut self) -> Result<(), LadderError> {
        let count = self.len();
        let mut index: HashMap<&[u32], u32> = HashMap::with_capacity(count);
        for i in 0..count {
            if index.insert(self.vertices(i), i as u32).is_some() {
                return Err(LadderError::invalid(format!(
                    "simplex {:?} is listed twice",
                    self.vertices(i)
                )));
            }
        }
        let mut face_offsets = Vec::with_capacity(count + 1);
        let mut faces = Vec::new();
        face_offsets.push(0u32);
        let mut buf: Vec<u32> = Vec::with_capacity(64);
        for i in 0..count {
            let vs = self.vertices(i);
            if vs.len() > 1 {
                for skip in 0..vs.len() {
                    buf.clear();
                    buf.extend(
                        vs.iter()
                            .enumerate()
                            .filter(|&(k, _)| k != skip)
                            .map(|(_, &v)| v),
                    );
                    let Some(&f) = index.get(buf.as_slice()) else {
                        return Err(LadderError::invalid(format!(
                            "the complex is not closed: simplex {vs:?} has face {buf:?}, which is not listed"
                        )));
                    };
                    let fi = f as usize;
                    for (what, ef, es) in [
                        ("lower", self.lower[fi], self.lower[i]),
                        ("upper", self.upper[fi], self.upper[i]),
                    ] {
                        if rank(ef) > rank(es) {
                            return Err(LadderError::invalid(format!(
                                "not a filtration: face {buf:?} enters the {what} row at column {} \
                                 after its coface {vs:?} (column {})",
                                show(ef),
                                show(es)
                            )));
                        }
                    }
                    faces.push(f);
                }
            }
            face_offsets.push(faces.len() as u32);
        }
        drop(index);
        self.face_offsets = face_offsets;
        self.faces = faces;
        Ok(())
    }

    /// Ladder length n.
    pub fn n(&self) -> u32 {
        self.n
    }

    /// Number of simplices.
    pub fn len(&self) -> usize {
        self.dims.len()
    }

    /// Whether there is no simplex.
    pub fn is_empty(&self) -> bool {
        self.dims.is_empty()
    }

    /// The dimension of simplex `s`.
    #[inline]
    pub fn dim(&self, s: usize) -> u8 {
        self.dims[s]
    }

    /// The largest simplex dimension, `None` without simplices.
    /// Maximum dimension of a simplex in this filtration.
    pub fn max_simplex_dim(&self) -> Option<u8> {
        self.dims.iter().copied().max()
    }

    /// The vertices of simplex `s`, ascending.
    #[inline]
    pub fn vertices(&self, s: usize) -> &[u32] {
        &self.verts[self.vert_offsets[s] as usize..self.vert_offsets[s + 1] as usize]
    }

    /// Codimension-1 faces of `s`, in the order of the removed vertex: face
    /// `i` carries the sign `(−1)^i` in the boundary.
    #[inline]
    pub fn faces(&self, s: usize) -> &[u32] {
        &self.faces[self.face_offsets[s] as usize..self.face_offsets[s + 1] as usize]
    }

    /// Entry column of `s` in `row` (0 = never).
    #[inline]
    pub fn entry(&self, s: usize, row: u8) -> u32 {
        if row == 1 {
            self.lower[s]
        } else {
            self.upper[s]
        }
    }

    /// Whether `s ∈ X_v`.
    #[inline]
    pub fn contains(&self, v: Vertex, s: usize) -> bool {
        let e = self.entry(s, v.row);
        e != NEVER && e <= v.col
    }

    /// The same filtration restricted to simplices of dimension `≤ max_simplex_dim`
    /// (still closed and monotone). `H_q` only needs `max_simplex_dim = q + 1`.
    pub fn truncated(&self, max_simplex_dim: u8) -> LadderFiltration {
        if self.max_simplex_dim().is_none_or(|d| d <= max_simplex_dim) {
            return self.clone();
        }
        let keep: Vec<usize> = (0..self.len())
            .filter(|&s| self.dims[s] <= max_simplex_dim)
            .collect();
        let mut new_index = vec![u32::MAX; self.len()];
        for (k, &s) in keep.iter().enumerate() {
            new_index[s] = k as u32;
        }
        let mut out = LadderFiltration {
            n: self.n,
            dims: Vec::with_capacity(keep.len()),
            vert_offsets: vec![0],
            verts: Vec::new(),
            lower: Vec::with_capacity(keep.len()),
            upper: Vec::with_capacity(keep.len()),
            face_offsets: vec![0],
            faces: Vec::new(),
        };
        for &s in &keep {
            out.dims.push(self.dims[s]);
            out.verts.extend_from_slice(self.vertices(s));
            out.vert_offsets.push(out.verts.len() as u32);
            out.lower.push(self.lower[s]);
            out.upper.push(self.upper[s]);
            out.faces
                .extend(self.faces(s).iter().map(|&f| new_index[f as usize]));
            out.face_offsets.push(out.faces.len() as u32);
        }
        out
    }

    /// The same filtration on CL(n), `n ≥ self.n()`, extended by zero at the
    /// start: every entry column moves up by `n − self.n()` ("never" stays
    /// never), so columns `1..=n − self.n()` hold the empty complex in both
    /// rows. Closure, monotonicity and upper ⊇ lower are preserved, and
    /// `H_q` of the result is the extension by zero of `H_q` of `self`
    /// (the empty complex has zero homology in every degree).
    pub fn extended_by_zero(&self, n: u32) -> LadderFiltration {
        assert!(
            n >= self.n,
            "cannot extend CL({}) to the shorter CL({n})",
            self.n
        );
        let off = n - self.n;
        let shift = |e: &u32| if *e == NEVER { NEVER } else { e + off };
        LadderFiltration {
            n,
            lower: self.lower.iter().map(shift).collect(),
            upper: self.upper.iter().map(shift).collect(),
            ..self.clone()
        }
    }

    /// Number of simplices of each dimension in `X_v`.
    pub fn size_at(&self, v: Vertex) -> usize {
        (0..self.len()).filter(|&s| self.contains(v, s)).count()
    }
}

fn show(e: u32) -> String {
    if e == NEVER {
        "never".into()
    } else {
        e.to_string()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tri() -> (Vec<Vec<u32>>, Vec<u32>, Vec<u32>) {
        let s = vec![
            vec![0],
            vec![1],
            vec![2],
            vec![0, 1],
            vec![1, 2],
            vec![0, 2],
            vec![0, 1, 2],
        ];
        let lower = vec![1, 1, 2, 2, 2, 3, 0];
        let upper = vec![1, 1, 1, 1, 2, 2, 3];
        (s, lower, upper)
    }

    #[test]
    fn accepts_a_valid_filtration() {
        let (s, l, u) = tri();
        let lf = LadderFiltration::from_simplices(3, &s, &l, &u).unwrap();
        assert_eq!(lf.len(), 7);
        assert_eq!(lf.faces(6), &[4, 5, 3]); // [1,2], [0,2], [0,1]
        assert!(lf.contains(Vertex::new(3, 2), 6));
        assert!(!lf.contains(Vertex::new(3, 1), 6));
        assert_eq!(lf.size_at(Vertex::new(1, 1)), 2);
        assert_eq!(lf.truncated(1).len(), 6);
    }

    #[test]
    fn extension_by_zero_shifts_columns() {
        let (s, l, u) = tri();
        let lf = LadderFiltration::from_simplices(3, &s, &l, &u).unwrap();
        let e = lf.extended_by_zero(4);
        assert_eq!(e.n(), 4);
        for i in 0..lf.len() {
            for r in [1u8, 2] {
                let (a, b) = (lf.entry(i, r), e.entry(i, r));
                assert_eq!(b, if a == NEVER { NEVER } else { a + 1 });
            }
        }
        assert_eq!(e.size_at(Vertex::new(1, 2)), 0);
        assert_eq!(e.size_at(Vertex::new(2, 2)), lf.size_at(Vertex::new(1, 2)));
    }

    #[test]
    fn rejects_bad_input() {
        let (s, l, u) = tri();
        // missing face
        let mut s2 = s.clone();
        s2.remove(4);
        let (mut l2, mut u2) = (l.clone(), u.clone());
        l2.remove(4);
        u2.remove(4);
        assert!(LadderFiltration::from_simplices(3, &s2, &l2, &u2).is_err());
        // lower before upper
        let mut l3 = l.clone();
        l3[4] = 1;
        assert!(LadderFiltration::from_simplices(3, &s, &l3, &u).is_err());
        // face after coface
        let mut u4 = u.clone();
        u4[3] = 3;
        u4[6] = 2;
        assert!(LadderFiltration::from_simplices(3, &s, &l, &u4).is_err());
        // out of range column
        let mut u5 = u.clone();
        u5[0] = 4;
        assert!(LadderFiltration::from_simplices(3, &s, &l, &u5).is_err());
        // duplicate simplex
        let mut s6 = s.clone();
        s6[2] = vec![0];
        assert!(LadderFiltration::from_simplices(3, &s6, &l, &u).is_err());
        // repeated vertex
        let mut s7 = s.clone();
        s7[3] = vec![0, 0];
        assert!(LadderFiltration::from_simplices(3, &s7, &l, &u).is_err());
        // never in upper but present in lower
        let mut u8 = u.clone();
        u8[2] = 0;
        assert!(LadderFiltration::from_simplices(3, &s, &l, &u8).is_err());
    }
}

#[test]
fn incidence_contracts() {
    let build = |l: &[u32], u: &[u32]| LadderFiltration::new(2, &[0, 1, 2, 4], &[0, 1, 0, 1], l, u);
    assert!(build(&[], &[1; 3])
        .unwrap_err()
        .to_string()
        .contains("3 simplices but 0 lower"));
    assert!(build(&[1, 2, 1], &[1; 3])
        .unwrap_err()
        .to_string()
        .contains("lower row at column 2"));
    assert!(build(&[2; 3], &[1, 2, 1])
        .unwrap_err()
        .to_string()
        .contains("upper row at column 2"));
}

#[test]
fn ladder_contracts_reject_a_missing_live_face_in_every_reduction() {
    use super::{course_rank, decompose_cl4, interval_approximation, Field, Vertex};
    // Simulate corrupt entry data after validation. The edge now occurs
    // at column one, but its first vertex only at column two.
    let mut lf = LadderFiltration::new(4, &[0, 1, 2, 4], &[0, 1, 0, 1], &[1; 3], &[1; 3]).unwrap();
    lf.lower[0] = 2;
    lf.upper[0] = 2;
    for p in [2, 3] {
        let f = Field::new(p).unwrap();
        for e in [
            course_rank(&lf, &[Vertex::new(1, 2)], 0, f).unwrap_err(),
            interval_approximation(&lf, 0, f).unwrap_err(),
            decompose_cl4(&lf, 0, f).unwrap_err(),
        ] {
            assert!(
                matches!(e,LadderError::InvalidInput(m) if m.contains("cell 2 is inserted before its face 0"))
            );
        }
    }
}
