//! Courses on CL(n) and their functions computed from data.
//!
//! An alternating zigzag course (Definition 4.2 of [26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023))
//! is a list of vertices `F(1), …, F(m)` of CL(n) with a forward path
//! `F(i) → F(i+1)` for odd `i` and a backward one for even `i`. Its function
//! (4.1) on a module `M` is the multiplicity of the longest interval in the
//! tour `M_F(1) → M_F(2) ← M_F(3) → …` (Definition 3.10).
//!
//! For `M = H_q(X)` the tour is the homology of the zigzag of complexes
//! `X_F(1) ⊆ X_F(2) ⊇ X_F(3) ⊆ …`. This module turns any walk along
//! comparable vertices into a cell-wise zigzag filtration — `∅` first, then
//! insert or delete the difference between consecutive complexes — with a
//! *checkpoint* after each vertex. Restricting the zigzag module to the
//! checkpoints (composing the maps between consecutive checkpoints, which all
//! point the same way) gives the tour, and a bar of the big zigzag restricts
//! to the checkpoints it covers. So the course function is the number of bars
//! that persist at the first and at the last checkpoint.

use crate::ladder::complex::LadderFiltration;
use crate::ladder::error::LadderError;
use crate::ladder::field::Field;
use crate::ladder::quiver::Vertex;
use crate::ladder::zigzag::{self, Op};

/// Simplices grouped by entry column, per row, for fast row steps.
pub(crate) struct Buckets {
    /// `by_entry[r−1][c]`: simplices with entry column `c` in row `r`
    /// (`c = 0` collects "never"), each sorted by (dimension, index).
    by_entry: [Vec<Vec<u32>>; 2],
}

impl Buckets {
    pub(crate) fn new(lf: &LadderFiltration) -> Self {
        let n = lf.n() as usize;
        let mut by_entry = [vec![Vec::new(); n + 1], vec![Vec::new(); n + 1]];
        // Within a column, by dimension (faces first), then by index. Walks
        // insert column by column, so a difference X_v \ X_u is inserted in
        // the order the filtration itself adds it (this, not the order inside
        // a column, is what keeps the reductions short; measured in
        // benchmarks/benchmark_ladder.mjs).
        let mut order: Vec<u32> = (0..lf.len() as u32).collect();
        order.sort_by_key(|&s| (lf.dim(s as usize), s));
        for &s in &order {
            for r in [1u8, 2] {
                by_entry[r as usize - 1][lf.entry(s as usize, r) as usize].push(s);
            }
        }
        Buckets { by_entry }
    }
}

/// The zigzag filtration of a walk `path` through CL(n) in which consecutive
/// vertices are comparable, starting from the empty complex. Returns the
/// operations and, for each vertex of the walk, the number of operations
/// applied when the complex equals `X_vertex` (its checkpoint).
pub(crate) fn walk_ops(
    lf: &LadderFiltration,
    buckets: &Buckets,
    path: &[Vertex],
) -> Result<(Vec<Op>, Vec<u32>), LadderError> {
    let n = lf.n();
    let mut ops: Vec<Op> = Vec::new();
    let mut checkpoints = Vec::with_capacity(path.len());
    let mut by_dim: Vec<u32> = Vec::new(); // scratch for removals
    for (k, &v) in path.iter().enumerate() {
        if v.col == 0 || v.col > n || !(v.row == 1 || v.row == 2) {
            return Err(LadderError::invalid(format!(
                "{v} is not a vertex of CL({n})"
            )));
        }
        if k == 0 {
            // ∅ → X_v, column by column along v's row.
            for c in 1..=v.col {
                for &s in &buckets.by_entry[v.row as usize - 1][c as usize] {
                    ops.push(Op::Insert(s));
                }
            }
            // A face can enter the row later than its coface's column order
            // would suggest only if it has a smaller column, which comes first;
            // within a column the bucket is dimension-sorted. So this is a
            // filtration.
        } else {
            let u = path[k - 1];
            if u.leq(v) {
                if u.row == v.row {
                    for c in u.col + 1..=v.col {
                        for &s in &buckets.by_entry[v.row as usize - 1][c as usize] {
                            ops.push(Op::Insert(s));
                        }
                    }
                } else {
                    // X_v \ X_u in bucket order: column by column, faces
                    // first within a column.
                    for c in 1..=v.col {
                        for &s in &buckets.by_entry[v.row as usize - 1][c as usize] {
                            if !lf.contains(u, s as usize) {
                                ops.push(Op::Insert(s));
                            }
                        }
                    }
                }
            } else if v.leq(u) {
                // X_u \ X_v, collected in bucket order.
                by_dim.clear();
                if u.row == v.row {
                    for c in v.col + 1..=u.col {
                        by_dim.extend_from_slice(&buckets.by_entry[u.row as usize - 1][c as usize]);
                    }
                } else {
                    for c in 1..=u.col {
                        for &s in &buckets.by_entry[u.row as usize - 1][c as usize] {
                            if !lf.contains(v, s as usize) {
                                by_dim.push(s);
                            }
                        }
                    }
                }
                // The reverse of an insertion order removes cofaces first.
                ops.extend(by_dim.iter().rev().map(|&s| Op::Remove(s)));
            } else {
                return Err(LadderError::invalid(format!(
                    "consecutive vertices {u} and {v} of a walk are not comparable"
                )));
            }
        }
        checkpoints.push(ops.len() as u32);
    }
    Ok((ops, checkpoints))
}

/// Check that `labels` is an alternating zigzag course on CL(n).
pub fn check_course(n: u32, labels: &[Vertex]) -> Result<(), LadderError> {
    if labels.is_empty() {
        return Err(LadderError::invalid("a course needs at least one label"));
    }
    for v in labels {
        if v.col == 0 || v.col > n || !(v.row == 1 || v.row == 2) {
            return Err(LadderError::invalid(format!(
                "{v} is not a vertex of CL({n})"
            )));
        }
    }
    for (i, w) in labels.windows(2).enumerate() {
        let ok = if i % 2 == 0 {
            w[0].leq(w[1]) && w[0] != w[1]
        } else {
            w[1].leq(w[0]) && w[0] != w[1]
        };
        if !ok {
            return Err(LadderError::invalid(format!(
                "labels {labels:?} are not an alternating zigzag course (step {i})"
            )));
        }
    }
    Ok(())
}

/// The course function (4.1) of `H_q(X)` along `labels`, by one zigzag
/// persistence computation.
pub fn course_rank(
    lf: &LadderFiltration,
    labels: &[Vertex],
    q: u8,
    field: Field,
) -> Result<u64, LadderError> {
    check_course(lf.n(), labels)?;
    let lf = lf.truncated(q + 1);
    let buckets = Buckets::new(&lf);
    course_rank_prepared(&lf, &buckets, labels, q, field)
}

/// The same walk and checkpoints drive single-course ranks and
/// whole batches of source-sink intervals.
pub(crate) fn walk_barcode(
    lf: &LadderFiltration,
    buckets: &Buckets,
    labels: &[Vertex],
    q: u8,
    field: Field,
) -> Result<(Vec<zigzag::Bar>, Vec<u32>), LadderError> {
    let (ops, checkpoints) = walk_ops(lf, buckets, labels)?;
    zigzag::barcode(lf, &ops, field, q).map(|bars| (bars, checkpoints))
}

pub(crate) fn course_rank_prepared(
    lf: &LadderFiltration,
    buckets: &Buckets,
    labels: &[Vertex],
    q: u8,
    field: Field,
) -> Result<u64, LadderError> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(21);
    let (bars, checkpoints) = walk_barcode(lf, buckets, labels, q, field)?;
    let (first, last) = (checkpoints[0], *checkpoints.last().unwrap());
    Ok(bars
        .iter()
        .filter(|b| b.alive_at(first) && b.alive_at(last))
        .count() as u64)
}

/// Every alternating zigzag course on CL(n) of type A_1 … A_max (Algorithm 2
/// of [26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023), Appendix A.2), grouped by type, in the order of the Explorer's
/// `scripts/cl4/courses.mjs`: vertices by (row, column), and each course of
/// type A_{k+1} obtained from one of type A_k by attaching, in vertex order,
/// every path that starts (k odd) or ends (k even) at its last label.
#[cfg(test)]
pub fn enumerate_courses(n: u32, max_type: usize) -> Vec<Vec<Vec<Vertex>>> {
    let verts: Vec<Vertex> = (1..=2u8)
        .flat_map(|r| (1..=n).map(move |c| Vertex::new(c, r)))
        .collect();
    let mut by_type: Vec<Vec<Vec<Vertex>>> = vec![verts.iter().map(|&v| vec![v]).collect()];
    for k in 2..=max_type {
        let prev = &by_type[k - 2];
        let mut next = Vec::new();
        for course in prev {
            let last = *course.last().unwrap();
            let forward = course.len() % 2 == 1;
            for &u in &verts {
                let ok = u != last && if forward { last.leq(u) } else { u.leq(last) };
                if ok {
                    let mut c = course.clone();
                    c.push(u);
                    next.push(c);
                }
            }
        }
        by_type.push(next);
    }
    by_type
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ladder::homology::homology_module;
    use crate::ladder::models::random_ladder;
    use crate::ladder::quiver::intervals;
    use crate::ladder::rng::SplitMix64;

    /// Zigzag course ranks agree with the dense oracle on random filtrations.
    #[test]
    fn course_rank_matches_dense_oracle() {
        let mut rng = SplitMix64::new(7);
        for trial in 0..60 {
            let n = rng.range(2, 5) as u32;
            let lf = random_ladder(&mut rng, n, 7, 0.55, 0.35);
            for p in [2u32, 3, 5] {
                let f = Field::new(p).unwrap();
                for q in 0..=1u8 {
                    let m = homology_module(&lf, q, f).unwrap();
                    for iv in intervals(n) {
                        let c = iv.ss_course();
                        let want = m.tour_rank(f, &c) as u64;
                        let got = course_rank(&lf, &c, q, f).unwrap();
                        assert_eq!(got, want, "trial {trial} n={n} p={p} q={q} {iv}");
                    }
                }
            }
        }
    }

    #[test]
    fn course_counts_cl4() {
        let by = enumerate_courses(4, 3);
        assert_eq!(by[0].len(), 8);
        // A2: pairs u < v — C(4,2) in each row plus 10 pairs (c1, 1) ≤ (c2, 2).
        assert_eq!(by[1].len(), 6 + 6 + 10);
    }
}

#[cfg(test)]
#[test]
fn course_contracts() {
    let lf = LadderFiltration::new(2, &[0, 1], &[0], &[1], &[1]).unwrap();
    let buckets = Buckets::new(&lf);
    let f = Field::new(3).unwrap();
    assert!(course_rank(&lf, &[], 0, f)
        .unwrap_err()
        .to_string()
        .contains("at least one label"));
    for v in [
        Vertex::new(0, 1),
        Vertex::new(3, 1),
        Vertex::new(1, 0),
        Vertex::new(2, 3),
    ] {
        let bad = course_rank(&lf, &[v], 0, f).unwrap_err().to_string();
        assert!(bad.contains(&format!("{v} is not a vertex of CL(2)")));
        assert_eq!(
            course_rank_prepared(&lf, &buckets, &[v], 0, f)
                .unwrap_err()
                .to_string(),
            bad
        );
    }
    let path = [Vertex::new(1, 2), Vertex::new(2, 1)];
    assert!(course_rank_prepared(&lf, &buckets, &path, 0, f)
        .unwrap_err()
        .to_string()
        .contains("not comparable"));
    assert_eq!(
        course_rank(&lf, &[Vertex::new(1, 1), Vertex::new(2, 2)], 0, f).unwrap(),
        1
    );
}
