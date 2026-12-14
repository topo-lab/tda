//! The equi-oriented commutative ladder CL(n) and its intervals.
//!
//! All definitions are from [26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023):
//!
//! - Definition 2.21: CL(n) is the commutative grid G_{n,2}. A vertex is
//!   `(column, row)` with column `1..=n` and row 1 (lower) or 2 (upper);
//!   arrows point right along a row and up from row 1 to row 2; every square
//!   commutes. A path from `u` to `v` exists iff `u ≤ v` componentwise, and by
//!   full commutativity a path is determined by its end points.
//! - (2.2) with p = n, q = 2, written out as (4.2): the intervals are the
//!   one-row intervals `[b,d]_1`, `[b,d]_2` and the two-row intervals
//!   `[b2,d2]_2 ⊔ [b1,d1]_1` with `1 ≤ b2 ≤ b1 ≤ d2 ≤ d1 ≤ n`.
//! - Definition 3.3: an essential vertex of an interval is a source or a sink
//!   of the interval subquiver.
//! - Definition 3.12 and Example 3.14: the source-sink essential assignment
//!   ξss sends `I` to the Hasse quiver on its essential vertices; Example 4.3
//!   rewrites a fork `t ← s → t'` as the alternating course `s → t ← s → t'`.
//! - Definition 3.23: cover `Cov I` and join `⋁S` (the smallest interval
//!   containing every interval of S).
//!
//! Interval ends here are INCLUSIVE, as in (4.2). The exclusive-death
//! convention of a diagram (Remark 2.25, Definition 4.7) is applied only when a
//! connected persistence diagram is written out.

use std::fmt;

/// A vertex of CL(n).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Vertex {
    /// `1..=n`.
    pub col: u32,
    /// 1 = lower row, 2 = upper row.
    pub row: u8,
}

impl Vertex {
    /// The vertex at column `col` (`1..=n`) of row `row` (1 lower, 2 upper).
    pub const fn new(col: u32, row: u8) -> Self {
        Vertex { col, row }
    }

    /// `self ≤ other`: there is a (possibly trivial) path from `self` to
    /// `other` in the equi-oriented ladder.
    #[inline]
    pub fn leq(self, other: Vertex) -> bool {
        self.col <= other.col && self.row <= other.row
    }

    /// Dense index `(row − 1)·n + (col − 1)`.
    #[inline]
    pub fn index(self, n: u32) -> usize {
        (self.row as usize - 1) * n as usize + (self.col as usize - 1)
    }
}

impl fmt::Display for Vertex {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "({},{})", self.col, self.row)
    }
}

/// An interval of CL(n), (4.2). A row span is `(birth, death)` with both ends
/// inclusive; `None` means the interval does not meet that row.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Interval {
    /// The columns `(b, d)` it spans in the upper row (row 2), ends inclusive.
    pub upper: Option<(u32, u32)>,
    /// The columns `(b, d)` it spans in the lower row (row 1), ends inclusive.
    pub lower: Option<(u32, u32)>,
}

impl Interval {
    /// `[b,d]_1`.
    pub const fn lower_row(b: u32, d: u32) -> Self {
        Interval {
            upper: None,
            lower: Some((b, d)),
        }
    }

    /// `[b,d]_2`.
    pub const fn upper_row(b: u32, d: u32) -> Self {
        Interval {
            upper: Some((b, d)),
            lower: None,
        }
    }

    /// `[b2,d2]_2 ⊔ [b1,d1]_1`.
    pub const fn two_row(b2: u32, d2: u32, b1: u32, d1: u32) -> Self {
        Interval {
            upper: Some((b2, d2)),
            lower: Some((b1, d1)),
        }
    }

    /// Whether this is an interval of CL(n) by (4.2).
    pub fn is_valid(&self, n: u32) -> bool {
        let span_ok = |s: Option<(u32, u32)>| match s {
            None => true,
            Some((b, d)) => 1 <= b && b <= d && d <= n,
        };
        if !span_ok(self.upper) || !span_ok(self.lower) {
            return false;
        }
        match (self.upper, self.lower) {
            (None, None) => false,
            (Some((b2, d2)), Some((b1, d1))) => b2 <= b1 && b1 <= d2 && d2 <= d1,
            _ => true,
        }
    }

    fn span(&self, row: u8) -> Option<(u32, u32)> {
        if row == 1 {
            self.lower
        } else {
            self.upper
        }
    }

    /// Whether `v` is in the interval.
    #[inline]
    pub fn contains_vertex(&self, v: Vertex) -> bool {
        matches!(self.span(v.row), Some((b, d)) if b <= v.col && v.col <= d)
    }

    /// Vertices sorted by (row, column).
    pub fn vertices(&self) -> Vec<Vertex> {
        let mut out = Vec::new();
        for row in [1u8, 2] {
            if let Some((b, d)) = self.span(row) {
                for c in b..=d {
                    out.push(Vertex::new(c, row));
                }
            }
        }
        out
    }

    /// The number of vertices.
    pub fn size(&self) -> usize {
        let len = |s: Option<(u32, u32)>| s.map_or(0, |(b, d)| (d - b + 1) as usize);
        len(self.upper) + len(self.lower)
    }

    /// `self ≤ other` in the poset of intervals: every vertex of `self` lies
    /// in `other` (Definition 2.9).
    pub fn leq(&self, other: &Interval) -> bool {
        let inside = |a: Option<(u32, u32)>, b: Option<(u32, u32)>| match (a, b) {
            (None, _) => true,
            (Some(_), None) => false,
            (Some((b0, d0)), Some((b1, d1))) => b1 <= b0 && d0 <= d1,
        };
        inside(self.upper, other.upper) && inside(self.lower, other.lower)
    }

    /// Essential vertices, Definition 3.3: the sources and sinks of the
    /// interval subquiver, sorted by (row, column).
    pub fn essential_vertices(&self) -> Vec<Vertex> {
        let vs = self.vertices();
        let arrow = |u: Vertex, v: Vertex| {
            (u.row == v.row && u.col + 1 == v.col) || (u.col == v.col && u.row + 1 == v.row)
        };
        vs.iter()
            .copied()
            .filter(|&v| {
                let has_in = vs.iter().any(|&u| arrow(u, v));
                let has_out = vs.iter().any(|&u| arrow(v, u));
                !has_in || !has_out
            })
            .collect()
    }

    /// The source-sink course ξss(I) (Example 3.14, Remark 4.9, Figure 13) as
    /// an alternating zigzag course `F(1) → F(2) ← F(3) → …` (Definition
    /// 4.2). The labels are ordered exactly as the Explorer's
    /// `scripts/cl4/ladder.mjs` orders them, so that for CL(4) these are the
    /// 55 `source-sink` courses of `cl4_courses.json`. A fork `t ← s → t'` is
    /// written `s → t ← s → t'` (Example 4.3).
    pub fn ss_course(&self) -> Vec<Vertex> {
        let e = self.essential_vertices(); // sorted by (row, col)
        let hasse = hasse_arrows(&e);
        let sources: Vec<Vertex> = e
            .iter()
            .copied()
            .filter(|&v| !hasse.iter().any(|&(_, t)| t == v))
            .collect();
        let sinks: Vec<Vertex> = e
            .iter()
            .copied()
            .filter(|&v| !hasse.iter().any(|&(s, _)| s == v))
            .collect();
        match (e.len(), sources.len(), sinks.len()) {
            (1, _, _) => vec![e[0]],
            (2, _, _) => vec![sources[0], sinks[0]],
            (3, 2, 1) => vec![sources[0], sinks[0], sources[1]],
            (3, 1, 2) => vec![sources[0], sinks[0], sources[0], sinks[1]],
            (4, 2, 2) => {
                let shared = *sinks
                    .iter()
                    .find(|&&t| sources.iter().all(|&s| s.leq(t)))
                    .expect("a two-row interval has a sink above both sources");
                let other = *sinks.iter().find(|&&t| t != shared).unwrap();
                let only_other = *sources.iter().find(|&&s| s.leq(other)).unwrap();
                let first = *sources.iter().find(|&&s| s != only_other).unwrap();
                vec![first, shared, only_other, other]
            }
            _ => unreachable!("essential set of {self} has an unexpected shape"),
        }
    }

    /// The corner-complete vertices CC(I) of Example 3.13: the vertices of
    /// `I` in a row and in a column that both hold an essential vertex.
    pub fn corner_complete(&self) -> Vec<Vertex> {
        let e = self.essential_vertices();
        self.vertices()
            .into_iter()
            .filter(|v| e.iter().any(|u| u.row == v.row) && e.iter().any(|u| u.col == v.col))
            .collect()
    }
}

impl fmt::Display for Interval {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match (self.upper, self.lower) {
            (Some((b2, d2)), Some((b1, d1))) => write!(f, "[{b2},{d2}]_2 ⊔ [{b1},{d1}]_1"),
            (Some((b, d)), None) => write!(f, "[{b},{d}]_2"),
            (None, Some((b, d))) => write!(f, "[{b},{d}]_1"),
            (None, None) => write!(f, "∅"),
        }
    }
}

/// Hasse quiver on a vertex set (Definition 3.12): `u → v` when `u < v` and no
/// third vertex of the set lies between them.
pub fn hasse_arrows(s: &[Vertex]) -> Vec<(Vertex, Vertex)> {
    let mut arrows = Vec::new();
    for &u in s {
        for &v in s {
            if u == v || !u.leq(v) {
                continue;
            }
            let between = s.iter().any(|&w| w != u && w != v && u.leq(w) && w.leq(v));
            if !between {
                arrows.push((u, v));
            }
        }
    }
    arrows
}

/// All intervals of CL(n) in the order of the Explorer records: one-row lower
/// `[b,d]_1`, one-row upper `[b,d]_2` (each lexicographic in `(b,d)`), then
/// two-row `[b2,d2]_2 ⊔ [b1,d1]_1` lexicographic in `(b2, b1, d2, d1)`.
/// There are `n(n+1) + C(n+3, 4)` of them (55 for n = 4).
pub fn intervals(n: u32) -> Vec<Interval> {
    // Reserved at once, with the count checked wide: on wasm32 a list that
    // cannot be allocated is refused (TOO_LARGE) instead of trapping.
    let mut out = memory_phase::capacity_vec!(interval_count(n), interval_count_wide(n));
    for b in 1..=n {
        for d in b..=n {
            out.push(Interval::lower_row(b, d));
        }
    }
    for b in 1..=n {
        for d in b..=n {
            out.push(Interval::upper_row(b, d));
        }
    }
    for b2 in 1..=n {
        for b1 in b2..=n {
            for d2 in b1..=n {
                for d1 in d2..=n {
                    out.push(Interval::two_row(b2, d2, b1, d1));
                }
            }
        }
    }
    out
}

/// The number of intervals of CL(n): `n(n + 1)` one-row intervals and
/// `C(n + 3, 4)` two-row ones. Call it only for an `n` whose
/// [`interval_count_wide`] has been allocated: on wasm32 a larger count does
/// not fit `usize`.
pub fn interval_count(n: u32) -> usize {
    interval_count_wide(n) as usize
}

/// [`interval_count`] in 64 bits, saturating at `u64::MAX`.
pub fn interval_count_wide(n: u32) -> u64 {
    let n = u128::from(n);
    let count = n * (n + 1) + (n + 3) * (n + 2) / 2 * (n + 1) * n / 12;
    u64::try_from(count).unwrap_or(u64::MAX)
}

/// O(1) position of an interval in [`intervals`].
#[derive(Clone, Debug)]
pub struct IntervalIndex {
    n: u32,
    /// `pair_offset[(b2−1)·n + (b1−1)]`: index of the first two-row interval
    /// with these births.
    pair_offset: Vec<usize>,
}

impl IntervalIndex {
    pub fn new(n: u32) -> Self {
        let nn = n as usize;
        let mut pair_offset = vec![usize::MAX; nn * nn];
        let mut acc = nn * (nn + 1);
        for b2 in 1..=nn {
            for b1 in b2..=nn {
                pair_offset[(b2 - 1) * nn + (b1 - 1)] = acc;
                let m = nn - b1 + 1;
                acc += m * (m + 1) / 2;
            }
        }
        IntervalIndex { n, pair_offset }
    }

    pub fn len(&self) -> usize {
        interval_count(self.n)
    }

    /// Position of a one-row run `(b, d)` among the runs of one row.
    #[inline]
    fn run(&self, b: u32, d: u32) -> usize {
        let (n, b, d) = (self.n as usize, b as usize, d as usize);
        (b - 1) * (2 * n - b + 2) / 2 + (d - b)
    }

    /// Index of `iv` in [`intervals`]. `iv` must be valid for this `n`.
    pub fn index(&self, iv: &Interval) -> usize {
        let n = self.n as usize;
        match (iv.upper, iv.lower) {
            (None, Some((b, d))) => self.run(b, d),
            (Some((b, d)), None) => n * (n + 1) / 2 + self.run(b, d),
            (Some((b2, d2)), Some((b1, d1))) => {
                let (b1u, d2u, d1u) = (b1 as usize, d2 as usize, d1 as usize);
                let base = self.pair_offset[(b2 as usize - 1) * n + (b1u - 1)];
                // (d2, d1) with b1 ≤ d2 ≤ d1 ≤ n, lexicographic.
                let mut off = 0;
                for d in b1u..d2u {
                    off += n - d + 1;
                }
                base + off + (d1u - d2u)
            }
            (None, None) => panic!("the empty set is not an interval"),
        }
    }
}

/// The smallest interval containing a set of vertices — its convex hull
/// (Definition 2.7) — or `None` when the hull is not an interval (the set is
/// empty, or its hull is disconnected).
pub fn hull(n: u32, s: &[Vertex]) -> Option<Interval> {
    if s.is_empty() {
        return None;
    }
    let mut lower: Option<(u32, u32)> = None;
    let mut upper: Option<(u32, u32)> = None;
    for row in [1u8, 2] {
        for col in 1..=n {
            let z = Vertex::new(col, row);
            let above = s.iter().any(|&x| x.leq(z));
            let below = s.iter().any(|&y| z.leq(y));
            if above && below {
                let span = if row == 1 { &mut lower } else { &mut upper };
                *span = Some(match *span {
                    None => (col, col),
                    Some((b, _)) => (b, col),
                });
            }
        }
    }
    let iv = Interval { upper, lower };
    // The hull of a set is convex; it is an interval iff it is connected,
    // which for two contiguous runs is exactly (4.2).
    let contiguous = |row: u8, span: Option<(u32, u32)>| match span {
        None => true,
        Some((b, d)) => (b..=d).all(|c| {
            let z = Vertex::new(c, row);
            s.iter().any(|&x| x.leq(z)) && s.iter().any(|&y| z.leq(y))
        }),
    };
    if !contiguous(1, lower) || !contiguous(2, upper) || !iv.is_valid(n) {
        return None;
    }
    Some(iv)
}

/// `⋁S`: the smallest interval containing every interval of `s`
/// (Definition 3.23). `s` must be non-empty.
pub fn join(n: u32, s: &[Interval]) -> Option<Interval> {
    let vs: Vec<Vertex> = s.iter().flat_map(|iv| iv.vertices()).collect();
    hull(n, &vs)
}

/// `Cov I` (Definition 3.23): the intervals covering `I`. For CL(n) these are
/// exactly the intervals with one more vertex (checked against the
/// definition by brute force in the tests):
///
/// - `[b,d]_1`: `[b−1,d]_1`, `[b,d+1]_1`, and `[b,b]_2 ⊔ [b,d]_1`;
/// - `[b,d]_2`: `[b−1,d]_2`, `[b,d+1]_2`, and `[b,d]_2 ⊔ [d,d]_1`;
/// - `[b2,d2]_2 ⊔ [b1,d1]_1`: lower `b2`, raise `d2` (if `d2 < d1`), lower `b1`
///   (if `b2 < b1`), raise `d1` — whichever stay inside `1..=n`.
pub fn cover(n: u32, iv: &Interval) -> Vec<Interval> {
    let mut out = Vec::with_capacity(4);
    match (iv.upper, iv.lower) {
        (None, Some((b, d))) => {
            if b > 1 {
                out.push(Interval::lower_row(b - 1, d));
            }
            if d < n {
                out.push(Interval::lower_row(b, d + 1));
            }
            out.push(Interval::two_row(b, b, b, d));
        }
        (Some((b, d)), None) => {
            if b > 1 {
                out.push(Interval::upper_row(b - 1, d));
            }
            if d < n {
                out.push(Interval::upper_row(b, d + 1));
            }
            out.push(Interval::two_row(b, d, d, d));
        }
        (Some((b2, d2)), Some((b1, d1))) => {
            if b2 > 1 {
                out.push(Interval::two_row(b2 - 1, d2, b1, d1));
            }
            if d2 < d1 {
                out.push(Interval::two_row(b2, d2 + 1, b1, d1));
            }
            if b2 < b1 {
                out.push(Interval::two_row(b2, d2, b1 - 1, d1));
            }
            if d1 < n {
                out.push(Interval::two_row(b2, d2, b1, d1 + 1));
            }
        }
        (None, None) => {}
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn counts() {
        assert_eq!(intervals(4).len(), 55);
        for n in 1..=9 {
            assert_eq!(intervals(n).len(), interval_count(n), "n = {n}");
            assert!(intervals(n).iter().all(|iv| iv.is_valid(n)));
        }
        // The wide count is exact where usize arithmetic on wasm32 would
        // overflow, and saturates past u64.
        let c4 = |n: u128| n * (n + 1) + (n + 3) * (n + 2) * (n + 1) * n / 24;
        for n in [100u32, 283, 1000, 100_000] {
            assert_eq!(
                u128::from(interval_count_wide(n)),
                c4(u128::from(n)),
                "n = {n}"
            );
        }
        assert_eq!(interval_count_wide(1 << 20), u64::MAX);
        assert_eq!(interval_count_wide(u32::MAX), u64::MAX);
    }

    #[test]
    fn index_is_position() {
        for n in 1..=9 {
            let idx = IntervalIndex::new(n);
            for (i, iv) in intervals(n).iter().enumerate() {
                assert_eq!(idx.index(iv), i, "n={n} {iv}");
            }
        }
    }

    /// Closed forms derived from Definition 3.3 for CL(n).
    #[test]
    fn essential_vertices_closed_form() {
        for n in 1..=7 {
            for iv in intervals(n) {
                let mut want: Vec<Vertex> = match (iv.upper, iv.lower) {
                    (Some((b2, d2)), Some((b1, d1))) => {
                        let mut v = vec![Vertex::new(b1, 1), Vertex::new(d2, 2)];
                        if b2 < b1 {
                            v.push(Vertex::new(b2, 2));
                        }
                        if d1 > d2 {
                            v.push(Vertex::new(d1, 1));
                        }
                        v
                    }
                    (Some((b, d)), None) => vec![Vertex::new(b, 2), Vertex::new(d, 2)],
                    (None, lower) => {
                        let (b, d) = lower.expect("nonempty interval");
                        vec![Vertex::new(b, 1), Vertex::new(d, 1)]
                    }
                };
                want.sort_by_key(|v| (v.row, v.col));
                want.dedup();
                assert_eq!(iv.essential_vertices(), want, "{iv}");
                // Remark 3.4: an interval is the convex hull of E(I).
                assert_eq!(hull(n, &iv.essential_vertices()), Some(iv));
            }
        }
    }

    #[test]
    fn ss_course_is_essential_and_alternating() {
        for n in 1..=7 {
            for iv in intervals(n) {
                let c = iv.ss_course();
                for (i, w) in c.windows(2).enumerate() {
                    if i % 2 == 0 {
                        assert!(w[0].leq(w[1]) && w[0] != w[1], "{iv}: forward step");
                    } else {
                        assert!(w[1].leq(w[0]) && w[0] != w[1], "{iv}: backward step");
                    }
                }
                for v in iv.essential_vertices() {
                    assert!(c.contains(&v), "{iv}: course misses {v}");
                }
                assert!(c.iter().all(|&v| iv.contains_vertex(v)));
            }
        }
    }

    /// Cov I by the definition: J > I with nothing strictly between.
    #[test]
    fn cover_matches_definition() {
        for n in 1..=6 {
            let all = intervals(n);
            for iv in &all {
                let mut want: Vec<Interval> = all
                    .iter()
                    .filter(|j| *j != iv && iv.leq(j))
                    .filter(|j| {
                        !all.iter()
                            .any(|l| l != iv && l != *j && iv.leq(l) && l.leq(j))
                    })
                    .copied()
                    .collect();
                let mut got = cover(n, iv);
                want.sort();
                got.sort();
                assert_eq!(got, want, "n={n} {iv}");
            }
        }
    }

    /// Joins of subsets of a cover are intervals and are least upper bounds.
    #[test]
    fn joins_are_least_upper_bounds() {
        for n in 1..=6 {
            let all = intervals(n);
            for iv in &all {
                let cov = cover(n, iv);
                for mask in 1u32..(1 << cov.len()) {
                    let s: Vec<Interval> = (0..cov.len())
                        .filter(|k| mask >> k & 1 == 1)
                        .map(|k| cov[k])
                        .collect();
                    let j = join(n, &s).expect("join exists");
                    assert!(s.iter().all(|x| x.leq(&j)));
                    for u in &all {
                        if s.iter().all(|x| x.leq(u)) {
                            assert!(j.leq(u), "join of {s:?} is not least");
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn hasse_contracts_omit_transitive_arrows() {
    let [a, b, c, d] = [
        Vertex::new(1, 1),
        Vertex::new(1, 2),
        Vertex::new(2, 1),
        Vertex::new(2, 2),
    ];
    assert_eq!(
        hasse_arrows(&[a, b, c, d]),
        [(a, b), (a, c), (b, d), (c, d)]
    );
    assert_eq!(hasse_arrows(&[a, d]), [(a, d)]);
}
