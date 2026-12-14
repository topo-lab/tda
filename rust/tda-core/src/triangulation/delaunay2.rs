//! Incremental regular (weighted Delaunay) triangulation in 2D, the planar
//! counterpart of `delaunay3.rs`: Bowyer-Watson insertion on a triangle data
//! structure with an infinite vertex, exact predicates (`predicates2.rs`)
//! and a consistent Simulation of Simplicity on the lifted heights.
//!
//! The insertion semantics follow Geogram's `Delaunay2d` in weighted mode
//! (BSD-3-Clause; see THIRD_PARTY_LICENSES.md):
//! the first triangle is made of the first three non-collinear sites in
//! array order; a site found on a vertex (two zero orientations) is a repeat
//! and is skipped; a site not in conflict with the triangle that contains it
//! is hidden; the conflict test of a hull edge whose line contains the site
//! defers to the finite triangle behind the edge. The tie rule is not
//! Geogram's: Geogram's 2D rule is not a consistent perturbation, this one
//! is (`predicates2.rs` has the proof), so the result is the regular
//! triangulation of the perturbed sites and does not depend on the insertion
//! order (the tests check this on lattices with random orders). The sites
//! are points of space in a plane, triangulated in two of their coordinates
//! with their heights in space (`mod.rs`, `regular_triangulation_coplanar`;
//! planar input is the plane z = 0). Nothing is rounded on the way.

use super::glue::FacePairs;
use super::predicates::{Lift, Tie};
use super::predicates2::{orient2d, orient2d_inexact, side3h_sos, TieRule};

/// The vertex at infinity.
const INF: u32 = u32::MAX;
const NONE: u32 = u32::MAX;

/// Steps of the inexact walk before the exact one takes over.
const INEXACT_WALK_STEPS: u32 = 2_500;

/// Counters (diagnostics and tests).
#[derive(Clone, Debug, Default)]
pub(crate) struct Stats2 {
    pub repeated: u32,
    pub hidden_on_insert: u32,
    pub walk_fallbacks: u32,
}

/// The finite triangles (vertex ids into the input arrays, each positively
/// oriented) and, per site, whether it is in no triangle.
#[derive(Clone, Debug, Default)]
pub(crate) struct Triangulation2 {
    pub tris: Vec<[u32; 3]>,
    pub hidden: Vec<bool>,
    pub stats: Stats2,
}

/// Fewer than three non-collinear sites: no triangle.
#[derive(Debug, PartialEq, Eq)]
pub(crate) struct Flat;

struct Tds<'a> {
    pts: &'a [[f64; 2]],
    /// Per site the point of space (`[x, y, z, w]`) whose height the lifted
    /// test reads; `pts` are two of its coordinates.
    q: &'a [[f64; 4]],
    rule: TieRule,
    lift: Lift,
    v: Vec<[u32; 3]>,
    n: Vec<[u32; 3]>,
    alive: Vec<bool>,
    in_list: Vec<u32>,
    marked: Vec<u32>,
    free: Vec<u32>,
    alive_count: usize,
    stamp: u32,
    rng: u32,
    stats: Stats2,
    walk_limit: Option<u64>,
    conflict: Vec<u32>,
    stack: Vec<u32>,
    boundary: Vec<(u32, u8)>,
    pairs: FacePairs,
}

impl<'a> Tds<'a> {
    fn new(
        pts: &'a [[f64; 2]],
        q: &'a [[f64; 4]],
        rule: TieRule,
        lift: Lift,
        walk_limit: Option<u64>,
    ) -> Self {
        let n = pts.len();
        Tds {
            pts,
            q,
            rule,
            lift,
            v: memory_phase::capacity_vec!(2 * n + 4, 2u64 * (n) as u64 + 4u64),
            n: memory_phase::capacity_vec!(2 * n + 4, 2u64 * (n) as u64 + 4u64),
            alive: memory_phase::capacity_vec!(2 * n + 4, 2u64 * (n) as u64 + 4u64),
            in_list: memory_phase::capacity_vec!(2 * n + 4, 2u64 * (n) as u64 + 4u64),
            marked: memory_phase::capacity_vec!(2 * n + 4, 2u64 * (n) as u64 + 4u64),
            free: Vec::new(),
            alive_count: 0,
            stamp: 0,
            rng: 0x2545_f491,
            stats: Stats2::default(),
            walk_limit,
            conflict: Vec::new(),
            stack: Vec::new(),
            boundary: Vec::new(),
            pairs: FacePairs::default(),
        }
    }

    fn new_tri(&mut self, v: [u32; 3]) -> u32 {
        self.alive_count += 1;
        if let Some(t) = self.free.pop() {
            let i = t as usize;
            self.v[i] = v;
            self.n[i] = [NONE; 3];
            self.alive[i] = true;
            self.in_list[i] = 0;
            self.marked[i] = 0;
            t
        } else {
            self.v.push(v);
            self.n.push([NONE; 3]);
            self.alive.push(true);
            self.in_list.push(0);
            self.marked.push(0);
            (self.v.len() - 1) as u32
        }
    }

    #[inline]
    fn is_virtual(&self, t: u32) -> bool {
        self.v[t as usize].contains(&INF)
    }

    #[inline]
    fn p(&self, v: u32) -> &'a [f64; 2] {
        &self.pts[v as usize]
    }

    #[inline]
    fn next_rand(&mut self) -> u32 {
        let mut x = self.rng;
        x ^= x << 13;
        x ^= x >> 17;
        x ^= x << 5;
        self.rng = x;
        x
    }

    fn first_finite_from(&self, t: u32) -> u32 {
        let vt = self.v[t as usize];
        for lf in 0..3 {
            if vt[lf] == INF {
                return self.n[t as usize][lf];
            }
        }
        t
    }

    /// The three orientations of p against the edges of t (p replacing each
    /// vertex in turn); for a virtual t only the infinite vertex's entry is
    /// meaningful.
    fn orientations(&self, t: u32, p: &[f64; 2]) -> [i32; 3] {
        let vt = self.v[t as usize];
        let mut out = [0i32; 3];
        for f in 0..3 {
            let mut pv = [p; 3];
            let mut skip = false;
            for k in 0..3 {
                if k != f {
                    if vt[k] == INF {
                        skip = true;
                    } else {
                        pv[k] = self.p(vt[k]);
                    }
                }
            }
            out[f] = if skip {
                0
            } else {
                orient2d(pv[0], pv[1], pv[2])
            };
        }
        out
    }

    fn locate_inexact(&mut self, p: &[f64; 2], hint: u32, max_steps: u32) -> u32 {
        let mut t = self.first_finite_from(hint);
        let mut prev = NONE;
        let mut steps = 0u32;
        'walk: loop {
            let vt = self.v[t as usize];
            let mut pv = [self.p(vt[0]), self.p(vt[1]), self.p(vt[2])];
            for f in 0..3 {
                let next = self.n[t as usize][f];
                if next == prev {
                    continue;
                }
                let keep = pv[f];
                pv[f] = p;
                let o = orient2d_inexact(pv[0], pv[1], pv[2]);
                pv[f] = keep;
                if o < 0 {
                    if self.is_virtual(next) {
                        return t;
                    }
                    steps += 1;
                    if steps >= max_steps {
                        return t;
                    }
                    prev = t;
                    t = next;
                    continue 'walk;
                }
            }
            return t;
        }
    }

    /// Exact visibility walk; see `delaunay3.rs` (`Tds::locate`).
    fn locate(&mut self, p: &[f64; 2], hint: u32) -> (u32, [i32; 3]) {
        if self.walk_limit == Some(0) {
            return self.locate_by_scan(p);
        }
        let t = self.locate_inexact(p, hint, INEXACT_WALK_STEPS);
        let limit = self.walk_limit.unwrap_or(self.alive_count as u64 + 1_000);
        self.locate_exact_from(p, t, limit)
    }

    fn locate_exact_from(&mut self, p: &[f64; 2], mut t: u32, limit: u64) -> (u32, [i32; 3]) {
        let mut prev = NONE;
        let mut steps = 0u64;
        'walk: loop {
            let vt = self.v[t as usize];
            let mut pv = [self.p(vt[0]), self.p(vt[1]), self.p(vt[2])];
            let f0 = (self.next_rand() % 3) as usize;
            for df in 0..3 {
                let f = (f0 + df) % 3;
                let next = self.n[t as usize][f];
                if next == prev {
                    continue;
                }
                let keep = pv[f];
                pv[f] = p;
                let o = orient2d(pv[0], pv[1], pv[2]);
                pv[f] = keep;
                if o < 0 {
                    if self.is_virtual(next) {
                        return (next, [1; 3]);
                    }
                    steps += 1;
                    if steps > limit {
                        return self.locate_by_scan(p);
                    }
                    prev = t;
                    t = next;
                    continue 'walk;
                }
            }
            return (t, self.orientations(t, p));
        }
    }

    fn locate_by_scan(&mut self, p: &[f64; 2]) -> (u32, [i32; 3]) {
        self.stats.walk_fallbacks += 1;
        let mut seen_by = NONE;
        for t in 0..self.v.len() as u32 {
            if !self.alive[t as usize] {
                continue;
            }
            if self.is_virtual(t) {
                if seen_by == NONE {
                    let lf = self.v[t as usize]
                        .iter()
                        .position(|&x| x == INF)
                        .unwrap_or(0);
                    if self.orientations(t, p)[lf] > 0 {
                        seen_by = t;
                    }
                }
                continue;
            }
            let o = self.orientations(t, p);
            if o.iter().all(|&s| s >= 0) {
                return (t, o);
            }
        }
        debug_assert_ne!(
            seen_by, NONE,
            "every point is in the hull or sees a hull edge"
        );
        (seen_by, [1; 3])
    }

    fn is_conflict(&mut self, t: u32, pi: u32) -> bool {
        let vt = self.v[t as usize];
        let p = self.p(pi);
        for lf in 0..3 {
            if vt[lf] == INF {
                let mut pv = [p; 3];
                for k in 0..3 {
                    if k != lf {
                        pv[k] = self.p(vt[k]);
                    }
                }
                let o = orient2d(pv[0], pv[1], pv[2]);
                if o > 0 {
                    return true;
                }
                if o < 0 {
                    return false;
                }
                // p lies on the line of the hull edge: defer to the finite
                // triangle behind it (Geogram's rule).
                let t2 = self.n[t as usize][lf];
                if self.in_list[t2 as usize] == self.stamp {
                    return true;
                }
                if self.marked[t2 as usize] == self.stamp {
                    return false;
                }
                return self.is_conflict(t2, pi);
            }
        }
        let q = self.q;
        side3h_sos(
            [self.p(vt[0]), self.p(vt[1]), self.p(vt[2]), p],
            [
                &q[vt[0] as usize],
                &q[vt[1] as usize],
                &q[vt[2] as usize],
                &q[pi as usize],
            ],
            [vt[0], vt[1], vt[2], pi],
            self.rule,
            self.lift,
        ) > 0
    }

    fn create_first_triangle(&mut self) -> Result<[u32; 3], Flat> {
        let n = self.pts.len() as u32;
        if n < 3 {
            return Err(Flat);
        }
        let iv0 = 0u32;
        let mut iv1 = 1u32;
        while iv1 < n && self.p(iv0) == self.p(iv1) {
            iv1 += 1;
        }
        if iv1 == n {
            return Err(Flat);
        }
        let mut iv2 = iv1 + 1;
        let mut s = 0;
        while iv2 < n {
            s = orient2d(self.p(iv0), self.p(iv1), self.p(iv2));
            if s != 0 {
                break;
            }
            iv2 += 1;
        }
        if iv2 == n {
            return Err(Flat);
        }
        if s < 0 {
            std::mem::swap(&mut iv1, &mut iv2);
        }
        let t0 = self.new_tri([iv0, iv1, iv2]);
        let v0 = self.v[t0 as usize];
        // The virtual triangle across edge e (opposite v0[e]) is
        // (INF, v0[e+2], v0[e+1]), as in Geogram.
        let mut tv = [0u32; 3];
        for e in 0..3 {
            tv[e] = self.new_tri([INF, v0[(e + 2) % 3], v0[(e + 1) % 3]]);
        }
        for e in 0..3 {
            self.n[tv[e] as usize][0] = t0;
            self.n[t0 as usize][e] = tv[e];
        }
        for e in 0..3 {
            // tv[e] = (INF, a = v0[e+2], b = v0[e+1]): its edge opposite a is
            // (b, INF), shared with tv[e+2] = (INF, v0[e+1], v0[e]); its edge
            // opposite b is (INF, a), shared with tv[e+1].
            self.n[tv[e] as usize][1] = tv[(e + 2) % 3];
            self.n[tv[e] as usize][2] = tv[(e + 1) % 3];
        }
        Ok([iv0, iv1, iv2])
    }

    fn insert(&mut self, pi: u32, hint: u32) -> u32 {
        let p = self.p(pi);
        let (t, orient) = self.locate(p, hint);
        self.stamp = self.stamp.wrapping_add(1);
        if self.stamp == 0 {
            self.in_list.iter_mut().for_each(|x| *x = 0);
            self.marked.iter_mut().for_each(|x| *x = 0);
            self.stamp = 1;
        }
        if !self.is_virtual(t) && orient.iter().filter(|&&o| o == 0).count() >= 2 {
            self.stats.repeated += 1;
            return t;
        }
        if !self.is_conflict(t, pi) {
            self.stats.hidden_on_insert += 1;
            return t;
        }
        let stamp = self.stamp;
        self.conflict.clear();
        self.boundary.clear();
        self.stack.clear();
        self.in_list[t as usize] = stamp;
        self.conflict.push(t);
        self.stack.push(t);
        while let Some(c) = self.stack.pop() {
            for lf in 0..3 {
                let t2 = self.n[c as usize][lf];
                if self.in_list[t2 as usize] == stamp {
                    continue;
                }
                if self.marked[t2 as usize] == stamp {
                    self.boundary.push((c, lf as u8));
                    continue;
                }
                if self.is_conflict(t2, pi) {
                    self.in_list[t2 as usize] = stamp;
                    self.conflict.push(t2);
                    self.stack.push(t2);
                } else {
                    self.marked[t2 as usize] = stamp;
                    self.boundary.push((c, lf as u8));
                }
            }
        }
        // Stellate: one new triangle (pi, a, b) per boundary edge (a, b),
        // in the old triangle's order.
        let mut last = NONE;
        let boundary = std::mem::take(&mut self.boundary);
        self.pairs.begin(2 * boundary.len());
        for &(old, lf) in &boundary {
            let lf = lf as usize;
            let vo = self.v[old as usize];
            let (a, b) = (vo[(lf + 1) % 3], vo[(lf + 2) % 3]);
            let outside = self.n[old as usize][lf];
            let nt = self.new_tri([pi, a, b]);
            self.n[nt as usize][0] = outside;
            let back = self.n[outside as usize]
                .iter()
                .position(|&x| x == old)
                .expect("adjacency is symmetric");
            self.n[outside as usize][back] = nt;
            // Slot 1 (opposite a) is the edge (b, pi), keyed by b; slot 2
            // (opposite b) is the edge (pi, a), keyed by a. Glue each to the
            // other new edge with its key.
            for (key, k) in [(b, 1usize), (a, 2)] {
                if let Some((twin, tk)) = self.pairs.add(u64::from(key), nt, k as u8) {
                    self.n[nt as usize][k] = twin;
                    self.n[twin as usize][tk as usize] = nt;
                }
            }
            last = nt;
        }
        self.boundary = boundary;
        for i in 0..self.conflict.len() {
            let c = self.conflict[i];
            self.alive[c as usize] = false;
            self.free.push(c);
        }
        self.alive_count -= self.conflict.len();
        last
    }
}

/// Regular triangulation of `pts` (two coordinates of the coplanar sites
/// `q`, `[x, y, z, w]`) with the exact lifted heights h_i = |q_i|^2 - w_i,
/// inserting in `order` (a permutation of 0..n; speed only). The
/// ties are broken by `tie` (priorities: the indices into `pts` for
/// [`Tie::Lower`], the decreasing lexicographic order of the points `q` for
/// [`Tie::Raise`]); with `expansions` false the exact lifted test uses
/// integers. Every coordinate and weight must be finite and in the range
/// `mod.rs` establishes, and `n < u32::MAX - 1` (the wrapper checks all
/// three).
pub(crate) fn regular_triangulation_2d(
    pts: &[[f64; 2]],
    q: &[[f64; 4]],
    order: &[u32],
    tie: Tie,
    expansions: bool,
) -> Result<Triangulation2, Flat> {
    build(pts, q, order, TieRule::Consistent, tie, expansions, None)
}

pub(crate) fn build(
    pts: &[[f64; 2]],
    q: &[[f64; 4]],
    order: &[u32],
    rule: TieRule,
    tie: Tie,
    expansions: bool,
    walk_limit: Option<u64>,
) -> Result<Triangulation2, Flat> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(5);
    let n = pts.len();
    debug_assert_eq!(q.len(), n);
    debug_assert_eq!(order.len(), n);
    let weighted = q.first().is_some_and(|s0| q.iter().any(|s| s[3] != s0[3]));
    let mut tds = Tds::new(
        pts,
        q,
        rule,
        Lift {
            weighted,
            tie,
            expansions,
        },
        walk_limit,
    );
    let first = tds.create_first_triangle()?;
    let mut hint = 0u32;
    for &v in order {
        if first.contains(&v) {
            continue;
        }
        hint = tds.insert(v, hint);
    }
    let mut out = Triangulation2 {
        tris: Vec::new(),
        hidden: memory_phase::capacity_repeat!(true, n, (n) as u64),
        stats: Stats2::default(),
    };
    for t in 0..tds.v.len() {
        if tds.alive[t] && !tds.v[t].contains(&INF) {
            let tv = tds.v[t];
            for &x in &tv {
                out.hidden[x as usize] = false;
            }
            out.tris.push(tv);
        }
    }
    out.stats = tds.stats;
    Ok(out)
}

#[test]
fn walk_and_stamp_contracts() {
    assert!(build(
        &[[0.; 2]; 3],
        &[[0.; 4]; 3],
        &[0, 1, 2],
        TieRule::Consistent,
        Tie::Lower,
        true,
        None
    )
    .is_err());
    let pts = [[0., 0.], [10., 0.], [0., 10.], [1., 1.], [4., 1.], [1., 4.]];
    let lift = Lift {
        weighted: false,
        tie: Tie::Lower,
        expansions: true,
    };
    let q: Vec<_> = pts.iter().map(|x| [x[0], x[1], 0., 0.]).collect();
    let mut t = Tds::new(&pts, &q, TieRule::Consistent, lift, None);
    assert_eq!(t.create_first_triangle().unwrap().len(), 3);
    t.stamp = u32::MAX;
    t.in_list.fill(1);
    t.marked.fill(1);
    let start = 3;
    // Stale marks at the next stamp must not hide any conflicts.
    let mut hint = 0;
    for i in start..pts.len() {
        hint = t.insert(i as u32, hint);
    }
    assert_eq!(t.stamp, (pts.len() - start) as u32);
    let query = [0.23, 0.37];
    let expected = t.locate_by_scan(&query);
    assert!(expected.1.iter().all(|&x| x > 0));
    let scans = t.stats.walk_fallbacks;
    for i in 0..t.alive.len() {
        let h = i as u32;
        if !t.alive[i] || t.is_virtual(h) {
            continue;
        }
        let near = t.locate_inexact(&query, h, 1);
        assert_eq!(t.locate_exact_from(&query, near, 0), expected);
        assert_eq!(t.locate(&query, h), expected);
    }
    assert!(t.stats.walk_fallbacks > scans);
}
