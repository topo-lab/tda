//! Incremental regular (weighted Delaunay) triangulation in 3D.
//!
//! Bowyer-Watson insertion on a tetrahedral data structure with an infinite
//! vertex, exact predicates (`predicates.rs`) and Simulation of Simplicity on
//! the lifted heights. The insertion semantics follow Geogram's `Delaunay3d`
//! in weighted mode (Bruno Levy, Inria, BSD-3-Clause; see
//! THIRD_PARTY_LICENSES.md):
//!
//! * the first tetrahedron is made of the first four affinely independent
//!   sites in array order;
//! * a site found on a vertex of the tetrahedron that contains it (three or
//!   more zero orientations) is a repeat and is skipped;
//! * a site not in conflict with the tetrahedron that contains it is hidden
//!   (redundant);
//! * the conflict test of a hull facet whose plane contains the site defers
//!   to the finite tetrahedron behind the facet.
//!
//! Input: per site its coordinates and its weight; the lifted height
//! h = |p|^2 - w is exact in every predicate. The priorities of the symbolic
//! perturbation are the site indices (or a given permutation of them), so
//! the result is the regular triangulation of the perturbed input, a
//! function of the input arrays and not of the insertion order (the tests
//! check this on lattices with random insertion orders). One exception:
//! which copy of a repeated position survives depends on the order (the
//! wrapper in `mod.rs` merges repeated positions first, so none reach this
//! module from the library). Every cell is positively oriented in exact
//! arithmetic on the caller's coordinates, so none is flat.

use super::glue::FacePairs;
use super::predicates::{
    collinear3d, orient3d, orient3d_inexact, side4h_filter, side4h_slow, Frame, Lift,
    PredicateStats, Tie,
};

/// The vertex at infinity.
const INF: u32 = u32::MAX;
const NONE: u32 = u32::MAX;

/// Steps of the inexact walk before the exact one takes over.
const INEXACT_WALK_STEPS: u32 = 2_500;

/// TFV[lf]: the facet opposite local vertex lf, ordered so that
/// (lf, TFV[lf][0], TFV[lf][1], TFV[lf][2]) is an even permutation of
/// (0, 1, 2, 3).
const TFV: [[usize; 3]; 4] = [[1, 2, 3], [0, 3, 2], [3, 0, 1], [1, 0, 2]];

/// Counters (diagnostics and tests).
#[derive(Clone, Debug, Default)]
pub(crate) struct Stats {
    pub predicates: PredicateStats,
    pub repeated: u32,
    pub hidden_on_insert: u32,
    pub walk_steps: u64,
    pub walk_fallbacks: u32,
}

/// The finite tetrahedra (vertex ids into the input arrays, each positively
/// oriented) and, per site, whether it is in no tetrahedron.
#[derive(Clone, Debug, Default)]
pub(crate) struct Triangulation3 {
    pub tets: Vec<[u32; 4]>,
    pub hidden: Vec<bool>,
    pub stats: Stats,
}

/// Fewer than four affinely independent sites: no tetrahedron.
#[derive(Debug, PartialEq, Eq)]
pub(crate) struct Flat;

/// A site's coordinates and its approximate height about the frame's
/// centre (`Frame::height`), `[x, y, z, ht]`, aligned so that they never
/// straddle two cache lines.
#[repr(align(32))]
struct Site([f64; 4]);

/// A tetrahedron: its vertices and, opposite each, its neighbour. Aligned so
/// that a record never straddles two cache lines.
#[derive(Clone, Copy)]
#[repr(align(32))]
struct Cell {
    v: [u32; 4],
    n: [u32; 4],
}

struct Tds<'a> {
    /// Per site its coordinates and its approximate height: the four values
    /// the filters read of a site share one cache line.
    site: &'a [Site],
    subsets: Option<&'a super::subset::SubsetSites>,
    /// Per site its weight (read past the filter only).
    w: &'a [f64],
    /// The approximate heights' centre and error bound.
    frame: Frame,
    /// The lifted test's settings (weights, tie rule, exact arithmetic).
    lift: Lift,
    /// Per tetrahedron its vertices and neighbours, one 32-byte record.
    cells: Vec<Cell>,
    alive: Vec<bool>,
    /// Per tetrahedron, the insertion that last visited it: `stamp` if it
    /// is in that insertion's conflict zone, `stamp + 1` if it was found
    /// not in conflict (one array, so a visit reads one cache line).
    mark: Vec<u32>,
    free: Vec<u32>,
    alive_count: usize,
    stamp: u32,
    rng: u32,
    stats: Stats,
    /// Exact-walk steps allowed before the linear scan takes over.
    walk_limit: Option<u64>,
    // Scratch, reused across insertions.
    conflict: Vec<u32>,
    stack: Vec<u32>,
    boundary: Vec<(u32, u8)>,
    pairs: FacePairs,
    scratch: Vec<f64>,
}

impl<'a> Tds<'a> {
    fn new(
        site: &'a [Site],
        w: &'a [f64],
        frame: Frame,
        subsets: Option<&'a super::subset::SubsetSites>,
        lift: Lift,
        walk_limit: Option<u64>,
    ) -> Self {
        let n = site.len();
        Tds {
            site,
            subsets,
            w,
            frame,
            lift,
            cells: memory_phase::capacity_vec!(7 * n, 7u64 * (n) as u64),
            alive: memory_phase::capacity_vec!(7 * n, 7u64 * (n) as u64),
            mark: memory_phase::capacity_vec!(7 * n, 7u64 * (n) as u64),
            free: Vec::new(),
            alive_count: 0,
            stamp: 0,
            rng: 0x2545_f491,
            stats: Stats::default(),
            walk_limit,
            conflict: Vec::new(),
            stack: Vec::new(),
            boundary: Vec::new(),
            pairs: FacePairs::default(),
            scratch: Vec::new(),
        }
    }

    fn new_tet(&mut self, v: [u32; 4]) -> u32 {
        self.alive_count += 1;
        if let Some(t) = self.free.pop() {
            let i = t as usize;
            self.cells[i] = Cell { v, n: [NONE; 4] };
            self.alive[i] = true;
            self.mark[i] = 0;
            t
        } else {
            self.cells.push(Cell { v, n: [NONE; 4] });
            self.alive.push(true);
            self.mark.push(0);
            (self.cells.len() - 1) as u32
        }
    }

    #[inline]
    fn is_virtual(&self, t: u32) -> bool {
        self.cells[t as usize].v.contains(&INF)
    }

    #[inline]
    fn p(&self, v: u32) -> &'a [f64; 3] {
        let site: &'a [f64; 4] = &self.site[v as usize].0;
        site.first_chunk::<3>().expect("three of four")
    }

    fn orient(&self, p: [&[f64; 3]; 4]) -> i32 {
        if let Some(s) = self.subsets {
            // Every point reference in the exact walk comes from self.p:
            // Site is aligned and contains its coordinates at offset zero.
            let base = self.site.as_ptr() as usize;
            let ids =
                p.map(|p| ((p.as_ptr() as usize - base) / std::mem::size_of::<Site>()) as u32);
            s.orient(ids)
        } else {
            orient3d(p[0], p[1], p[2], p[3])
        }
    }

    #[inline]
    fn ht(&self, v: u32) -> f64 {
        self.site[v as usize].0[3]
    }

    #[inline]
    fn next_rand(&mut self) -> u32 {
        // xorshift32 with a fixed seed: the walk is deterministic.
        let mut x = self.rng;
        x ^= x << 13;
        x ^= x >> 17;
        x ^= x << 5;
        self.rng = x;
        x
    }

    fn find_adjacent(&self, t: u32, other: u32) -> usize {
        let n = &self.cells[t as usize].n;
        n.iter()
            .position(|&x| x == other)
            .expect("adjacency is symmetric")
    }

    fn first_finite_from(&self, t: u32) -> u32 {
        let vt = self.cells[t as usize].v;
        for lf in 0..4 {
            if vt[lf] == INF {
                return self.cells[t as usize].n[lf];
            }
        }
        t
    }

    /// The four orientations of p against the faces of t (p replacing each
    /// vertex in turn); for a virtual t only the entry of the infinite
    /// vertex is meaningful.
    fn orientations(&self, t: u32, p: &[f64; 3]) -> [i32; 4] {
        let vt = self.cells[t as usize].v;
        let mut out = [0i32; 4];
        for f in 0..4 {
            let mut pv = [p; 4];
            let mut skip = false;
            for k in 0..4 {
                if k != f {
                    if vt[k] == INF {
                        skip = true;
                    } else {
                        pv[k] = self.p(vt[k]);
                    }
                }
            }
            out[f] = if skip { 0 } else { self.orient(pv) };
        }
        out
    }

    /// Inexact visibility walk with a step budget (structural filtering: it
    /// only picks the start of the exact walk).
    fn locate_inexact(&mut self, p: &[f64; 3], hint: u32, max_steps: u32) -> u32 {
        let mut t = self.first_finite_from(hint);
        let mut prev = NONE;
        let mut steps = 0u32;
        'walk: loop {
            let vt = self.cells[t as usize].v;
            let mut pv = [self.p(vt[0]), self.p(vt[1]), self.p(vt[2]), self.p(vt[3])];
            for f in 0..4 {
                let next = self.cells[t as usize].n[f];
                if next == prev {
                    continue;
                }
                let keep = pv[f];
                pv[f] = p;
                let o = orient3d_inexact(pv[0], pv[1], pv[2], pv[3]);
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

    /// Exact visibility walk from `hint`. Returns the tetrahedron containing
    /// p (finite, closed), or a virtual tetrahedron whose hull facet sees p,
    /// and for a finite one the four orientations of p against its faces.
    ///
    /// The visibility walk terminates in a regular triangulation
    /// (Edelsbrunner's acyclicity theorem); the cap is kept as a guard for
    /// cases outside that theorem's hypotheses (none is known); past `walk_limit` steps
    /// (the number of live tetrahedra, plus slack) a linear scan finds the
    /// answer instead.
    fn locate(&mut self, p: &[f64; 3], hint: u32) -> (u32, [i32; 4]) {
        if self.walk_limit == Some(0) {
            return self.locate_by_scan(p);
        }
        let t = self.locate_inexact(p, hint, INEXACT_WALK_STEPS);
        let limit = self.walk_limit.unwrap_or(self.alive_count as u64 + 1_000);
        self.locate_exact_from(p, t, limit)
    }

    fn locate_exact_from(&mut self, p: &[f64; 3], mut t: u32, limit: u64) -> (u32, [i32; 4]) {
        let mut prev = NONE;
        let mut steps = 0u64;
        'walk: loop {
            let vt = self.cells[t as usize].v;
            let mut pv = [self.p(vt[0]), self.p(vt[1]), self.p(vt[2]), self.p(vt[3])];
            let f0 = (self.next_rand() % 4) as usize;
            // The orientations computed at this tetrahedron, kept for the
            // answer: the same predicate on the same arguments as
            // `orientations`, so the same signs.
            let mut seen = [0i32; 4];
            let mut known = [false; 4];
            for df in 0..4 {
                let f = (f0 + df) % 4;
                let next = self.cells[t as usize].n[f];
                if next == prev {
                    continue;
                }
                let keep = pv[f];
                pv[f] = p;
                let o = self.orient(pv);
                pv[f] = keep;
                seen[f] = o;
                known[f] = true;
                if o < 0 {
                    if self.is_virtual(next) {
                        return (next, [1; 4]);
                    }
                    steps += 1;
                    if steps > limit {
                        return self.locate_by_scan(p);
                    }
                    self.stats.walk_steps += 1;
                    prev = t;
                    t = next;
                    continue 'walk;
                }
            }
            // p is in t (closed). The four orientations, the face we came
            // through included, for the repeated-site test.
            for f in 0..4 {
                if !known[f] {
                    pv[f] = p;
                    seen[f] = self.orient(pv);
                    pv[f] = self.p(vt[f]);
                }
            }
            debug_assert_eq!(seen, self.orientations(t, p));
            return (t, seen);
        }
    }

    /// Point location by a scan of every live tetrahedron: the first finite
    /// one (in slot order) that contains p, else the first virtual one whose
    /// hull facet sees p.
    fn locate_by_scan(&mut self, p: &[f64; 3]) -> (u32, [i32; 4]) {
        self.stats.walk_fallbacks += 1;
        let mut seen_by = NONE;
        for t in 0..self.cells.len() as u32 {
            if !self.alive[t as usize] {
                continue;
            }
            if self.is_virtual(t) {
                if seen_by == NONE {
                    let lf = self.cells[t as usize]
                        .v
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
            "every point is in the hull or sees a hull facet"
        );
        (seen_by, [1; 4])
    }

    /// Is tetrahedron t in conflict with site `pi`?
    fn is_conflict(&mut self, t: u32, pi: u32) -> bool {
        let vt = self.cells[t as usize].v;
        let p = self.p(pi);
        for lf in 0..4 {
            if vt[lf] == INF {
                let mut pv = [p; 4];
                for k in 0..4 {
                    if k != lf {
                        pv[k] = self.p(vt[k]);
                    }
                }
                let o = self.orient(pv);
                if o > 0 {
                    return true;
                }
                if o < 0 {
                    return false;
                }
                // p lies in the plane of the hull facet: defer to the finite
                // tetrahedron behind it (Geogram's rule).
                let t2 = self.cells[t as usize].n[lf];
                if self.mark[t2 as usize] == self.stamp {
                    return true;
                }
                if self.mark[t2 as usize] == self.stamp + 1 {
                    return false;
                }
                return self.is_conflict(t2, pi);
            }
        }
        if let Some(s) = self.subsets {
            return s.side([vt[0], vt[1], vt[2], vt[3], pi]) < 0;
        }
        let p4 = [
            self.p(vt[0]),
            self.p(vt[1]),
            self.p(vt[2]),
            self.p(vt[3]),
            p,
        ];
        let ht = [
            self.ht(vt[0]),
            self.ht(vt[1]),
            self.ht(vt[2]),
            self.ht(vt[3]),
            self.ht(pi),
        ];
        self.stats.predicates.side4h_calls += 1;
        let s = match side4h_filter(p4, ht, self.frame.eh) {
            Some(s) => s,
            None => {
                let ids = [vt[0], vt[1], vt[2], vt[3], pi];
                side4h_slow(
                    p4,
                    ht,
                    ids.map(|v| self.w[v as usize]),
                    ids,
                    &self.frame,
                    self.lift,
                    &mut self.stats.predicates,
                    &mut self.scratch,
                )
            }
        };
        s < 0
    }

    fn create_first_tet(&mut self) -> Result<[u32; 4], Flat> {
        let n = self.site.len() as u32;
        if n < 4 {
            return Err(Flat);
        }
        let iv0 = 0u32;
        let mut iv1 = 1u32;
        while iv1 < n
            && self
                .subsets
                .map_or_else(|| self.p(iv0) == self.p(iv1), |s| s.equal(iv0, iv1))
        {
            iv1 += 1;
        }
        if iv1 == n {
            return Err(Flat);
        }
        let mut iv2 = iv1 + 1;
        while iv2 < n
            && self.subsets.map_or_else(
                || collinear3d(self.p(iv0), self.p(iv1), self.p(iv2)),
                |s| s.collinear([iv0, iv1, iv2]),
            )
        {
            iv2 += 1;
        }
        if iv2 == n {
            return Err(Flat);
        }
        let mut iv3 = iv2 + 1;
        let mut s = 0;
        while iv3 < n {
            s = self.orient([self.p(iv0), self.p(iv1), self.p(iv2), self.p(iv3)]);
            if s != 0 {
                break;
            }
            iv3 += 1;
        }
        if iv3 == n {
            return Err(Flat);
        }
        let (a, b) = if s < 0 { (iv3, iv2) } else { (iv2, iv3) };
        let t0 = self.new_tet([iv0, iv1, a, b]);
        let v0 = self.cells[t0 as usize].v;
        let mut tv = [0u32; 4];
        for f in 0..4 {
            let f0 = v0[TFV[f][2]];
            let f1 = v0[TFV[f][1]];
            let f2 = v0[TFV[f][0]];
            tv[f] = self.new_tet([INF, f0, f1, f2]);
        }
        for f in 0..4 {
            self.cells[tv[f] as usize].n[0] = t0;
            self.cells[t0 as usize].n[f] = tv[f];
        }
        for f in 0..4 {
            self.cells[tv[f] as usize].n[1] = tv[TFV[f][2]];
            self.cells[tv[f] as usize].n[2] = tv[TFV[f][1]];
            self.cells[tv[f] as usize].n[3] = tv[TFV[f][0]];
        }
        Ok([iv0, iv1, a, b])
    }

    /// Inserts site `pi`. Returns a tetrahedron near it (the next hint): a
    /// new one, or the one containing it if the site was a repeat or hidden.
    fn insert(&mut self, pi: u32, hint: u32) -> u32 {
        let p = self.p(pi);
        let (t, orient) = self.locate(p, hint);
        // Even stamps, two marks per insertion.
        self.stamp = self.stamp.wrapping_add(2);
        if self.stamp == 0 {
            // Wrapped: clear the marks once every 2^31 insertions.
            self.mark.iter_mut().for_each(|x| *x = 0);
            self.stamp = 2;
        }
        if !self.is_virtual(t) && orient.iter().filter(|&&o| o == 0).count() >= 3 {
            self.stats.repeated += 1;
            return t;
        }
        if !self.is_conflict(t, pi) {
            self.stats.hidden_on_insert += 1;
            return t;
        }
        // Conflict zone by depth-first search from t.
        let stamp = self.stamp;
        self.conflict.clear();
        self.boundary.clear();
        self.stack.clear();
        self.mark[t as usize] = stamp;
        self.conflict.push(t);
        self.stack.push(t);
        while let Some(c) = self.stack.pop() {
            for lf in 0..4 {
                let t2 = self.cells[c as usize].n[lf];
                let m = self.mark[t2 as usize];
                if m == stamp {
                    continue;
                }
                if m == stamp + 1 {
                    self.boundary.push((c, lf as u8));
                    continue;
                }
                if self.is_conflict(t2, pi) {
                    self.mark[t2 as usize] = stamp;
                    self.conflict.push(t2);
                    self.stack.push(t2);
                } else {
                    self.mark[t2 as usize] = stamp + 1;
                    self.boundary.push((c, lf as u8));
                }
            }
        }
        // Stellate: one new tetrahedron per boundary facet.
        let mut last = NONE;
        let boundary = std::mem::take(&mut self.boundary);
        self.pairs.begin(3 * boundary.len());
        for &(old, lf) in &boundary {
            let lf = lf as usize;
            let vo = self.cells[old as usize].v;
            let f = [vo[TFV[lf][0]], vo[TFV[lf][1]], vo[TFV[lf][2]]];
            let outside = self.cells[old as usize].n[lf];
            let nt = self.new_tet([pi, f[0], f[1], f[2]]);
            self.cells[nt as usize].n[0] = outside;
            let back = self.find_adjacent(outside, old);
            self.cells[outside as usize].n[back] = nt;
            // Face opposite slot k (k = 1..3) is {pi} plus the facet edge
            // without f[k-1]; key it by that edge, and glue it to the other
            // new face with that key.
            for k in 1..4 {
                let (a, b) = match k {
                    1 => (f[1], f[2]),
                    2 => (f[0], f[2]),
                    _ => (f[0], f[1]),
                };
                let (lo, hi) = if a < b { (a, b) } else { (b, a) };
                let key = ((lo as u64) << 32) | hi as u64;
                if let Some((twin, tk)) = self.pairs.add(key, nt, k as u8) {
                    self.cells[nt as usize].n[k] = twin;
                    self.cells[twin as usize].n[tk as usize] = nt;
                }
            }
            last = nt;
        }
        self.boundary = boundary;
        // Recycle the conflict zone.
        for i in 0..self.conflict.len() {
            let c = self.conflict[i];
            self.alive[c as usize] = false;
            self.free.push(c);
        }
        self.alive_count -= self.conflict.len();
        last
    }
}

/// Regular triangulation of `pts` with weights `w`: the lifted heights are
/// h_i = |p_i|^2 - w_i, exactly. Inserts the sites in `order` (a
/// permutation of 0..n; it matters for speed only). Ties are broken by
/// `tie`: with [`Tie::Lower`] the perturbation priorities are the indices
/// into `pts`, with [`Tie::Raise`] the decreasing lexicographic order of
/// the points. With `expansions` false the exact lifted test uses integers
/// (see [`Lift::expansions`]). Every coordinate and weight must be finite
/// and in the range `mod.rs` establishes, and `n < u32::MAX - 1` (the
/// wrapper checks all three).
pub(crate) fn regular_triangulation_3d(
    pts: &[[f64; 3]],
    w: &[f64],
    order: &[u32],
    tie: Tie,
    expansions: bool,
) -> Result<Triangulation3, Flat> {
    build(pts, w, order, tie, expansions, None, None)
}

fn build(
    pts: &[[f64; 3]],
    w: &[f64],
    order: &[u32],
    tie: Tie,
    expansions: bool,
    walk_limit: Option<u64>,
    subsets: Option<&super::subset::SubsetSites>,
) -> Result<Triangulation3, Flat> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(5);
    let n = pts.len();
    debug_assert_eq!(w.len(), n);
    debug_assert_eq!(order.len(), n);
    let weighted = w.first().is_some_and(|&w0| w.iter().any(|&x| x != w0));
    let (frame, ht) = Frame::new(pts, w, weighted);
    let site: Vec<Site> = memory_phase::capacity_collect!(pts
        .iter()
        .zip(&ht)
        .map(|(p, &h)| Site([p[0], p[1], p[2], h])));
    drop(ht);
    let mut tds = Tds::new(
        &site,
        w,
        frame,
        subsets,
        Lift {
            weighted,
            tie,
            expansions,
        },
        walk_limit,
    );
    let first = tds.create_first_tet()?;
    let mut hint = 0u32;
    for &v in order {
        if first.contains(&v) {
            continue;
        }
        hint = tds.insert(v, hint);
    }
    let mut out = Triangulation3 {
        tets: Vec::new(),
        hidden: memory_phase::capacity_repeat!(true, n, (n) as u64),
        stats: Stats::default(),
    };
    for t in 0..tds.cells.len() {
        if tds.alive[t] && !tds.cells[t].v.contains(&INF) {
            let tv = tds.cells[t].v;
            for &x in &tv {
                out.hidden[x as usize] = false;
            }
            out.tets.push(tv);
        }
    }
    out.stats = tds.stats;
    Ok(out)
}

/// The same triangulation with the exact walk capped at `walk_limit` steps
/// (0: every point located by the linear scan alone), for the tests of the
/// scan.
#[cfg(test)]
pub(crate) fn regular_triangulation_3d_walk_limit(
    pts: &[[f64; 3]],
    w: &[f64],
    order: &[u32],
    walk_limit: u64,
) -> Result<Triangulation3, Flat> {
    build(pts, w, order, Tie::Lower, true, Some(walk_limit), None)
}

pub(crate) fn regular_triangulation_subsets(
    pts: &[[f64; 3]],
    order: &[u32],
    sites: &super::subset::SubsetSites,
) -> Result<Triangulation3, Flat> {
    build(
        pts,
        &memory_phase::capacity_repeat!(0.0, pts.len(), (pts.len()) as u64),
        order,
        Tie::Lower,
        true,
        None,
        Some(sites),
    )
}

#[test]
fn walk_and_stamp_contracts() {
    assert!(build(
        &[[0.; 3]; 4],
        &[0.; 4],
        &[0, 1, 2, 3],
        Tie::Lower,
        true,
        None,
        None
    )
    .is_err());
    let pts = [
        [0., 0., 0.],
        [10., 0., 0.],
        [0., 10., 0.],
        [0., 0., 10.],
        [1., 1., 1.],
        [4., 1., 1.],
        [1., 4., 1.],
        [1., 1., 4.],
    ];
    let lift = Lift {
        weighted: false,
        tie: Tie::Lower,
        expansions: true,
    };
    let w = vec![0.; pts.len()];
    let (frame, ht) = Frame::new(&pts, &w, false);
    let sites: Vec<_> = pts
        .iter()
        .zip(ht)
        .map(|(x, h)| Site([x[0], x[1], x[2], h]))
        .collect();
    let mut t = Tds::new(&sites, &w, frame, None, lift, None);
    assert_eq!(t.create_first_tet().unwrap().len(), 4);
    t.stamp = u32::MAX - 1;
    t.mark.fill(2);
    let start = 4;
    // Stale marks at the next stamp must not hide any conflicts.
    let mut hint = 0;
    for i in start..pts.len() {
        hint = t.insert(i as u32, hint);
    }
    assert_eq!(t.stamp, (pts.len() - start) as u32 * 2);
    let query = [0.23, 0.37, 0.41];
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
