//! Incremental regular (weighted Delaunay) triangulation in 3D.
//!
//! Bowyer-Watson insertion on a tetrahedral data structure with an infinite
//! vertex, exact predicates (`predicates.rs`) and Simulation of Simplicity on
//! the lifted heights. The insertion semantics follow Geogram's `Delaunay3d`
//! in weighted mode (Bruno Levy, Inria, BSD-3-Clause; see
//! THIRD_PARTY_LICENSES.md):
//!
//! * the first tetrahedron is made of the first four affinely independent
//!   sites;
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
//!
//! # The stored planes
//!
//! A site is in conflict with a cell when it lies below the hyperplane
//! through the cell's four lifted vertices, and almost every test of a
//! construction is decided by a wide margin. So a cell keeps that hyperplane
//! ([`plane`]) and a test is one scalar product ([`side`]); only what it
//! leaves undecided goes to `side4h_terms` and to the exact stages. The
//! vertex at infinity is a lifted point straight above: a hull cell's
//! hyperplane is the vertical one through its facet, and the same product
//! tells on which side of the facet the site is.
//!
//! With `a` a finite vertex of the cell, `x` the lifted site minus `a`, `D`
//! the cofactors of the lifted differences `u, v, w` of the other three
//! vertices from `a`, the exact test is the sign of `R = x . D`. The heights
//! are those of [`Frame`], in doubles. They and the coordinates of each axis
//! are multiplied by powers of two that bring them to the size of the widest
//! axis: that changes no sign, and the bound below is as good for a cloud
//! that is thin along an axis as for a ball. Let `g` be the largest `|x| +
//! |y| + |z|` and `k` the largest height of a row, and `eta` a bound on the
//! error of a height difference (`16 u M` in `side4h_terms`'s notation, here
//! `15 u eh`, 5% more). The cofactor of the height is a determinant of
//! coordinate differences with at most 8 rounding factors per monomial and a
//! permanent of at most `g^3`; the other three hold one height each, so their
//! permanents are at most `3 k g^2` and the heights' errors add at most
//! `3 eta g^2`. The stored vector is `D / E` in `f32`, with
//!
//! `E = 2^-23 max |D_i| + g^2 (25 u k + 4 eta + 9 u g)`.
//!
//! The second term covers the errors of `D`, and half of the first the
//! rounding to `f32`, so `|x . (D / E) - R / E| <= sum |x_i|` before the
//! rounding of the product itself (a few `u`, inside the other half) and the
//! error of the site's own height, at most `eta |D_h| / E <= 2^23 eta`:
//! `slack = 2^24 eta` covers it. A computed value beyond `sum |x_i| + slack`
//! has the sign of `R`. If `E` is so small that an underflow could count
//! (below 1e-250), the vector is zero and decides nothing.
//!
//! The sites of [`super::subset`] have coordinates that are rounded
//! themselves: their cells have no planes (zeros, and an infinite `slack`), and
//! every test is [`SubsetSites`]' own.

use super::glue::FacePairs;
use super::predicates::{
    collinear3d, orient3d, side4h_exact, side4h_sign, side4h_terms, Frame, Lift, PredicateStats,
    Tie,
};
use super::subset::SubsetSites;
use crate::lanes::{F64x2, Real};
use crate::Error;

/// The vertex at infinity. The sites are 1..=n, in insertion order. The
/// first vertex of a live cell is a site.
const INF: u32 = 0;

#[cfg(test)]
thread_local! {
    pub(crate) static CELLS_OVERRIDE: core::cell::Cell<Option<usize>> = const { core::cell::Cell::new(None) };
}

/// The most cells: a link holds a cell, or their number for the outside
/// ([`Tds::linked`]), and one of its faces in 32 bits.
fn max_cells() -> usize {
    #[cfg(test)]
    if let Some(most) = CELLS_OVERRIDE.with(|c| c.get()) {
        return most;
    }
    (1 << 30) - 1
}

/// A site is looked for by a walk in doubles of at most so many steps;
const SHORT_WALK: u32 = 32;
/// then around vertices, in at most so many cells ([`Tds::around`]);
const AROUND: usize = 256;
/// then by a walk of at most so many steps, and at last by the exact walk.
const LONG_WALK: u32 = 2_500;

/// The facets around a cavity that [`Tds::glue_few`] takes.
const FEW: usize = 64;

/// Unit roundoff of a double, 2^-53.
const U: f64 = 1.1102230246251565e-16;

/// TFV[lf]: the facet opposite local vertex lf, ordered so that
/// (lf, TFV[lf][0], TFV[lf][1], TFV[lf][2]) is an even permutation of
/// (0, 1, 2, 3).
const TFV: [[usize; 3]; 4] = [[1, 2, 3], [0, 3, 2], [3, 0, 1], [1, 0, 2]];

/// Counters (diagnostics and tests).
#[derive(Clone, Debug, Default)]
pub(crate) struct Stats {
    pub predicates: PredicateStats,
    pub repeated: u32,
    pub walk_fallbacks: u32,
}

/// The finite tetrahedra (vertex ids into the input arrays, each positively
/// oriented) and, per site, whether it is in no tetrahedron.
#[derive(Clone, Debug, Default)]
pub(crate) struct Triangulation3 {
    pub tets: Vec<[u32; 4]>,
    pub hidden: Vec<bool>,
    #[cfg(test)]
    pub stats: Stats,
}

/// A site's coordinates and its approximate height about the frame's
/// centre, each scaled by a power of two: `[x, y, z, h]`, aligned so that they
/// never straddle two cache lines.
#[derive(Clone, Copy)]
#[repr(align(32))]
struct Site([f64; 4]);

/// A tetrahedron: its vertices and, opposite each, the link
/// `neighbour << 2 | the neighbour's face`. Aligned so that a record never
/// straddles two cache lines. An unused slot has the vertex at infinity
/// first.
#[derive(Clone, Copy)]
#[repr(align(32))]
pub(crate) struct Cell {
    pub v: [u32; 4],
    pub n: [u32; 4],
}

impl Cell {
    /// The face opposite the vertex at infinity, if the cell has it.
    #[inline(always)]
    fn hull_face(&self) -> Option<usize> {
        self.v.iter().position(|&v| v == INF)
    }
}

/// What a conflict test reads of a cell: its stored plane, and the insertion
/// that last decided it, `stamp` for a cell of that insertion's cavity,
/// `stamp + 1` for one the exact stages found not in conflict.
#[derive(Clone, Copy)]
struct Test {
    plane: [f32; 4],
    mark: u32,
}

/// A facet around a cavity, outward from a dead cell, and the link to the
/// live cell behind it.
#[derive(Clone, Copy)]
struct Facet {
    v: [u32; 3],
    outside: u32,
}

/// The stored planes of two cells whose rows (the lifted differences of
/// three vertices from the fourth) are `u, v, w`: see the module's proof.
#[inline(always)]
fn plane(u: &[F64x2; 4], v: &[F64x2; 4], w: &[F64x2; 4], eta: f64) -> [F64x2; 4] {
    let minor = |i: usize, j: usize| u[i] * v[j] - u[j] * v[i];
    let (xy, xz, xh) = (minor(0, 1), minor(0, 2), minor(0, 3));
    let (yz, yh, zh) = (minor(1, 2), minor(1, 3), minor(2, 3));
    let dx = (w[2] * yh - w[1] * zh) - w[3] * yz;
    let dy = (w[0] * zh - w[2] * xh) + w[3] * xz;
    let dz = (w[1] * xh - w[0] * yh) - w[3] * xy;
    let dh = (w[0] * yz - w[1] * xz) + w[2] * xy;
    let d = (dx.abs().max(dy.abs())).max(dz.abs().max(dh.abs()));
    let column = |i: usize| u[i].abs().max(v[i].abs()).max(w[i].abs());
    let g = (column(0) + column(1)) + column(2);
    let e = d * F64x2::all(1.1920928955078125e-7) // 2^-23
        + g * g * (F64x2::all(25.0 * U) * column(3) + F64x2::all(4.0 * eta) + F64x2::all(9.0 * U) * g);
    let inverse = e.map(|e| if e > 1e-250 { 1.0 / e } else { 0.0 });
    [dx * inverse, dy * inverse, dz * inverse, dh * inverse]
}

/// The test of site `q` against the plane of a cell with first vertex `a`:
/// a value and its bound. In conflict if the value is below minus the bound,
/// not in conflict if above the bound, undecided otherwise.
#[inline(always)]
fn side(q: &[f64; 4], a: &[f64; 4], plane: &[f32; 4], slack: f64) -> (f64, f64) {
    let x = [q[0] - a[0], q[1] - a[1], q[2] - a[2], q[3] - a[3]];
    let d = [
        f64::from(plane[0]),
        f64::from(plane[1]),
        f64::from(plane[2]),
        f64::from(plane[3]),
    ];
    (
        (x[0] * d[0] + x[2] * d[2]) + (x[1] * d[1] + x[3] * d[3]),
        ((x[0].abs() + x[2].abs()) + (x[1].abs() + x[3].abs())) + slack,
    )
}

/// Where a search in doubles ended.
enum Near {
    /// In a cell certainly in conflict with the site.
    Conflict(u32),
    /// In this finite cell, with nothing certain.
    Unsure(u32),
    /// On its way, in this finite cell.
    Far(u32),
}

/// What contains a site.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Place {
    /// The finite cell that contains it (closed), and whether it is one of
    /// its vertices.
    In(u32, bool),
    /// A hull cell whose facet sees it.
    Beyond(u32),
}

struct Tds<'a> {
    /// The vertex at infinity, then the sites in insertion order.
    site: Vec<Site>,
    /// The caller's points.
    pts: &'a [[f64; 3]],
    /// Per axis, the length of a unit of `site`.
    unit: [f64; 3],
    /// The input index of site `v` is `id[v - 1]`.
    id: &'a [u32],
    subsets: Option<&'a SubsetSites>,
    /// Per input index its weight (read past the filter only).
    w: &'a [f64],
    /// The lifted test's settings (weights, tie rule).
    lift: Lift,
    /// The frame's error bound at the sites' scale of heights.
    eh: f64,
    /// Bound on the error of a difference of two heights.
    eta: f64,
    slack: f64,
    /// The height of the vertex at infinity, about any site.
    far: f64,
    cells: Vec<Cell>,
    test: Vec<Test>,
    /// Slots that both arrays have room for.
    room: usize,
    /// How many each site had needed when they last got more, and that site.
    needed: (f64, f64),
    free: Vec<u32>,
    stamp: u32,
    rng: u32,
    stats: Stats,
    /// Exact-walk steps allowed before the linear scan takes over (tests;
    /// then no walk in doubles comes first).
    walk_limit: Option<u64>,
    // Scratch, reused across insertions.
    /// The cavity's cells, each as `cell << 2 | the face it was reached by`.
    dead: Vec<u32>,
    /// The facets around the cavity, `dead cell << 2 | face`.
    rim: Vec<u32>,
    /// Faces of the cavity whose neighbours the stored planes leave undecided.
    undecided: Vec<u32>,
    facets: Vec<Facet>,
    slots: Vec<u32>,
    /// Per vertex, its name in [`Tds::glue_few`].
    name: Vec<u32>,
    /// Per directed edge of two such names, the new face on it: a row of 256
    /// for each name that a cavity has needed.
    twin: Vec<u8>,
    pairs: FacePairs,
}

impl<'a> Tds<'a> {
    fn new(
        pts: &'a [[f64; 3]],
        w: &'a [f64],
        order: &'a [u32],
        tie: Tie,
        subsets: Option<&'a SubsetSites>,
    ) -> Self {
        let n = pts.len();
        let weighted = w.first().is_some_and(|&w0| w.iter().any(|&x| x != w0));
        let (frame, ht) = Frame::new(pts, w, weighted);
        let mut extent = [0.0f64; 3];
        for p in pts {
            for d in 0..3 {
                extent[d] = extent[d].max((p[d] - frame.c0[d]).abs());
            }
        }
        // Every axis and the heights to the size of the widest axis: no
        // product of the planes overflows, and the terms of their bound count
        // alike.
        let widest = extent[0].max(extent[1]).max(extent[2]);
        let to_widest = |size: f64| {
            if size > 0.0 && widest > 0.0 {
                let k = super::exponent(widest) - super::exponent(size);
                super::times_pow2(1.0, k.clamp(-1000, 1000))
            } else {
                1.0
            }
        };
        let axis = extent.map(to_widest);
        let scale = to_widest(frame.eh / 1.125);
        let mut site = memory_phase::capacity_vec!(n + 1, n as u64 + 1);
        site.push(Site([0.0; 4]));
        site.extend(order.iter().map(|&i| {
            let p = pts[i as usize];
            let h = ht[i as usize] * scale;
            Site([p[0] * axis[0], p[1] * axis[1], p[2] * axis[2], h])
        }));
        drop(ht);
        let eh = frame.eh * scale;
        let eta = 15.0 * U * eh;
        // Room for a quarter of the sites; then more is known.
        let some = n.min((n / 4).max(64));
        let room = (7 * some).max(FEW);
        Tds {
            site,
            pts,
            unit: axis.map(|x| 1.0 / x),
            id: order,
            subsets,
            w,
            lift: Lift { weighted, tie },
            eh,
            eta,
            slack: if subsets.is_some() {
                f64::INFINITY
            } else {
                16_777_216.0 * eta // 2^24
            },
            far: 2.0 * widest,
            cells: memory_phase::capacity_vec!(room, (7 * some as u64).max(FEW as u64)),
            test: memory_phase::capacity_vec!(room, (7 * some as u64).max(FEW as u64)),
            room: room.min(max_cells()),
            needed: (f64::INFINITY, 0.0),
            free: Vec::new(),
            stamp: 0,
            rng: 0x2545_f491,
            stats: Stats::default(),
            walk_limit: None,
            dead: Vec::new(),
            rim: Vec::new(),
            undecided: Vec::new(),
            facets: Vec::new(),
            slots: Vec::new(),
            name: memory_phase::capacity_repeat!(0, n + 1, n as u64 + 1),
            twin: Vec::new(),
            pairs: FacePairs::default(),
        }
    }

    /// The number of a slot added at the end, for a cell of site `p`.
    #[inline]
    fn new_slot(&mut self, p: u32) -> Result<u32, Error> {
        if self.cells.len() == self.room {
            self.more_room(p)?;
        }
        self.cells.push(Cell {
            v: [INF; 4],
            n: [0; 4],
        });
        self.test.push(Test {
            plane: [0.0; 4],
            mark: 0,
        });
        Ok(self.cells.len() as u32 - 1)
    }

    /// Room for as many more slots as the sites after `p` seem to need, and a
    /// quarter. The sites come in random rounds: how many each has needed so
    /// far, and how much that has risen since the last time, tells what the
    /// others will. A guess that is too low is made again; one that is too
    /// high takes no more than 7 slots per site, or twice those in use.
    #[cold]
    fn more_room(&mut self, p: u32) -> Result<(), Error> {
        let (len, most) = (self.cells.len(), max_cells());
        if len >= most {
            return Err(Error::TooLarge(format!(
                "regular_triangulation_3d: more than {most} tetrahedra"
            )));
        }
        let (used, site, sites) = (len as f64, f64::from(p), self.id.len() as f64);
        let each = used / site;
        let (before, then) = std::mem::replace(&mut self.needed, (each, site));
        let rise = ((each - before) / (site - then + 1.0)).max(0.0);
        let guess = 1.25 * (sites - site) * (each + sites * rise);
        let more = guess
            .min((7.0 * sites).max(2.0 * used) - used)
            .max(used / 8.0 + FEW as f64) as u64;
        memory_phase::capacity_reserve!(self.cells, more as usize, more, reserve_exact);
        memory_phase::capacity_reserve!(self.test, more as usize, more, reserve_exact);
        self.room = (len + more as usize).min(most);
        Ok(())
    }

    /// A site's scaled coordinates: orientations have the same signs in them.
    #[inline]
    fn point(&self, v: u32) -> &[f64; 3] {
        let site: &[f64; 4] = &self.site[v as usize].0;
        site.first_chunk::<3>().expect("three of four")
    }

    /// The input indices of sites.
    #[inline]
    fn ids<const N: usize>(&self, v: [u32; N]) -> [u32; N] {
        v.map(|v| self.id[v as usize - 1])
    }

    fn orient(&self, v: [u32; 4]) -> i32 {
        if let Some(s) = self.subsets {
            return s.orient(self.ids(v));
        }
        let p = v.map(|v| self.point(v));
        orient3d(p[0], p[1], p[2], p[3])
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

    /// The face of a cell opposite the vertex at infinity, if it has it.
    #[inline(always)]
    fn hull_face(&self, t: u32) -> Option<usize> {
        self.cells[t as usize].hull_face()
    }

    /// The cell itself if it is finite, else the finite cell behind its
    /// hull facet.
    #[inline]
    fn finite(&self, t: u32) -> u32 {
        match self.hull_face(t) {
            Some(f) => self.cells[t as usize].n[f] >> 2,
            None => t,
        }
    }

    /// A search in doubles for a cell in conflict with site `q`. It only
    /// finds a start, so nothing depends on its signs except the certain
    /// conflict.
    #[inline(always)]
    fn near(&mut self, q: &[f64; 4], hint: u32) -> Near {
        match self.walk(q, hint, SHORT_WALK) {
            Near::Far(t) => self.further(q, [hint, t]),
            near => near,
        }
    }

    #[cold]
    #[inline(never)]
    fn further(&mut self, q: &[f64; 4], from: [u32; 2]) -> Near {
        match self.around(q, from) {
            Near::Far(t) => self.walk(q, t, LONG_WALK),
            near => near,
        }
    }

    /// A walk of at most `steps` steps towards site `q` from a cell: across
    /// the face that sees it best, until a stored plane says that the cell is
    /// in conflict.
    #[inline(never)]
    fn walk(&self, q: &[f64; 4], from: u32, steps: u32) -> Near {
        let mut t = self.finite(from);
        let mut inside = t;
        for _ in 0..steps {
            let cell = &self.cells[t as usize];
            let corner = |i: usize| &self.site[cell.v[i] as usize].0;
            let (r, b) = side(q, corner(0), &self.test[t as usize].plane, self.slack);
            if r < -b {
                return Near::Conflict(t);
            }
            if cell.v[1] == INF || cell.v[2] == INF || cell.v[3] == INF {
                return Near::Unsure(inside);
            }
            inside = t;
            let row = |i: usize| {
                let s = corner(i);
                [s[0] - q[0], s[1] - q[1], s[2] - q[2]]
            };
            let cross = |a: &[f64; 3], b: &[f64; 3]| {
                [
                    a[1] * b[2] - a[2] * b[1],
                    a[2] * b[0] - a[0] * b[2],
                    a[0] * b[1] - a[1] * b[0],
                ]
            };
            let dot = |a: &[f64; 3], b: &[f64; 3]| (a[0] * b[0] + a[1] * b[1]) + a[2] * b[2];
            let (a0, a1, a2, a3) = (row(0), row(1), row(2), row(3));
            let (c01, c23) = (cross(&a0, &a1), cross(&a2, &a3));
            // The orientations with q in place of each vertex in turn.
            let o = [
                dot(&a1, &c23),
                -dot(&a0, &c23),
                dot(&a3, &c01),
                -dot(&a2, &c01),
            ];
            let (mut least, mut f) = (o[0], 0);
            for i in 1..4 {
                f = if o[i] < least { i } else { f };
                least = if o[i] < least { o[i] } else { least };
            }
            if least >= 0.0 {
                return Near::Unsure(inside);
            }
            t = cell.n[f] >> 2;
        }
        Near::Far(inside)
    }

    /// A search around vertices, for the sites that a short walk does not
    /// reach: on a cylinder or a cone hundreds of long cells lie between two
    /// sites next to each other.
    ///
    /// It looks at the cells around the vertex of the cells `from` that is
    /// nearest to `q`, then around the nearest of its neighbours, and so on
    /// while these are nearer. When none is, `q` lies in the Voronoi cell of
    /// the vertex and will be its neighbour, so one of the cells around it is
    /// in conflict (without weights). The walk goes on from there if that is
    /// not certain, or if the vertices have too many cells.
    fn around(&mut self, q: &[f64; 4], from: [u32; 2]) -> Near {
        // The nearest vertex so far: its square distance, itself, a cell of it.
        let unit = self.unit;
        let nearer = |site: &[Site], near: (f64, u32, u32), v: u32, t: u32| {
            let s = &site[v as usize].0;
            let d = [0, 1, 2].map(|k| (s[k] - q[k]) * unit[k]);
            let d = (d[0] * d[0] + d[1] * d[1]) + d[2] * d[2];
            if v != INF && d < near.0 {
                (d, v, t)
            } else {
                near
            }
        };
        let mut near = (f64::INFINITY, INF, 0);
        for t in from {
            for v in self.cells[t as usize].v {
                near = nearer(&self.site, near, v, t);
            }
        }
        let mut left = AROUND;
        loop {
            let (least, v, start) = near;
            near.0 = f64::INFINITY;
            self.next_stamp();
            self.test[start as usize].mark = self.stamp;
            self.slots.clear();
            self.slots.push(start);
            let mut head = 0;
            while let Some(&t) = self.slots.get(head) {
                if left == 0 {
                    return Near::Far(self.finite(start));
                }
                (head, left) = (head + 1, left - 1);
                let cell = self.cells[t as usize];
                let a = &self.site[cell.v[0] as usize].0;
                let (r, b) = side(q, a, &self.test[t as usize].plane, self.slack);
                if r < -b {
                    return Near::Conflict(t);
                }
                for (u, link) in cell.v.into_iter().zip(cell.n) {
                    // The face opposite `v` leads away from it.
                    if u == v {
                        continue;
                    }
                    near = nearer(&self.site, near, u, t);
                    let next = &mut self.test[(link >> 2) as usize];
                    if next.mark != self.stamp {
                        next.mark = self.stamp;
                        self.slots.push(link >> 2);
                    }
                }
            }
            if near.0 >= least {
                return Near::Far(self.finite(near.2));
            }
        }
    }

    /// Exact visibility walk from the finite cell `t` to site `p`.
    ///
    /// The visibility walk terminates in a regular triangulation
    /// (Edelsbrunner's acyclicity theorem); the cap is kept as a guard for
    /// cases outside that theorem's hypotheses (none is known); past
    /// `walk_limit` steps (the number of cells, plus slack) a linear scan
    /// finds the answer instead.
    fn locate(&mut self, p: u32, mut t: u32) -> Place {
        let limit = self.walk_limit.unwrap_or(self.cells.len() as u64 + 1_000);
        let mut steps = 0u64;
        'walk: while steps < limit {
            let cell = self.cells[t as usize];
            let first = (self.next_rand() % 4) as usize;
            let mut zeros = 0;
            for i in 0..4 {
                let f = (first + i) % 4;
                let mut v = cell.v;
                v[f] = p;
                let o = self.orient(v);
                if o < 0 {
                    let next = cell.n[f] >> 2;
                    if self.hull_face(next).is_some() {
                        return Place::Beyond(next);
                    }
                    steps += 1;
                    t = next;
                    continue 'walk;
                }
                zeros += usize::from(o == 0);
            }
            return Place::In(t, zeros >= 3);
        }
        self.locate_by_scan(p)
    }

    /// Point location by a scan of every live cell: the first finite one (in
    /// slot order) that contains the site, else the first hull cell whose
    /// facet sees it.
    fn locate_by_scan(&mut self, p: u32) -> Place {
        self.stats.walk_fallbacks += 1;
        let mut beyond = None;
        for t in 0..self.cells.len() as u32 {
            let v = self.cells[t as usize].v;
            if v[0] == INF {
                continue;
            }
            let with = |f: usize| {
                let mut v = v;
                v[f] = p;
                self.orient(v)
            };
            if let Some(f) = self.hull_face(t) {
                if beyond.is_none() && with(f) > 0 {
                    beyond = Some(t);
                }
                continue;
            }
            let o = [with(0), with(1), with(2), with(3)];
            if o.iter().all(|&s| s >= 0) {
                return Place::In(t, o.iter().filter(|&&s| s == 0).count() >= 3);
            }
        }
        Place::Beyond(beyond.expect("every point is in the hull or sees a hull facet"))
    }

    /// Is cell `t` in conflict with site `p`? Exact, ties included.
    fn conflict(&mut self, t: u32, p: u32) -> bool {
        if self.subsets.is_none() && self.hull_face(t).is_none() {
            self.stats.predicates.side4h_calls += 1;
            if let Some(s) = side4h_sign(self.terms([t; 2], p).map(|x| x.0[0])) {
                return s < 0;
            }
        }
        self.conflict_exact(t, p)
    }

    /// The filter's terms for the conflict tests of two finite cells with site
    /// `p`. (Out of line: written to memory, they are computed two at a time.)
    #[inline(never)]
    fn terms(&self, t: [u32; 2], p: u32) -> [F64x2; 4] {
        let site = |v: u32| &self.site[v as usize].0;
        let v = t.map(|t| self.cells[t as usize].v);
        let (a, b) = (site(v[0][0]), site(v[1][0]));
        let row = |v: u32, w: u32| {
            let (s, t) = (site(v), site(w));
            [
                F64x2([s[0], t[0]]) - F64x2([a[0], b[0]]),
                F64x2([s[1], t[1]]) - F64x2([a[1], b[1]]),
                F64x2([s[2], t[2]]) - F64x2([a[2], b[2]]),
                F64x2([a[3], b[3]]) - F64x2([s[3], t[3]]),
            ]
        };
        let rows = [
            row(v[0][1], v[1][1]),
            row(v[0][2], v[1][2]),
            row(v[0][3], v[1][3]),
            row(p, p),
        ];
        side4h_terms(&rows, &rows.map(|a| a[3].abs() + F64x2::all(self.eh)))
    }

    /// [`Tds::conflict`] where the filter in doubles does not decide.
    fn conflict_exact(&mut self, t: u32, p: u32) -> bool {
        let v = self.cells[t as usize].v;
        if let Some(f) = self.hull_face(t) {
            let mut v = v;
            v[f] = p;
            let o = self.orient(v);
            if o != 0 {
                return o > 0;
            }
            // p lies in the plane of the hull facet: defer to the finite
            // tetrahedron behind it (Geogram's rule).
            let behind = self.cells[t as usize].n[f] >> 2;
            let mark = self.test[behind as usize].mark;
            if mark == self.stamp {
                return true;
            }
            if mark == self.stamp + 1 {
                return false;
            }
            return self.conflict(behind, p);
        }
        let ids = self.ids([v[0], v[1], v[2], v[3], p]);
        if let Some(s) = self.subsets {
            return s.side(ids) < 0;
        }
        // The exact heights are those of the caller's coordinates.
        let points = ids.map(|i| &self.pts[i as usize]);
        let w = ids.map(|i| self.w[i as usize]);
        side4h_exact(points, &w, &ids, self.lift, &mut self.stats.predicates) < 0
    }

    /// The first tetrahedron and the four hull cells around it: `None` if
    /// the sites are affinely dependent. Any four independent sites would do;
    /// it takes the first of the input, not of the insertion order. A few
    /// points that hide the others, listed first (a frame) or beside points
    /// on a line, are then there from the start, where random samples may
    /// miss them for long.
    fn first_cells(&mut self) -> Result<Option<[u32; 4]>, Error> {
        let n = self.pts.len() as u32;
        let p = |i: u32| &self.pts[i as usize];
        let equal = |b: u32| match self.subsets {
            Some(s) => s.equal(0, b),
            None => p(0) == p(b),
        };
        let Some(b) = (1..n).find(|&b| !equal(b)) else {
            return Ok(None);
        };
        let collinear = |c: u32| match self.subsets {
            Some(s) => s.collinear([0, b, c]),
            None => collinear3d(p(0), p(b), p(c)),
        };
        let Some(c) = (b + 1..n).find(|&c| !collinear(c)) else {
            return Ok(None);
        };
        let sign = |d: u32| match self.subsets {
            Some(s) => s.orient([0, b, c, d]),
            None => orient3d(p(0), p(b), p(c), p(d)),
        };
        let Some((d, s)) = (c + 1..n).map(|d| (d, sign(d))).find(|&(_, s)| s != 0) else {
            return Ok(None);
        };
        let v = if s < 0 { [0, b, d, c] } else { [0, b, c, d] };
        let site = |i: u32| self.id.iter().position(|&x| x == i).map(|v| v as u32 + 1);
        let v = v.map(|i| site(i).expect("every site is in the order"));
        // Cell 1 + f is beyond face f of cell 0. Its vertices are those of
        // that face in reverse and, second, the vertex at infinity: `at(f)`
        // names them by their place in cell 0.
        let at = |f: usize| [TFV[f][2], 4, TFV[f][0], TFV[f][1]];
        self.new_slot(1)?;
        self.cells[0] = Cell {
            v,
            n: std::array::from_fn(|f| (1 + f as u32) << 2 | 1),
        };
        for f in 0..4 {
            self.new_slot(1)?;
            self.cells[1 + f] = Cell {
                v: at(f).map(|g| if g == 4 { INF } else { v[g] }),
                n: at(f).map(|g| {
                    let back = |g: usize| at(g).iter().position(|&x| x == f);
                    if g == 4 {
                        f as u32
                    } else {
                        (1 + g as u32) << 2 | back(g).expect("two facets share an edge") as u32
                    }
                }),
            };
        }
        for t in 0..5 {
            let v = self.cells[t].v;
            let a = self.site[v[0] as usize].0;
            let row = |i: usize| self.row(v[i], &a).map(F64x2::all);
            let p = plane(&row(1), &row(2), &row(3), self.eta);
            self.test[t].plane = p.map(|x| x.0[0] as f32);
        }
        Ok(Some(v))
    }

    /// The lifted vertex `v` about the lifted site `a`.
    #[inline(always)]
    fn row(&self, v: u32, a: &[f64; 4]) -> [f64; 4] {
        if v == INF {
            return [0.0, 0.0, 0.0, self.far];
        }
        let s = &self.site[v as usize].0;
        [s[0] - a[0], s[1] - a[1], s[2] - a[2], s[3] - a[3]]
    }

    /// New marks for an insertion or for the cells around a vertex: even
    /// stamps, two marks each.
    #[inline(always)]
    fn next_stamp(&mut self) {
        self.stamp = self.stamp.wrapping_add(2);
        if self.stamp == 0 {
            // Wrapped: clear the marks once every 2^31 stamps.
            self.test.iter_mut().for_each(|t| t.mark = 0);
            self.stamp = 2;
        }
    }

    /// Inserts site `p`. Returns a cell near it (the next hint): a new one,
    /// or the one containing it if the site was a repeat or hidden.
    fn insert(&mut self, p: u32, hint: u32) -> Result<u32, Error> {
        let q = self.site[p as usize].0;
        let near = if self.walk_limit.is_none() {
            self.near(&q, hint)
        } else {
            Near::Unsure(self.finite(hint))
        };
        self.next_stamp();
        let t = match near {
            Near::Conflict(t) => t,
            Near::Unsure(t) | Near::Far(t) => match self.locate(p, t) {
                Place::In(t, true) => {
                    self.stats.repeated += 1;
                    return Ok(t);
                }
                Place::In(t, _) | Place::Beyond(t) => {
                    if !self.conflict(t, p) {
                        return Ok(t);
                    }
                    t
                }
            },
        };
        self.cavity(&q, p, t);
        self.star(&q, p)
    }

    /// The cells in conflict with `p`, from one of them, `t`: into `dead`,
    /// and the facets around them into `rim`.
    #[inline(always)]
    fn cavity(&mut self, q: &[f64; 4], p: u32, t: u32) {
        let stamp = self.stamp;
        self.test[t as usize].mark = stamp;
        self.dead.clear();
        self.dead.push(t << 2);
        self.rim.clear();
        if self.subsets.is_some() {
            return self.cavity_of_subset(p);
        }
        // Every cell of the zone is looked at through its three faces other
        // than the one it was reached by: the first cell has none such, and
        // its face 0 comes first.
        self.look(q, 0, 0);
        let mut head = 0;
        loop {
            while head < self.dead.len() {
                head = self.look(q, head, 1);
            }
            if self.undecided.is_empty() {
                return;
            }
            self.settle(p);
        }
    }

    /// [`Tds::cavity`] for a subset site: there are no planes to ask first.
    fn cavity_of_subset(&mut self, p: u32) {
        self.place(self.dead[0], p, None);
        let mut head = 0;
        while let Some(&from) = self.dead.get(head) {
            head += 1;
            for j in 1..4 {
                self.place((from & !3) | (from.wrapping_add(j) & 3), p, None);
            }
        }
    }

    /// Settles the faces that the stored planes leave undecided: two at a time
    /// by the filter in doubles, whose bound follows every product, and what
    /// it leaves by the exact stages.
    #[inline(never)]
    fn settle(&mut self, p: u32) {
        let faces = std::mem::take(&mut self.undecided);
        let mut waiting = None;
        for &face in &faces {
            let t = self.behind(face) >> 2;
            // (Even stamps: also true for the mark `stamp + 1`.)
            let known = self.test[t as usize].mark & !1 == self.stamp;
            if known || self.hull_face(t).is_some() {
                self.place(face, p, None);
            } else if let Some((other, u)) = waiting.take() {
                self.stats.predicates.side4h_calls += 2;
                let terms = self.terms([u, t], p);
                self.place(other, p, side4h_sign(terms.map(|x| x.0[0])));
                self.place(face, p, side4h_sign(terms.map(|x| x.0[1])));
            } else {
                waiting = Some((face, t));
            }
        }
        if let Some((face, t)) = waiting {
            self.stats.predicates.side4h_calls += 1;
            let terms = self.terms([t; 2], p);
            self.place(face, p, side4h_sign(terms.map(|x| x.0[0])));
        }
        self.undecided = faces;
        self.undecided.clear();
    }

    /// The link through a face `cell << 2 | face`.
    #[inline(always)]
    fn behind(&self, face: u32) -> u32 {
        self.cells[(face >> 2) as usize].n[(face & 3) as usize]
    }

    /// Puts the cell behind a face of the cavity into it, or the face into the
    /// rim: as the cell is marked, else by the sign of its test with site `p`,
    /// or exactly if there is none.
    #[inline(always)]
    fn place(&mut self, face: u32, p: u32, sign: Option<i32>) {
        let link = self.behind(face);
        let t = link >> 2;
        let mark = self.test[t as usize].mark;
        if mark == self.stamp {
            return;
        }
        let conflict = mark != self.stamp + 1
            && match sign {
                Some(s) => s < 0,
                None => self.conflict_exact(t, p),
            };
        if conflict {
            self.test[t as usize].mark = self.stamp;
            self.dead.push(link);
        } else {
            self.test[t as usize].mark = self.stamp + 1;
            self.rim.push(face);
        }
    }

    /// Looks through the faces of the cavity's cells from the `head`-th on:
    /// `first` 1, every face but the one the cell was reached by, until no
    /// cell is left; `first` 0, that face alone, of one cell. Returns the
    /// number of cells done. What the stored planes decide goes to `dead` or
    /// `rim`, the rest to `undecided`.
    #[inline(always)]
    fn look(&mut self, q: &[f64; 4], mut head: usize, first: u32) -> usize {
        let stamp = self.stamp;
        let (cells, site, slack) = (&self.cells[..], &self.site[..], self.slack);
        let test = &mut self.test[..];
        let (mut nd, mut nr) = (self.dead.len(), self.rim.len());
        while head < nd {
            // Written at the end and counted if it belongs there: no branch
            // on the outcome of a test.
            if self.dead.len() < nd + 4 {
                self.dead.resize(2 * nd + FEW, 0);
            }
            if self.rim.len() < nr + 4 {
                self.rim.resize(2 * nr + FEW, 0);
            }
            let (dead, rim) = (&mut self.dead[..], &mut self.rim[..]);
            let from = dead[head];
            head += 1;
            let links = &cells[(from >> 2) as usize].n;
            for j in if first == 0 { 0..1 } else { 1..4 } {
                let face = (from & !3) | (from.wrapping_add(j) & 3);
                let link = links[(face & 3) as usize];
                let t = (link >> 2) as usize;
                let a = &site[cells[t].v[0] as usize].0;
                let test = &mut test[t];
                let (r, b) = side(q, a, &test.plane, slack);
                let new = test.mark != stamp;
                let conflict = (r < -b) & new;
                let clear = (r > b) & new;
                test.mark = if conflict { stamp } else { test.mark };
                dead[nd] = link;
                nd += usize::from(conflict);
                rim[nr] = face;
                nr += usize::from(clear);
                if new & !(conflict | clear) {
                    self.undecided.push(face);
                }
            }
            if first == 0 {
                break;
            }
        }
        self.dead.truncate(nd);
        self.rim.truncate(nr);
        head
    }

    /// Replaces the cavity by the cells from `p` to the facets around it;
    /// returns one of them.
    #[inline(always)]
    fn star(&mut self, q: &[f64; 4], p: u32) -> Result<u32, Error> {
        let mut hull = false;
        self.facets.clear();
        self.facets.extend(self.rim.iter().map(|&r| {
            let cell = &self.cells[(r >> 2) as usize];
            let f = &TFV[(r & 3) as usize];
            let v = [cell.v[f[0] & 3], cell.v[f[1] & 3], cell.v[f[2] & 3]];
            hull |= (v[0] == INF) | (v[1] == INF) | (v[2] == INF);
            Facet {
                v,
                outside: cell.n[(r & 3) as usize],
            }
        }));
        // The new cells take the slots of the dead ones first.
        let new = self.facets.len();
        self.slots.clear();
        self.slots
            .extend(self.dead.iter().take(new).map(|&d| d >> 2));
        for &d in self.dead.iter().skip(new) {
            self.cells[(d >> 2) as usize].v = [INF; 4];
            self.free.push(d >> 2);
        }
        while self.slots.len() < new {
            let t = match self.free.pop() {
                Some(t) => t,
                None => self.new_slot(p)?,
            };
            self.slots.push(t);
        }
        if new <= FEW {
            self.glue_few(p);
        } else {
            self.glue_many(p);
        }
        if self.subsets.is_none() {
            if hull {
                self.planes::<true>(q);
            } else {
                self.planes::<false>(q);
            }
        }
        Ok(self.slots[new - 1])
    }

    /// Writes the new cells of at most [`FEW`] facets. The new faces
    /// through `p` and an edge of the rim are shared by the two cells whose
    /// facets have that edge, in opposite directions: a table by directed
    /// edge finds the other one.
    #[inline(always)]
    fn glue_few(&mut self, p: u32) {
        // A vertex's name is the last corner it occurs at, below 3 FEW.
        let names = 3 * self.facets.len();
        if self.twin.len() < names << 8 {
            self.twin = Vec::new();
            let len = names.next_multiple_of(48) << 8;
            self.twin = memory_phase::capacity_repeat!(0, len, len as u64);
        }
        for (i, f) in self.facets.iter().enumerate() {
            for (j, &v) in f.v.iter().enumerate() {
                self.name[v as usize] = (3 * i + j) as u32;
            }
        }
        let edge = |a: u32, b: u32| (a << 8 | b) as u16;
        let mut back = [[0u16; 3]; FEW];
        for (i, (back, f)) in back.iter_mut().zip(&self.facets).enumerate() {
            let [a, b, c] = f.v.map(|v| self.name[v as usize]);
            let code = (i << 2) as u8;
            self.twin[usize::from(edge(b, c))] = code | 1;
            self.twin[usize::from(edge(c, a))] = code | 2;
            self.twin[usize::from(edge(a, b))] = code | 3;
            *back = [edge(c, b), edge(a, c), edge(b, a)];
        }
        let mut slot = [0u32; FEW];
        slot[..self.slots.len()].copy_from_slice(&self.slots);
        for ((back, f), &t) in back.iter().zip(&self.facets).zip(&self.slots) {
            let link = |e: u16| {
                let code = self.twin[usize::from(e)];
                (slot[usize::from(code >> 2)] << 2) | u32::from(code & 3)
            };
            self.cells[t as usize] = Cell {
                v: [p, f.v[0], f.v[1], f.v[2]],
                n: [f.outside, link(back[0]), link(back[1]), link(back[2])],
            };
            self.cells[(f.outside >> 2) as usize].n[(f.outside & 3) as usize] = t << 2;
        }
    }

    /// The same for any number of facets, by a hash table on the edges.
    #[cold]
    #[inline(never)]
    fn glue_many(&mut self, p: u32) {
        self.pairs.begin(3 * self.facets.len());
        for (f, &t) in self.facets.iter().zip(&self.slots) {
            self.cells[t as usize] = Cell {
                v: [p, f.v[0], f.v[1], f.v[2]],
                n: [f.outside, 0, 0, 0],
            };
            self.cells[(f.outside >> 2) as usize].n[(f.outside & 3) as usize] = t << 2;
            for k in 0..3 {
                let (a, b) = (f.v[(k + 1) % 3], f.v[(k + 2) % 3]);
                let key = (u64::from(a.min(b)) << 32) | u64::from(a.max(b));
                let face = k as u8 + 1;
                if let Some((other, g)) = self.pairs.add(key, t, face) {
                    self.cells[t as usize].n[k + 1] = (other << 2) | u32::from(g);
                    self.cells[other as usize].n[usize::from(g)] = (t << 2) | u32::from(face);
                }
            }
        }
    }

    /// The stored planes of the new cells, two at a time: a closed surface
    /// has an even number of triangles. `HULL`: whether the rim has the
    /// vertex at infinity.
    #[inline(always)]
    fn planes<const HULL: bool>(&mut self, q: &[f64; 4]) {
        let (site, far) = (&self.site[..], self.far);
        let row = |v: u32| {
            let s = &site[v as usize].0;
            if HULL && v == INF {
                [0.0, 0.0, 0.0, far]
            } else {
                [s[0] - q[0], s[1] - q[1], s[2] - q[2], s[3] - q[3]]
            }
        };
        for i in (0..self.facets.len()).step_by(2) {
            let (f, g) = (&self.facets[i].v, &self.facets[i + 1].v);
            let rows = |k: usize| {
                let (a, b) = (row(f[k]), row(g[k]));
                [
                    F64x2([a[0], b[0]]),
                    F64x2([a[1], b[1]]),
                    F64x2([a[2], b[2]]),
                    F64x2([a[3], b[3]]),
                ]
            };
            let [x, y, z, h] = plane(&rows(0), &rows(1), &rows(2), self.eta);
            let of = |l: usize| Test {
                plane: [x.0[l] as f32, y.0[l] as f32, z.0[l] as f32, h.0[l] as f32],
                mark: 0,
            };
            self.test[self.slots[i] as usize] = of(0);
            self.test[self.slots[i + 1] as usize] = of(1);
        }
    }

    /// Inserts every site: `false` if they are affinely dependent.
    fn build(&mut self) -> Result<bool, Error> {
        let Some(first) = self.first_cells()? else {
            return Ok(false);
        };
        let mut hint = 0;
        for p in 1..=self.id.len() as u32 {
            if !first.contains(&p) {
                hint = self.insert(p, hint)?;
            }
        }
        Ok(true)
    }

    /// The finite cells with their adjacency, and the number of the hull's
    /// facets. `names` gives per input index the two names of a site: the
    /// vertices of a cell stand in ascending order of the first and are
    /// written as the second, `0..n`. The cells are in the order of their
    /// least vertex by the second name; when that follows the sites in space,
    /// neighbours in space are near each other in memory. A neighbour that is
    /// the number of cells is the outside of the hull.
    fn linked(mut self, names: impl Fn(u32) -> (u32, u32)) -> (Vec<Cell>, usize) {
        const NOWHERE: u32 = u32::MAX;
        drop(std::mem::take(&mut self.test));
        let mut cells = std::mem::take(&mut self.cells);
        let names: Vec<(u32, u32)> =
            memory_phase::capacity_collect!(self.id.iter().map(|&i| names(i)));
        // Per slot where its cell goes (first, the cell's least vertex), and
        // where sorting its vertices puts each of its faces.
        let slots = cells.len();
        let mut to = memory_phase::capacity_repeat!(NOWHERE, slots, slots as u64);
        let mut place = memory_phase::capacity_repeat!([0u8; 4], slots, slots as u64);
        let mut start =
            memory_phase::capacity_repeat!(0u32, names.len() + 1, names.len() as u64 + 1);
        let mut hull = 0;
        for ((c, to), place) in cells.iter_mut().zip(&mut to).zip(&mut place) {
            if let Some(infinite) = c.hull_face() {
                // (An unused slot has it first.)
                hull += usize::from(infinite != 0);
                continue;
            }
            let old = *c;
            let mut k: [u64; 4] =
                std::array::from_fn(|i| u64::from(names[old.v[i] as usize - 1].0) << 32 | i as u64);
            for (i, j) in [(0, 1), (2, 3), (0, 2), (1, 3), (1, 2)] {
                (k[i], k[j]) = (k[i].min(k[j]), k[i].max(k[j]));
            }
            for (i, k) in k.into_iter().enumerate() {
                let face = (k & 3) as usize;
                place[face] = i as u8;
                c.v[i] = names[old.v[face] as usize - 1].1;
                c.n[i] = old.n[face];
            }
            *to = c.v[0].min(c.v[1]).min(c.v[2].min(c.v[3]));
            start[*to as usize + 1] += 1;
        }
        for v in 1..start.len() {
            start[v] += start[v - 1];
        }
        let count = start[names.len()];
        for to in to.iter_mut().filter(|to| **to != NOWHERE) {
            let at = &mut start[*to as usize];
            *to = *at;
            *at += 1;
        }
        for (c, _) in cells.iter_mut().zip(&to).filter(|(_, &to)| to != NOWHERE) {
            c.n = c.n.map(|side| match to[(side >> 2) as usize] {
                NOWHERE => count << 2,
                t => t << 2 | u32::from(place[(side >> 2) as usize][(side & 3) as usize]),
            });
        }
        // Each exchange brings one cell to its place.
        for t in 0..slots {
            while to[t] != NOWHERE && to[t] != t as u32 {
                let u = to[t] as usize;
                cells.swap(t, u);
                to.swap(t, u);
            }
        }
        cells.truncate(count as usize);
        cells.shrink_to_fit();
        (cells, hull)
    }

    /// The finite cells, in the input's indices.
    fn tetrahedra(mut self) -> Triangulation3 {
        drop(std::mem::take(&mut self.test));
        let mut hidden = memory_phase::capacity_repeat!(true, self.id.len(), self.id.len() as u64);
        let finite = || self.cells.iter().filter(|c| c.hull_face().is_none());
        let count = finite().count();
        let mut tets = memory_phase::capacity_vec!(count, count as u64);
        for c in finite() {
            let tet = self.ids(c.v);
            for v in tet {
                hidden[v as usize] = false;
            }
            tets.push(tet);
        }
        Triangulation3 {
            tets,
            hidden,
            #[cfg(test)]
            stats: self.stats,
        }
    }
}

/// Regular triangulation of `pts` with weights `w`: the lifted heights are
/// h_i = |p_i|^2 - w_i, exactly. `None` with fewer than four affinely
/// independent sites. Inserts the sites in `order` (a permutation of 0..n;
/// it matters for speed only). Ties are broken by
/// `tie`: with [`Tie::Lower`] the perturbation priorities are the indices
/// into `pts`, with [`Tie::Raise`] the decreasing lexicographic order of
/// the points. Every coordinate and weight must be finite
/// and in the range `mod.rs` establishes, and `n < u32::MAX - 1` (the
/// wrapper checks all three). 2^30 cells or more are refused.
pub(crate) fn regular_triangulation_3d(
    pts: &[[f64; 3]],
    w: &[f64],
    order: &[u32],
    tie: Tie,
) -> Result<Option<Triangulation3>, Error> {
    let mut tds = Tds::new(pts, w, order, tie, None);
    Ok(tds.build()?.then(|| tds.tetrahedra()))
}

/// The finite cells of the same triangulation with their adjacency, the
/// vertices of a cell in ascending order of the first name that `names` gives
/// a site's index and written as the second, a spatial order `0..n`.
pub(crate) fn linked_triangulation_3d(
    pts: &[[f64; 3]],
    w: &[f64],
    order: &[u32],
    tie: Tie,
    names: impl Fn(u32) -> (u32, u32),
) -> Result<Option<(Vec<Cell>, usize)>, Error> {
    let mut tds = Tds::new(pts, w, order, tie, None);
    let full = tds.build()?;
    Ok(full.then(|| tds.linked(names)))
}

/// The same triangulation with the exact walk alone, capped at `walk_limit`
/// steps (0: every point located by the linear scan), for the tests of the
/// scan.
#[cfg(test)]
pub(crate) fn regular_triangulation_3d_walk_limit(
    pts: &[[f64; 3]],
    w: &[f64],
    order: &[u32],
    walk_limit: u64,
) -> Result<Option<Triangulation3>, Error> {
    let mut tds = Tds::new(pts, w, order, Tie::Lower, None);
    tds.walk_limit = Some(walk_limit);
    let full = tds.build();
    full.map(|full| full.then(|| tds.tetrahedra()))
}

/// The triangulation of subset sites, whose rounded coordinates are `pts`.
pub(crate) fn regular_triangulation_subsets(
    pts: &[[f64; 3]],
    order: &[u32],
    sites: &SubsetSites,
) -> Result<Option<Triangulation3>, Error> {
    let w = memory_phase::capacity_repeat!(0.0, pts.len(), pts.len() as u64);
    let mut tds = Tds::new(pts, &w, order, Tie::Lower, Some(sites));
    Ok(tds.build()?.then(|| tds.tetrahedra()))
}

#[cfg(test)]
mod tests {
    use super::super::order::brio_order;
    use super::super::predicates::reference;
    use super::super::tests::Rng;
    use super::*;

    fn tds<'a>(pts: &'a [[f64; 3]], w: &'a [f64], order: &'a [u32]) -> Tds<'a> {
        Tds::new(pts, w, order, Tie::Lower, None)
    }

    const PTS: [[f64; 3]; 9] = [
        [0., 0., 0.],
        [10., 0., 0.],
        [0., 10., 0.],
        [0., 0., 10.],
        [1., 1., 1.],
        [4., 1., 1.],
        [1., 4., 1.],
        [1., 1., 4.],
        [0.23, 0.37, 0.41],
    ];

    #[test]
    fn walk_and_stamp_contracts() {
        let order: Vec<u32> = (0..9).collect();
        assert!(!tds(&[[0.; 3]; 4], &[0.; 4], &order[..4]).build().unwrap());
        let mut t = tds(&PTS, &[0.; 9], &order);
        assert_eq!(t.first_cells().unwrap().unwrap().len(), 4);
        t.stamp = u32::MAX - 1;
        t.test.iter_mut().for_each(|t| t.mark = 2);
        // Stale marks at the next stamp must not hide any conflicts.
        let mut hint = 0;
        for p in 5..=8 {
            hint = t.insert(p, hint).unwrap();
        }
        assert_eq!(t.stamp, 4 * 2);
        // The ninth site, not inserted.
        let expected = t.locate_by_scan(9);
        let slots = 0..t.cells.len() as u32;
        assert!(slots.clone().any(|c| expected == Place::In(c, false)));
        let scans = t.stats.walk_fallbacks;
        for c in slots {
            assert!(t.cells[c as usize].v[0] != INF);
            let near = t.finite(c);
            t.walk_limit = None;
            assert_eq!(t.locate(9, near), expected);
            t.walk_limit = Some(0);
            assert_eq!(t.locate(9, near), expected);
        }
        assert!(t.stats.walk_fallbacks > scans);
    }

    /// A heavy site hides the others in the first tetrahedron, whose cells
    /// leave more slots than it needs.
    #[test]
    fn a_scan_passes_over_unused_slots() {
        let mut pts = PTS.to_vec();
        pts.extend([[2., 2., 2.], [3.1, 2.3, 1.7]]);
        let mut w = [0.; 11];
        w[9] = 100.;
        let order: Vec<u32> = (0..11).collect();
        let mut t = tds(&pts, &w, &order);
        t.walk_limit = Some(0);
        t.first_cells().unwrap().unwrap();
        let mut hint = 0;
        for p in 5..=10 {
            hint = t.insert(p, hint).unwrap();
        }
        // The last site to the middle of the last finite cell.
        let unused = t.cells.iter().position(|c| c.v[0] == INF).unwrap();
        let last = t.cells.iter().rposition(|c| c.hull_face().is_none());
        let last = last.unwrap();
        assert!(unused < last);
        let corners = t.cells[last].v.map(|v| t.site[v as usize].0);
        t.site[11] = Site([0, 1, 2, 3].map(|d| corners.iter().map(|c| c[d]).sum::<f64>() / 4.0));
        let place = t.locate_by_scan(11);
        assert_eq!(place, Place::In(last as u32, false));
        t.walk_limit = None;
        let near = t.finite(hint);
        assert_eq!(t.locate(11, near), place);
    }

    /// The search around vertices finds a cell in conflict where long cells lie
    /// between near sites. Where no conflict is certain, or the nearest site has
    /// too many cells, it ends at that site.
    #[test]
    fn a_search_around_vertices_ends_at_the_nearest_site() {
        let mut rng = Rng(28);
        let mut cylinder = Vec::new();
        let mut needle = Vec::new();
        let mut hub = vec![[0.0; 3]];
        for _ in 0..1_000 {
            let (s, c) = (std::f64::consts::TAU * rng.next()).sin_cos();
            cylinder.push([c, s, 4.0 * rng.next()]);
            let t = rng.next();
            needle.push([t, t + 1e-9 * rng.next(), t + 1e-9 * rng.next()]);
            let z = 2.0 * rng.next() - 1.0;
            let r = (1.0 - z * z).sqrt();
            hub.push([r * c, r * s, z]);
        }
        // Sites near the centre, each in conflict with half of its cells.
        hub.extend((0..100).map(|_| [rng.next(), rng.next(), rng.next()].map(|x| 1e-3 * x)));
        // From a cell of a site near by, but in the hub from the far side.
        let mut found = [0; 3];
        let clouds = [(&cylinder, 4), (&needle, 4), (&hub, 1_000)];
        for ((pts, start), found) in clouds.into_iter().zip(&mut found) {
            let n = pts.len() as u32;
            let order: Vec<u32> = (0..n).collect();
            let w = vec![0.0; pts.len()];
            let mut t = tds(pts, &w, &order);
            t.first_cells().unwrap().unwrap();
            let last = n - 100;
            (5..=last).fold(0, |hint, p| t.insert(p, hint).unwrap());
            for p in last + 1..=n {
                let q = t.site[p as usize].0;
                let away = |v: &u32| {
                    let (a, b) = (pts[p as usize - 1], pts[*v as usize - 1]);
                    (0..3).map(|d| (a[d] - b[d]).powi(2)).sum::<f64>()
                };
                let mut sites: Vec<u32> = (1..=last).collect();
                sites.sort_by(|a, b| away(a).total_cmp(&away(b)));
                let from = t.cells.iter().position(|c| c.v.contains(&sites[start]));
                let from = from.unwrap() as u32;
                let near = t.around(&q, [t.finite(from), from]);
                if let Near::Conflict(c) = near {
                    t.next_stamp();
                    assert!(t.conflict(c, p));
                    *found += 1;
                } else {
                    let last = |c: u32| t.cells[c as usize].v.contains(&sites[0]);
                    assert!(matches!(near, Near::Far(c) if last(c)));
                }
            }
            // The same triangulation as with a scan for every site.
            let tets = |limit: Option<u64>| {
                let mut t = tds(pts, &w, &order);
                t.walk_limit = limit;
                assert!(t.build().unwrap());
                let mut tets: Vec<_> = t.cells.iter().map(|c| c.v).collect();
                tets.iter_mut().for_each(|v| v.sort_unstable());
                tets.retain(|v| v[0] != INF);
                tets.sort_unstable();
                tets
            };
            assert!(tets(None) == tets(Some(0)));
        }
        assert_eq!(found, [100, 0, 0]);
    }

    /// Rows so small that the bound of the plane's error would be no normal
    /// number give a plane that decides nothing.
    #[test]
    fn a_plane_of_tiny_rows_is_zero() {
        for (size, zero) in [(1.0, false), (1e-30, false), (1e-90, true)] {
            let row = |k: usize| {
                let mut row = [F64x2::all(0.0); 4];
                row[k] = F64x2::all(size);
                row
            };
            let plane = plane(&row(0), &row(1), &row(2), 0.0);
            assert_eq!(plane.iter().all(|x| x.0 == [0.0; 2]), zero, "{size}");
        }
    }

    #[test]
    fn a_link_leads_back_and_every_cell_is_positive() {
        let order: Vec<u32> = (0..9).collect();
        let mut t = tds(&PTS, &[0.; 9], &order);
        assert!(t.build().unwrap());
        for (i, c) in t.cells.iter().enumerate().filter(|(_, c)| c.v[0] != INF) {
            for f in 0..4 {
                let (j, g) = ((c.n[f] >> 2) as usize, (c.n[f] & 3) as usize);
                assert_eq!(t.cells[j].n[g], (i as u32) << 2 | f as u32);
                let mut shared = [c.v, t.cells[j].v];
                shared[0][f] = u32::MAX;
                shared[1][g] = u32::MAX;
                shared.iter_mut().for_each(|v| v.sort_unstable());
                assert_eq!(shared[0], shared[1]);
            }
            if !c.v.contains(&INF) {
                assert_eq!(t.orient(c.v), 1);
            }
        }
    }

    /// The finite cells alone hold the tetrahedra, with the vertices in the
    /// order of their names, and every link leads back or out of the hull:
    /// for few and for many cells at infinity in between.
    #[test]
    fn linked_cells_are_the_tetrahedra_and_know_their_neighbours() {
        let mut rng = Rng(1227);
        let mut cases = 0;
        for case in 0..60 {
            let n = [4, 5, 9, 40, 200][case % 5];
            let pts: Vec<[f64; 3]> = (0..n)
                .map(|_| {
                    let p = [(); 3].map(|()| rng.next() - 0.5);
                    let r = p.iter().map(|x| x * x).sum::<f64>().sqrt();
                    // In a cube, on a sphere, on a lattice.
                    p.map(|x| match case % 3 {
                        0 => x,
                        1 => x / r,
                        _ => (6.0 * x).round(),
                    })
                })
                .collect();
            let (w, order) = (vec![0.0; n], (0..n as u32).collect::<Vec<_>>());
            let build = || {
                let mut t = tds(&pts, &w, &order);
                t.build().map(|full| full.then_some(t))
            };
            // (Repeated points are the caller's to merge.)
            let mut distinct: Vec<_> = pts.iter().map(|p| p.map(|x| x.to_bits())).collect();
            distinct.sort_unstable();
            distinct.dedup();
            if distinct.len() < n {
                continue;
            }
            let mut expected = build().unwrap().unwrap().tetrahedra().tets;
            // The first names are the input's backwards, the second its own.
            let last = n as u32 - 1;
            let (cells, hull) = build().unwrap().unwrap().linked(|i| (last - i, i));
            let mut out = 0;
            for (t, c) in cells.iter().enumerate() {
                assert!(c.v.windows(2).all(|v| v[0] > v[1]), "{:?}", c.v);
                for f in 0..4 {
                    let (behind, g) = ((c.n[f] >> 2) as usize, (c.n[f] & 3) as usize);
                    if behind == cells.len() {
                        out += 1;
                        continue;
                    }
                    let mut shared = [c.v, cells[behind].v];
                    assert_eq!(cells[behind].n[g], (t << 2 | f) as u32);
                    (shared[0][f], shared[1][g]) = (n as u32, n as u32);
                    shared.iter_mut().for_each(|v| v.sort_unstable());
                    assert_eq!(shared[0], shared[1]);
                }
            }
            assert_eq!(out, hull);
            assert!(cells.is_sorted_by_key(|c| c.v.into_iter().min()));
            let mut found: Vec<[u32; 4]> = cells.iter().map(|c| c.v).collect();
            for v in expected.iter_mut().chain(&mut found) {
                v.sort_unstable();
            }
            expected.sort_unstable();
            found.sort_unstable();
            assert_eq!(found, expected);
            cases += 1;
        }
        assert!(cases > 40, "{cases} triangulations");
    }

    #[test]
    fn more_cells_than_a_link_can_name_are_refused() {
        let order: Vec<u32> = (0..9).collect();
        let build = |max: usize| {
            CELLS_OVERRIDE.set(Some(max));
            let mut t = tds(&PTS, &[0.; 9], &order);
            t.room = max.min(6);
            let built = t.build().map(|_| t.cells.len());
            CELLS_OVERRIDE.set(None);
            built
        };
        let slots = build(max_cells()).unwrap();
        assert_eq!(build(slots), Ok(slots));
        assert_eq!(
            build(slots - 1),
            Err(Error::TooLarge(format!(
                "regular_triangulation_3d: more than {} tetrahedra",
                slots - 1
            )))
        );
        // Of the first five the last, and the first.
        assert!(build(4).is_err() && build(0).is_err());
    }

    /// The room follows what the sites need: 7 slots each for points in a
    /// cube, fewer the more of them are hidden, and for points on a curve,
    /// where every two steps share cells, not many more than are used.
    #[test]
    fn room_is_made_for_what_the_sites_need() {
        let mut rng = Rng(436);
        let n = 3_000;
        let cube: Vec<[f64; 3]> = (0..n)
            .map(|_| [rng.next(), rng.next(), rng.next()])
            .collect();
        let curve: Vec<[f64; 3]> = (0..300)
            .map(|i| f64::from(i) / 150.0 - 1.0)
            .map(|t| [t, t * t, t * t * t])
            .collect();
        // Every fiftieth site is heavy and hides those near it.
        let room = |pts: &[[f64; 3]], heavy: f64| {
            let order = brio_order(&(0..pts.len() as u32).collect::<Vec<_>>());
            let w: Vec<f64> = (0..pts.len())
                .map(|i| if i % 50 == 0 { heavy } else { 0.0 })
                .collect();
            let mut t = tds(pts, &w, &order);
            assert!(t.build().unwrap());
            assert!(t.cells.capacity().min(t.test.capacity()) >= t.room);
            (t.cells.len(), t.room)
        };
        let (used, reserved) = room(&cube, 0.0);
        assert!(used > 6 * n && reserved == 7 * n, "{used} of {reserved}");
        let (used, reserved) = room(&cube, 0.05);
        assert!(
            used > 2 * n && reserved < 5 * n,
            "some hidden: {used} of {reserved}"
        );
        let (used, reserved) = room(&cube, 0.1);
        assert!(
            used < n && reserved == 7 * (n / 4),
            "most hidden: {used} of {reserved}"
        );
        let (used, reserved) = room(&curve, 0.0);
        assert!(
            used > 40_000 && reserved < used * 5 / 4,
            "curve: {used} of {reserved}"
        );
    }

    /// What a stored plane decides is the exact sign, for a site against a
    /// tetrahedron and against its hull cells, near and far from ties.
    #[test]
    fn stored_planes_decide_only_exact_signs() {
        let mut rng = Rng(2026);
        let (mut decided, mut undecided) = (0, 0);
        for case in 0..40_000 {
            let size = [1.0, 1e-3, 1e-7][case % 3];
            let mut u = || rng.next() - 0.5;
            let centre = [u(), u(), u()];
            let mut pts: Vec<[f64; 3]> = (0..5)
                .map(|_| {
                    let mut p = [u(), u(), u()];
                    match case % 7 {
                        // Almost on one sphere, and almost in one plane.
                        0 => {
                            let r = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
                            p = p.map(|x| x / r);
                        }
                        1 => p[2] = 1e-15 * p[0],
                        2 => p = p.map(|x| (8.0 * x).round()),
                        _ => {}
                    }
                    std::array::from_fn(|d| centre[d] + size * p[d])
                })
                .collect();
            let weight = if case % 2 == 0 { 0.0 } else { size * size };
            let mut w: Vec<f64> = (0..5).map(|_| weight * u()).collect();
            // Two far sites make the frame's error bound that of a cloud
            // larger than the five.
            pts.extend([[2.0; 3], [-2.0; 3]]);
            w.extend([0.0; 2]);
            if case % 11 == 0 {
                w[6] = 1e200;
            }
            let order: Vec<u32> = (0..7).collect();
            let mut t = tds(&pts, &w, &order);
            let first = t.first_cells().unwrap().unwrap();
            if first.contains(&5) {
                continue;
            }
            let q = t.site[5].0;
            for (c, cell) in t.cells.iter().enumerate() {
                let (r, b) = side(&q, &t.site[cell.v[0] as usize].0, &t.test[c].plane, t.slack);
                if r.abs() <= b {
                    undecided += 1;
                    continue;
                }
                decided += 1;
                let p = |v: u32| &pts[v as usize - 1];
                let exact = match cell.v.iter().position(|&v| v == INF) {
                    // In conflict beyond the facet, where the orientation
                    // with the site in place of infinity is positive.
                    Some(f) => {
                        let mut v = cell.v;
                        v[f] = 5;
                        -reference::orient3d(p(v[0]), p(v[1]), p(v[2]), p(v[3]))
                    }
                    None => {
                        let v = [cell.v[0], cell.v[1], cell.v[2], cell.v[3], 5];
                        reference::side4h(v.map(p), v.map(|v| w[v as usize - 1]))
                    }
                };
                assert_eq!(if r < 0.0 { -1 } else { 1 }, exact, "case {case}, cell {c}");
            }
        }
        assert!(
            decided > 100_000 && undecided > 10_000,
            "{decided} {undecided}"
        );
    }
}
