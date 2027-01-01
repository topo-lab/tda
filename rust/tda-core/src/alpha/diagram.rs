//! The alpha filtration of points in space, read off their triangulation: its
//! persistence diagram, its simplices as rows, or both.
//!
//! The filtration is that of [`super::weighted`], to the bit and to the tie,
//! but its tables are never built: no table of faces, no boundary matrix, and
//! for the diagram alone no order of all simplices. The tetrahedra know their
//! neighbours, and that is enough.
//!
//! * **Values.** A triangle has at most two cofaces, one behind each side;
//!   the triangles on an edge are met by turning around it. So the sweep's
//!   rule is applied to one simplex at a time ([`Complex`]).
//! * **Neighbours paired on the spot.** When a simplex is the youngest facet
//!   of its oldest coface, the two are a persistence pair over every field
//!   ([3](https://topolab.ai/tda/docs/references/#bauer-2021)). In an alpha
//!   filtration these are nearly all simplices: every simplex that a coface
//!   attaches is in such a pair, of length zero
//!   ([4](https://topolab.ai/tda/docs/references/#bauer-and-edelsbrunner-2017)).
//! * **H0 and H2** need no matrix. The edges left join components, by the
//!   elder rule. The triangles left, from the youngest to the oldest, join
//!   voids, in the graph whose nodes are the tetrahedra and the outside
//!   (duality, [15](https://topolab.ai/tda/docs/references/#edelsbrunner-and-harer-2010)).
//! * **H1.** The triangles that did not join voids destroy one class each.
//!   An edge that joins components creates none and is left out of every
//!   boundary; an edge paired with a neighbour is replaced by the other edges
//!   of that triangle. What remains is a small matrix, of the triangles and
//!   the edges left over, which is reduced over the field.
//!
//! The pairs depend on the order inside each dimension only, so simplices of
//! different dimensions are never compared. When the rows are asked for too,
//! they are written after the pairs are known, into the memory that the
//! search for them leaves.

use super::boundary::AlphaRows;
use super::order::order_key;
use super::weighted::point_of;
use crate::field::{Field, Zp, Z2};
use crate::geometry::power_sphere::alpha_kernels::{self as kernels, EDGE};
use crate::geometry::power_sphere::{zero_radius, WeightedPoint};
use crate::geometry::{cpp_max, cpp_min};
use crate::grow;
use crate::heap::{Entry, MinHeap};
use crate::lanes::F64x2;
use crate::persistence::{Diagram, DiagramPair};
use crate::sort::sort_by_words;
use crate::triangulation::{Cell, Linked3};
use crate::{Error, Pair};
use std::collections::BinaryHeap;
use std::ops::Range;

/// The vertices of each edge of a tetrahedron ([`EDGE`]), and the other two.
const ENDS: [[usize; 2]; 6] = [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]];
const OTHERS: [[usize; 2]; 6] = [[2, 3], [1, 3], [1, 2], [0, 3], [0, 2], [0, 1]];
/// The vertices of the facet opposite each vertex, and its edges by omitted
/// vertex, so from the lexicographically last to the first.
const FACET: [[usize; 3]; 4] = [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]];
const FACET_EDGES: [[usize; 3]; 4] = [[5, 4, 3], [5, 2, 1], [4, 2, 0], [3, 1, 0]];

/// Turning around an edge. In a tetrahedron it is the edge `edge`, and the
/// way out is the facet opposite `out`, whose third vertex is `third`; packed,
/// as it changes with every step.
#[derive(Clone, Copy)]
struct Turn(u32);

/// By edge, the turns out through each of its two facets.
const START: [[Turn; 2]; 6] = {
    let mut start = [[Turn(0); 2]; 6];
    let mut state = 0;
    while state < 12 {
        start[state >> 1][state & 1] = Turn::new(state);
        state += 1;
    }
    start
};

/// By `4 state + k`, the turn in the neighbour behind the way out, of which
/// that is the facet opposite `k`. Both tetrahedra list the common facet's
/// vertices in the same order. (48 entries; an index below 64 needs no
/// check.)
const NEXT: [Turn; 64] = {
    let mut next = [Turn(0); 64];
    let mut i = 0;
    while i < 48 {
        let turn = Turn::new(i >> 2);
        let k = i & 3;
        let [a, b] = ENDS[turn.edge()];
        // The facet's vertices: the edge's two, then the third.
        let here = [a, b, turn.third()];
        let mut there = [0; 3];
        let mut j = 0;
        while j < 3 {
            let place = here[j] - (here[j] > turn.out()) as usize;
            there[j] = place + (place >= k) as usize;
            j += 1;
        }
        // On through the facet opposite the vertex shared with the last.
        let edge = EDGE[there[0]][there[1]];
        next[i] = Turn::new(2 * edge + (OTHERS[edge][1] == there[2]) as usize);
        i += 1;
    }
    next
};

impl Turn {
    /// `state` is `2 edge + side`, where `out` is `OTHERS[edge][side]`.
    const fn new(state: usize) -> Turn {
        let (edge, side) = (state >> 1, state & 1);
        let (out, third) = (OTHERS[edge][side], OTHERS[edge][1 - side]);
        let angle = kernels::angle_bit(out, third).trailing_zeros();
        Turn((edge | out << 3 | third << 5 | state << 10) as u32 | angle << 16)
    }

    #[inline(always)]
    const fn edge(self) -> usize {
        (self.0 & 7) as usize
    }

    #[inline(always)]
    const fn out(self) -> usize {
        (self.0 >> 3 & 3) as usize
    }

    #[inline(always)]
    const fn third(self) -> usize {
        (self.0 >> 5 & 3) as usize
    }

    /// Whether the way out attaches the edge, by the tetrahedron's bits.
    #[inline(always)]
    fn attaches(self, bits: u32) -> bool {
        bits >> (self.0 >> 16 & 31) & 1 == 1
    }

    /// The turn in the neighbour behind the way out, over its `link`.
    #[inline(always)]
    fn next(self, link: u32) -> Turn {
        NEXT[(self.0 >> 8 & 60 | link & 3) as usize]
    }
}

/// The values of a tetrahedron.
#[derive(Clone, Copy)]
struct Tet {
    /// Of the facets, by opposite vertex.
    facet: [f64; 4],
    value: f64,
    /// The bits of [`kernels::Found`].
    bits: u32,
    /// Bit `k`: its facet `k` is paired with a neighbour.
    paired: u8,
    /// The facet it is paired with itself, 4 if none.
    mate: u8,
}

struct Edge {
    value: f64,
    /// Its vertices' input indices, the smaller one in the high half.
    ends: u64,
    /// The oldest triangle on it; for one of the edges left over, its place
    /// among them.
    mate: u32,
    kind: Kind,
}

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    /// None of the others.
    Left,
    /// Paired with its oldest triangle.
    Paired,
    /// It joins two components.
    Joins,
}

/// The triangles on an edge: the oldest one, and the keys of its value and of
/// the least value of those that attach the edge (`u64::MAX` if none does).
struct Seen {
    oldest: u32,
    least: u64,
    attached: u64,
}

/// The triangulation with its values. An edge is named by its number, a
/// triangle by one of its two sides, `tetrahedron << 2 | opposite vertex`, the
/// smaller one. `W`: whether some weight is not zero.
pub(super) struct Complex {
    /// The tetrahedra: their vertices, by place in `sites`, in ascending
    /// order of their input indices, and opposite each the other side of the
    /// facet.
    cells: Vec<Cell>,
    /// Their values, then those of the outside: infinity, and with all its
    /// facets paired.
    tets: Vec<Tet>,
    /// The numbers of the edges of each tetrahedron. Number 0 is not an edge:
    /// it marks one that has not been met.
    edge_of: Vec<[u32; 6]>,
    edges: Vec<Edge>,
    /// The input indices of the points, neighbours in space near each other,
    /// and the points.
    sites: Vec<u32>,
    points: Vec<WeightedPoint>,
    /// By input index the value of a vertex; NaN where there is none.
    vertices: Vec<f64>,
    /// A radius left the range of doubles.
    refused: bool,
    /// Rounding has put a value above that of a coface.
    uneven: bool,
}

impl Complex {
    /// The alpha filtration of `coords` (`[x, y, z, weight]` per point) on
    /// their triangulation. `None` when a squared radius leaves the range of
    /// doubles; [`super::weighted`] then tells how.
    pub(super) fn of(coords: &[f64], triangulation: Linked3) -> Option<Complex> {
        #[cfg(target_arch = "wasm32")]
        memory_phase::set(6);
        let mut complex = if coords.chunks_exact(4).any(|c| c[3] != 0.0) {
            Complex::new::<true>(coords, triangulation)
        } else {
            Complex::new::<false>(coords, triangulation)
        };
        // Only the values needed them.
        complex.points = Vec::new();
        (!complex.refused).then_some(complex)
    }

    fn new<const W: bool>(coords: &[f64], triangulation: Linked3) -> Complex {
        let Linked3 { cells, hull, sites } = triangulation;
        let mut vertices =
            memory_phase::capacity_repeat!(f64::NAN, coords.len() / 4, coords.len() as u64 / 4);
        for &v in &sites {
            vertices[v as usize] = -coords[4 * v as usize + 3];
        }
        // By Euler's formula one edge for each tetrahedron and vertex, and for
        // every two facets of the hull, less one; and there is number 0.
        let count = cells.len();
        let edges = count + sites.len() + hull / 2;
        let mut c = Complex {
            tets: memory_phase::capacity_vec!(count + 1, count as u64 + 1),
            edge_of: memory_phase::capacity_repeat!([0; 6], count, count as u64),
            edges: memory_phase::capacity_vec!(edges, edges as u64),
            points: memory_phase::capacity_collect!(sites.iter().map(|&v| point_of(coords, v))),
            cells,
            vertices,
            sites,
            refused: false,
            uneven: false,
        };
        c.tetrahedra::<W>();
        c.triangles::<W>();
        c.edges::<W>();
        if W {
            c.weighted_vertices(coords);
        }
        if c.uneven {
            c.raise::<W>();
        }
        c
    }

    /// The input index of vertex `k` of tetrahedron `t`.
    #[inline(always)]
    fn id(&self, t: usize, k: usize) -> u32 {
        self.sites[self.cells[t].v[k] as usize]
    }

    #[inline(always)]
    fn corner(&self, t: usize, k: usize) -> &WeightedPoint {
        &self.points[self.cells[t].v[k] as usize]
    }

    fn corners<const N: usize>(&self, t: usize, at: [usize; N]) -> [WeightedPoint; N] {
        at.map(|k| *self.corner(t, k))
    }

    /// Notes when `value`, the radius of the sphere of `points`, is not one.
    fn own(&mut self, value: f64, points: &[WeightedPoint]) -> f64 {
        self.refused |= value.is_infinite() || (value == 0.0 && !zero_radius(points));
        value
    }

    /// Both sides of a facet, from its first.
    #[inline(always)]
    fn sides(&self, h: u32) -> [(usize, usize); 2] {
        let link = self.cells[(h >> 2) as usize].n[(h & 3) as usize];
        [h, link].map(|h| ((h >> 2) as usize, (h & 3) as usize))
    }

    #[inline(always)]
    fn facet_value(&self, h: u32) -> f64 {
        self.tets[(h >> 2) as usize].facet[(h & 3) as usize]
    }

    /// The edges of a triangle, from the lexicographically last to the first.
    #[inline(always)]
    fn facet_edges(&self, h: u32) -> [u32; 3] {
        let of = &self.edge_of[(h >> 2) as usize];
        FACET_EDGES[(h & 3) as usize].map(|e| of[e])
    }

    fn facet_ids(&self, h: u32) -> [u32; 3] {
        FACET[(h & 3) as usize].map(|k| self.id((h >> 2) as usize, k))
    }

    /// The two words by which triangles of one value are in order.
    fn facet_place(&self, h: u32, k: usize) -> u64 {
        let [a, b, c] = self.facet_ids(h);
        [pack(a, b), c.into()][k]
    }

    fn tet_ids(&self, t: u32) -> [u32; 4] {
        [0, 1, 2, 3].map(|k| self.id(t as usize, k))
    }

    /// The points of two tetrahedra, one per lane.
    #[inline(always)]
    fn two_tets(&self, t: usize, u: usize) -> [[F64x2; 3]; 4] {
        [0, 1, 2, 3].map(|k| lanes(self.corner(t, k), self.corner(u, k)))
    }

    /// The radii of the tetrahedra and which facets each attaches, two at a
    /// time; the radii that need more than doubles are left for a second
    /// round, as they come in no order.
    fn tetrahedra<const W: bool>(&mut self) {
        let mut open = [0u32; BATCH + 2];
        let mut len = 0;
        let count = self.cells.len();
        for t in (0..count).step_by(2) {
            let last = (t + 1).min(count - 1);
            let (mut values, mut masks) = ([f64::NAN; 2], [0; 2]);
            if !W {
                let found = kernels::two_tetrahedra(&self.two_tets(t, last));
                (values, masks) = (found.value.0, found.bits.0);
            }
            for t in t..=last {
                let (mut value, mut bits) = (values[t & 1], masks[t & 1] as u32);
                if bits & kernels::FACETS_KNOWN == 0 {
                    let p = self.corners(t, [0, 1, 2, 3]);
                    let (r2, sides) = kernels::tetrahedron::<W>(&p);
                    value = self.own(r2, &p);
                    bits &= !15;
                    for (k, side) in sides.into_iter().enumerate() {
                        bits |= u32::from(side < 0) << k;
                    }
                } else {
                    open[len] = t as u32;
                    len += usize::from(bits & kernels::RADIUS_KNOWN == 0);
                }
                self.tets.push(Tet {
                    facet: [f64::NAN; 4],
                    value,
                    bits,
                    paired: 0,
                    mate: 4,
                });
            }
            if len >= BATCH {
                self.radii(&open[..len]);
                len = 0;
            }
        }
        self.radii(&open[..len]);
        self.tets.push(Tet {
            facet: [f64::INFINITY; 4],
            value: f64::INFINITY,
            bits: kernels::angles_known(0),
            paired: 15,
            mate: 4,
        });
    }

    fn radii(&mut self, open: &[u32]) {
        for pair in open.chunks(2) {
            let (t, u) = (pair[0] as usize, pair[pair.len() - 1] as usize);
            let rel = F64x2([self.tets[t].value, self.tets[u].value]);
            let (r2, known) = kernels::two_radii(&self.two_tets(t, u), rel);
            for (lane, &t) in pair.iter().enumerate() {
                self.tets[t as usize].value = if known.0[lane] != 0 {
                    r2.0[lane]
                } else {
                    let p = self.corners(t as usize, [0, 1, 2, 3]);
                    self.own(kernels::tetrahedron::<false>(&p).0, &p)
                };
            }
        }
    }

    /// The values of the triangles. In exact arithmetic one of the two
    /// tetrahedra on a triangle attaches it at most, the one with the smaller
    /// radius, and gives it its value.
    fn triangles<const W: bool>(&mut self) {
        let mut rest = [0u32; BATCH + 4];
        let mut len = 0;
        for t in 0..self.cells.len() {
            let tet = self.tets[t];
            let mut facet = tet.facet;
            for (k, link) in self.cells[t].n.into_iter().enumerate() {
                let other = &self.tets[(link >> 2) as usize];
                let (mine, theirs) = (tet.bits >> k, other.bits >> (link & 3));
                let by = if mine & 1 == 1 {
                    tet.value
                } else {
                    other.value
                };
                let least = if other.value < tet.value {
                    other.value
                } else {
                    tet.value
                };
                // (Bit 20: the signs of its angles are known.)
                let settled = (mine ^ theirs) & (mine & theirs) >> 20 & u32::from(by == least) & 1;
                facet[k] = if settled == 1 { least } else { facet[k] };
                let h = (t as u32) << 2 | k as u32;
                rest[len] = h;
                len += usize::from(settled == 0) & usize::from(link > h);
            }
            self.tets[t].facet = facet;
            if len >= BATCH {
                self.other_triangles::<W>(&rest[..len]);
                len = 0;
            }
        }
        self.other_triangles::<W>(&rest[..len]);
    }

    /// The triangles with a radius of their own, two at a time, and those
    /// that need the definition.
    fn other_triangles<const W: bool>(&mut self, triangles: &[u32]) {
        for pair in triangles.chunks(2) {
            let own = |h: u32| {
                let [a, b] = self.sides(h).map(|(t, k)| self.tets[t].bits >> k);
                (a | b) & 1 == 0 && (a & b) >> 20 & 1 == 1
            };
            let (a, b) = (pair[0], pair[pair.len() - 1]);
            if W || !(own(a) && own(b)) {
                for &h in pair {
                    self.settle::<W>(h);
                }
                continue;
            }
            let p = [a, b].map(|h| self.facet_points(h));
            let (r2, known) = kernels::two_triangles(&[0, 1, 2].map(|k| lanes(&p[0][k], &p[1][k])));
            for (lane, &h) in pair.iter().enumerate() {
                let value = if known.0[lane] != 0 {
                    r2.0[lane]
                } else {
                    self.own(kernels::triangle_r2::<false>(&p[lane]), &p[lane])
                };
                self.set_facet(h, value);
            }
        }
    }

    fn facet_points(&self, h: u32) -> [WeightedPoint; 3] {
        self.corners((h >> 2) as usize, FACET[(h & 3) as usize])
    }

    fn set_facet(&mut self, h: u32, value: f64) {
        for (t, k) in self.sides(h) {
            self.uneven |= value > self.tets[t].value;
            self.tets[t].facet[k] = value;
        }
    }

    /// The value and the angles of a triangle by the sweep's rule.
    fn settle<const W: bool>(&mut self, h: u32) {
        let p = self.facet_points(h);
        let [(t, k), (t2, k2)] = self.sides(h);
        for (i, [a, b]) in [[1, 2], [0, 2], [0, 1]].into_iter().enumerate() {
            let attaches = kernels::edge_side::<W>(&p[a], &p[b], &p[i]) < 0;
            for (t, k) in [(t, k), (t2, k2)] {
                let bit = kernels::angle_bit(k, FACET[k][i]);
                self.tets[t].bits = self.tets[t].bits & !bit | if attaches { bit } else { 0 };
            }
        }
        let side = |t: usize, k: usize| (self.tets[t].value, self.tets[t].bits >> k & 1 == 1);
        let (mut first, mut second) = (side(t, k), side(t2, k2));
        // In the lexicographic order of the two tetrahedra.
        if t2 < self.cells.len() && self.id(t, k) > self.id(t2, k2) {
            (first, second) = (second, first);
        }
        let value = if first.1 {
            cpp_min(first.0, second.0)
        } else if second.1 {
            second.0
        } else {
            self.own(kernels::triangle_r2::<W>(&p), &p)
        };
        self.set_facet(h, value);
    }

    /// Numbers the edges and finds their values, each from the first
    /// tetrahedron on it.
    fn edges<const W: bool>(&mut self) {
        // Number and vertices of edges that no triangle attaches.
        let mut own = [(0u32, 0u32, 0u32); BATCH + 6];
        let mut len = 0;
        self.edges.push(Edge {
            value: f64::NEG_INFINITY,
            ends: 0,
            mate: u32::MAX,
            kind: Kind::Joins,
        });
        for t in 0..self.cells.len() {
            let mut new = 0u32;
            for (e, &number) in self.edge_of[t].iter().enumerate() {
                new |= u32::from(number == 0) << e;
            }
            while new != 0 {
                let e = new.trailing_zeros() as usize % 6;
                new &= new - 1;
                let number = self.edges.len() as u32;
                let seen = self.turn_around::<W>(t, e, number);
                let [a, b] = ENDS[e].map(|k| self.cells[t].v[k]);
                own[len] = (number, a, b);
                len += usize::from(seen.attached == u64::MAX);
                let mut value = self.facet_value(seen.oldest);
                if seen.attached != u64::MAX && seen.attached != seen.least {
                    let least = value;
                    value = self.attached_edge(t, e);
                    self.uneven |= value > least;
                }
                let ends = [a, b].map(|v| u64::from(self.sites[v as usize]));
                grow::push(
                    &mut self.edges,
                    Edge {
                        value,
                        ends: ends[0] << 32 | ends[1],
                        mate: seen.oldest,
                        kind: Kind::Left,
                    },
                );
            }
            if len >= BATCH {
                self.own_edges::<W>(&own[..len]);
                len = 0;
            }
        }
        self.own_edges::<W>(&own[..len]);
    }

    /// The triangles on the edge `e` of tetrahedron `t`, met both ways round
    /// in turn until the two ways meet or both have left the hull. The edge
    /// gets its `number` in every tetrahedron on it.
    #[inline(always)]
    fn turn_around<const W: bool>(&mut self, t: usize, e: usize, number: u32) -> Seen {
        let (cells, sites) = (&self.cells[..], &self.sites[..]);
        let count = cells.len();
        let (tets, edge_of) = (&self.tets[..count], &mut self.edge_of[..count]);
        // The value's key above the third vertex: the place in the order.
        let (mut first, mut oldest) = (u128::MAX, 0);
        let mut attached = u64::MAX;
        let [mut way, mut other] = START[e].map(|turn| (t, turn));
        loop {
            let (at, turn) = way;
            if at < count {
                edge_of[at][turn.edge()] = number;
                let (cell, tet, out) = (&cells[at], &tets[at], turn.out());
                let value = key::<W>(tet.facet[out]);
                let third = sites[cell.v[turn.third()] as usize];
                let place = u128::from(value) << 64 | u128::from(third);
                let h = (at as u32) << 2 | out as u32;
                (first, oldest) = if place < first {
                    (place, h)
                } else {
                    (first, oldest)
                };
                let nearer = turn.attaches(tet.bits) & (value < attached);
                attached = if nearer { value } else { attached };
                let link = cell.n[out];
                way = ((link >> 2) as usize, turn.next(link));
                if way.0 == other.0 {
                    break;
                }
            }
            std::mem::swap(&mut way, &mut other);
        }
        if let Some(of) = edge_of.get_mut(way.0) {
            of[way.1.edge()] = number;
        }
        let behind = cells[(oldest >> 2) as usize].n[(oldest & 3) as usize];
        Seen {
            oldest: oldest.min(behind),
            least: (first >> 64) as u64,
            attached,
        }
    }

    /// The value of an attached edge by the sweep's rule: the least of its
    /// triangles' from the first one on that attaches it, in lexicographic
    /// order. Needed when that is not the oldest, by rounding.
    #[cold]
    fn attached_edge(&self, t: usize, e: usize) -> f64 {
        let mut triangles: Vec<(u32, bool, f64)> = Vec::new();
        'ways: for turn in START[e] {
            let mut way = (t, turn);
            while way.0 < self.cells.len() {
                let (at, turn) = way;
                let tet = &self.tets[at];
                let value = tet.facet[turn.out()];
                triangles.push((self.id(at, turn.third()), turn.attaches(tet.bits), value));
                let link = self.cells[at].n[turn.out()];
                way = ((link >> 2) as usize, turn.next(link));
                if way.0 == t {
                    break 'ways;
                }
            }
        }
        let attaching = triangles.iter().filter(|x| x.1).map(|x| x.0);
        let first = attaching.min().unwrap_or(NONE);
        let mut least = (f64::INFINITY, 0);
        for &(by, _, value) in triangles.iter().filter(|x| x.0 >= first) {
            least = lesser(least, (value, by));
        }
        least.0
    }

    /// The edges with a radius of their own, two at a time.
    fn own_edges<const W: bool>(&mut self, edges: &[(u32, u32, u32)]) {
        for pair in edges.chunks(2) {
            let p = [pair[0], pair[pair.len() - 1]]
                .map(|(_, a, b)| [a, b].map(|v| self.points[v as usize]));
            let (r2, known) = kernels::two_edges(&[0, 1].map(|k| lanes(&p[0][k], &p[1][k])));
            for (lane, &(number, ..)) in pair.iter().enumerate() {
                let value = if !W && known.0[lane] != 0 {
                    r2.0[lane]
                } else {
                    self.own(kernels::edge_r2::<W>(&p[lane]), &p[lane])
                };
                let edge = &mut self.edges[number as usize];
                // (So far the least value of the triangles on it.)
                self.uneven |= value > edge.value;
                edge.value = value;
            }
        }
    }

    /// The values of the vertices by the sweep's rule: `-w`, or if an edge
    /// attaches the vertex the least value of its edges from the first one on
    /// that does, in lexicographic order.
    fn weighted_vertices(&mut self, coords: &[f64]) {
        // By vertex the first that attaches it, the least value of its edges
        // from there on with the other end, and whether it has edges.
        let start = (NONE, (f64::INFINITY, 0), false);
        let count = self.vertices.len();
        let mut found = memory_phase::capacity_repeat!(start, count, count as u64);
        let edges = &self.edges[1..];
        let ends = edges.iter().flat_map(|e| {
            let (a, b) = ((e.ends >> 32) as u32, e.ends as u32);
            [(a as usize, b, e.value), (b as usize, a, e.value)]
        });
        for (v, by, _) in ends.clone() {
            let (first, _, seen) = &mut found[v];
            *seen = true;
            if by < *first
                && kernels::vertex_side(&point_of(coords, v as u32), &point_of(coords, by)) < 0
            {
                *first = by;
            }
        }
        for (v, by, value) in ends.clone() {
            let (first, least, _) = &mut found[v];
            if by >= *first {
                *least = lesser(*least, (value, by));
            }
        }
        for (value, (first, least, seen)) in self.vertices.iter_mut().zip(found) {
            if !seen {
                *value = f64::NAN;
            } else if first != NONE {
                *value = least.0;
            }
        }
        self.uneven |= ends
            .into_iter()
            .any(|(v, _, value)| self.vertices[v] > value);
    }

    /// Raises every value to those of the facets, dimension by dimension, and
    /// looks for the oldest triangle on each edge again.
    #[cold]
    fn raise<const W: bool>(&mut self) {
        for e in &mut self.edges[1..] {
            for v in [e.ends as u32, (e.ends >> 32) as u32] {
                e.value = cpp_max(e.value, self.vertices[v as usize]);
            }
            e.mate = u32::MAX;
        }
        let count = self.cells.len();
        let mut place =
            memory_phase::capacity_repeat!(u128::MAX, self.edges.len(), self.edges.len() as u64);
        for h in 0..4 * count as u32 {
            let (t, k) = ((h >> 2) as usize, (h & 3) as usize);
            if self.cells[t].n[k] < h {
                continue;
            }
            let edges = self.facet_edges(h).map(|e| e as usize);
            let value = edges
                .iter()
                .fold(self.facet_value(h), |v, &e| cpp_max(v, self.edges[e].value));
            self.set_facet(h, value);
            for (e, i) in edges.into_iter().zip(FACET[k]) {
                let new = u128::from(key::<W>(value)) << 64 | u128::from(self.id(t, i));
                if new < place[e] {
                    place[e] = new;
                    self.edges[e].mate = h;
                }
            }
        }
        for tet in &mut self.tets[..count] {
            tet.value = tet.facet.iter().fold(tet.value, |v, &f| cpp_max(v, f));
        }
    }

    /// Pairs simplices with a neighbour: an edge with its oldest triangle if
    /// it is that one's youngest edge, a tetrahedron with its youngest facet
    /// if it is that one's oldest coface. Returns the edges and the
    /// tetrahedra whose pairs last.
    fn pair_neighbours(&mut self) -> [Vec<u32>; 2] {
        let mut lasting = [Vec::new(), Vec::new()];
        for i in 1..self.edges.len() {
            let h = self.edges[i].mate;
            let [mut youngest, b, c] = self.facet_edges(h);
            for e in [b, c] {
                if self.edges[e as usize].value > self.edges[youngest as usize].value {
                    youngest = e;
                }
            }
            if youngest == i as u32 {
                self.edges[i].kind = Kind::Paired;
                for (t, k) in self.sides(h) {
                    self.tets[t].paired |= 1 << k;
                }
                if self.facet_value(h) > self.edges[i].value {
                    grow::push(&mut lasting[0], i as u32);
                }
            }
        }
        for t in 0..self.cells.len() {
            let tet = &self.tets[t];
            // (Opposite the first vertex is the lexicographically last.)
            let mut youngest = 0;
            for k in 1..4 {
                if tet.facet[k] > tet.facet[youngest] {
                    youngest = k;
                }
            }
            let link = self.cells[t].n[youngest];
            let (t2, k2) = ((link >> 2) as usize, (link & 3) as usize);
            let other = self.tets[t2].value;
            if tet.value < other || (tet.value == other && self.id(t, youngest) < self.id(t2, k2)) {
                if tet.value > tet.facet[youngest] {
                    grow::push(&mut lasting[1], t as u32);
                }
                self.tets[t].mate = youngest as u8;
                self.tets[t].paired |= 1 << youngest;
                self.tets[t2].paired |= 1 << k2;
            }
        }
        lasting
    }

    /// The diagram up to `limit` over the prime field of order `field`:
    /// dimension 0 first, each dimension in the order of [`Diagram`].
    pub(super) fn pairs(mut self, field: u32, limit: f64) -> Vec<Pair> {
        let classes = self.classes(field, limit);
        // They have the values; what is left has to order them.
        self.tets = Vec::new();
        let edge = |e: u32, k| [self.edges[e as usize].ends, 0][k];
        let triangle = |h: u32, k: usize| self.facet_place(h, k);
        let tetrahedron = |t: u32, k: usize| {
            let [a, b, c, d] = self.tet_ids(t);
            [pack(a, b), pack(c, d)][k]
        };
        let (pairs, _) = in_order(classes, limit, [&edge, &triangle, &tetrahedron]);
        drop(self);
        memory_phase::capacity_collect!(pairs.iter().map(|p| Pair {
            dim: p.dimension,
            birth: p.birth,
            death: p.death,
        }))
    }

    /// The simplices up to `limit`.
    pub(super) fn rows(self, limit: f64) -> Result<AlphaRows, Error> {
        let (labels, values) = self.tables(&mut Classes::default());
        AlphaRows::new(labels, values, limit)
    }

    /// The diagram of [`Self::pairs`] with the simplices' ranks, and them.
    pub(super) fn diagram_and_rows(
        mut self,
        field: u32,
        limit: f64,
    ) -> Result<(Diagram, AlphaRows), Error> {
        let mut classes = self.classes(field, limit);
        let (labels, values) = self.tables(&mut classes);
        let word = |d: usize, i: u32, k: usize| {
            let row = &labels[d][i as usize * (d + 1)..][..d + 1];
            let vertex = |j: usize| row.get(2 * k + j).copied().unwrap_or(0);
            pack(vertex(0), vertex(1))
        };
        let words: [Words; 3] = [&|e, k| word(1, e, k), &|h, k| word(2, h, k), &|t, k| {
            word(3, t, k)
        }];
        let (mut pairs, starts) = in_order(classes, limit, words);
        AlphaRows::new(labels, values, limit).map(|rows| {
            let ranks = rows.ranks();
            for p in &mut pairs {
                let d = p.dimension as usize;
                p.birth_cell = ranks[d][p.birth_cell as usize];
                p.death_cell = p.death_cell.map(|i| ranks[d + 1][i as usize]);
            }
            // One list for each dimension of the rows.
            let starts = starts[..rows.dimension() + 2].to_vec();
            (Diagram::from_parts(pairs, starts), rows)
        })
    }

    /// The classes that last.
    fn classes(&mut self, field: u32, limit: f64) -> Classes {
        #[cfg(target_arch = "wasm32")]
        memory_phase::set(7);
        let [edges, tets] = self.pair_neighbours();
        let (joining, triangles) = self.voids(limit);
        let mut components = memory_phase::capacity_vec!(self.sites.len(), self.sites.len() as u64);
        let creators = self.components(limit, &mut components);
        for (&e, place) in creators.iter().zip(0u32..) {
            self.edges[e as usize].mate = place;
        }
        let destroyers = if field == 2 {
            self.destroyers(&Z2, creators.len(), &triangles)
        } else {
            self.destroyers(&Zp::new(field), creators.len(), &triangles)
        };
        // Now their values, then only what orders them: at every time as
        // little as possible is in memory.
        self.edge_of = Vec::new();
        let count = edges.len() + creators.len();
        let mut cycles = memory_phase::capacity_vec!(count, count as u64);
        for e in edges {
            let Edge { value, mate, .. } = self.edges[e as usize];
            Class::add(&mut cycles, value, self.facet_value(mate), [e, mate]);
        }
        for (e, j) in creators.into_iter().zip(destroyers) {
            let (h, death) = match triangles.get(j as usize) {
                Some(&h) => (h, self.facet_value(h)),
                None => (NONE, f64::INFINITY),
            };
            Class::add(&mut cycles, self.edges[e as usize].value, death, [e, h]);
        }
        let count = tets.len() + joining.len();
        let mut voids = memory_phase::capacity_vec!(count, count as u64);
        let mate = |t: u32| t << 2 | u32::from(self.tets[t as usize].mate);
        let paired = tets.into_iter().map(|t| [mate(t), t]);
        for [h, t] in paired.chain(joining) {
            let death = self.tets[t as usize].value;
            Class::add(&mut voids, self.facet_value(h), death, [h, t]);
        }
        [components, cycles, voids]
    }

    /// The simplices by dimension: their vertices' input indices and their
    /// values. Those of `classes` get their numbers here for their names.
    fn tables(mut self, classes: &mut Classes) -> ([Vec<u32>; 4], [Vec<f64>; 4]) {
        #[cfg(target_arch = "wasm32")]
        memory_phase::set(6);
        self.edge_of = Vec::new();
        // By input index the number of a vertex, and by tetrahedron that of
        // the first triangle it names (its bits have been read).
        let mut vertices = 0;
        let vertex: Vec<u32> = memory_phase::capacity_collect!(self.vertices.iter().map(|v| {
            let number = vertices;
            vertices += u32::from(!v.is_nan());
            number
        }));
        let mut triangles = 0;
        for (t, cell) in self.cells.iter().enumerate() {
            self.tets[t].bits = triangles;
            triangles += named(t, cell).count_ones();
        }
        let number = |dimension: u32, name: u32| match dimension {
            0 => vertex[name as usize],
            1 => name - 1,
            2 => {
                // (Here the other side may be the name.)
                let behind = self.cells[(name >> 2) as usize].n[(name & 3) as usize];
                let h = name.min(behind);
                let t = (h >> 2) as usize;
                let before = named(t, &self.cells[t]) & ((1 << (h & 3)) - 1);
                self.tets[t].bits + before.count_ones()
            }
            _ => name,
        };
        for (classes, dimension) in classes.iter_mut().zip(0..) {
            for Class { by, .. } in classes {
                by[0] = number(dimension, by[0]);
                if by[1] != NONE {
                    by[1] = number(dimension + 1, by[1]);
                }
            }
        }
        // As little as possible is in memory at every time here too.
        let mut labels: [Vec<u32>; 4] = Default::default();
        let mut values: [Vec<f64>; 4] = Default::default();
        let edges = &self.edges[1..];
        labels[1] = memory_phase::capacity_collect!(edges
            .iter()
            .flat_map(|e| [(e.ends >> 32) as u32, e.ends as u32]));
        values[1] = memory_phase::capacity_collect!(edges.iter().map(|e| e.value));
        self.edges = Vec::new();
        for (&value, v) in self.vertices.iter().zip(0u32..) {
            if !value.is_nan() {
                grow::push(&mut labels[0], v);
                grow::push(&mut values[0], value);
            }
        }
        let count = triangles as usize;
        values[2] = memory_phase::capacity_vec!(count, count as u64);
        values[2].extend(self.triangles_named().map(|h| self.facet_value(h)));
        let tets = &self.tets[..self.cells.len()];
        values[3] = memory_phase::capacity_collect!(tets.iter().map(|t| t.value));
        self.tets = Vec::new();
        labels[2] = memory_phase::capacity_vec!(3 * count, 3 * count as u64);
        labels[2].extend(self.triangles_named().flat_map(|h| self.facet_ids(h)));
        let count = self.cells.len() as u32;
        labels[3] = memory_phase::capacity_collect!((0..count).flat_map(|t| self.tet_ids(t)));
        (labels, values)
    }

    /// The names of the triangles.
    fn triangles_named(&self) -> impl Iterator<Item = u32> + '_ {
        self.cells.iter().enumerate().flat_map(|(t, cell)| {
            let names = named(t, cell);
            (0..4)
                .filter(move |k| names >> k & 1 == 1)
                .map(move |k| (t as u32) << 2 | k)
        })
    }

    /// H0, by the elder rule. Returns the edges left over that join nothing,
    /// in order: each creates an H1 class.
    fn components(&mut self, limit: f64, out: &mut Vec<Class>) -> Vec<u32> {
        let mut names = Vec::new();
        for (e, i) in self.edges.iter().zip(0u32..) {
            if e.kind == Kind::Left && e.value <= limit {
                grow::push(&mut names, i);
            }
        }
        let edge = |i: u32| &self.edges[i as usize];
        sort_by_words(&mut names, |i| order_key(edge(i).value), 1, &|i, _| {
            edge(i).ends
        });
        let place = |v: u32| (order_key(self.vertices[v as usize]), v);
        let mut parent: Vec<u32> = memory_phase::capacity_collect!(0..self.vertices.len() as u32);
        names.retain(|&i| {
            let e = &mut self.edges[i as usize];
            let a = find(&mut parent, (e.ends >> 32) as u32);
            let b = find(&mut parent, e.ends as u32);
            if a == b {
                return true;
            }
            e.kind = Kind::Joins;
            let (elder, younger) = if place(a) < place(b) { (a, b) } else { (b, a) };
            parent[younger as usize] = elder;
            let birth = self.vertices[younger as usize];
            Class::add(out, birth, e.value, [younger, i]);
            false
        });
        // (Where there is no vertex the value is NaN.)
        let mut eldest: Vec<u32> = (0..parent.len() as u32)
            .filter(|&v| parent[v as usize] == v && self.vertices[v as usize] <= limit)
            .collect();
        // (They come in order of their vertices.)
        sort_by_words(
            &mut eldest,
            |v| order_key(self.vertices[v as usize]),
            0,
            &|_, _| 0,
        );
        for v in eldest {
            let birth = self.vertices[v as usize];
            Class::add(out, birth, f64::INFINITY, [v, NONE]);
        }
        names
    }

    /// H2, by the elder rule from the youngest triangle down on the graph of
    /// the tetrahedra and the outside. Returns the lasting pairs, each a
    /// triangle and a tetrahedron, and the triangles left over that join
    /// nothing, in order up to `limit`: each destroys an H1 class.
    fn voids(&self, limit: f64) -> (Vec<[u32; 2]>, Vec<u32>) {
        let mut parent = memory_phase::capacity_vec!(self.tets.len(), self.tets.len() as u64);
        let mut names = Vec::new();
        for ((cell, tet), t) in self.cells.iter().zip(&self.tets).zip(0u32..) {
            parent.push(match cell.n.get(usize::from(tet.mate)) {
                Some(link) => link >> 2,
                None => t,
            });
            let mut open = !tet.paired & 15;
            while open != 0 {
                let k = open.trailing_zeros();
                open &= open - 1;
                let h = t << 2 | k;
                if cell.n[k as usize] > h {
                    grow::push(&mut names, h);
                }
            }
        }
        parent.push(self.cells.len() as u32);
        sort_by_words(
            &mut names,
            |h| order_key(self.facet_value(h)),
            2,
            &|h, k| self.facet_place(h, k),
        );
        let value = |t: u32| self.tets[t as usize].value;
        // (The outside alone has the value infinity.)
        let is_older = |a: u32, b: u32| {
            value(a) < value(b) || (value(a) == value(b) && self.tet_ids(a) < self.tet_ids(b))
        };
        let (mut lasting, mut left) = (Vec::new(), Vec::new());
        for &h in names.iter().rev() {
            let [a, b] = self.sides(h).map(|(t, _)| find(&mut parent, t as u32));
            if a != b {
                let (older, younger) = if is_older(a, b) { (a, b) } else { (b, a) };
                parent[older as usize] = younger;
                if value(older) > self.facet_value(h) {
                    grow::push(&mut lasting, [h, older]);
                }
            } else if self.facet_value(h) <= limit {
                grow::push(&mut left, h);
            }
        }
        left.reverse();
        (lasting, left)
    }

    /// H1 of the edges and triangles left over: by edge, in order, the place in
    /// `triangles` of the one that destroys its class ([`NONE`]: none does).
    fn destroyers<F: Field>(&self, f: &F, edges: usize, triangles: &[u32]) -> Vec<u32> {
        let mut columns = self.boundaries(f, triangles);
        let mut taken = memory_phase::capacity_repeat!(NONE, edges, edges as u64);
        let mut work = MinHeap::new();
        for j in 0..triangles.len() {
            // (A boundary is a cycle; one that is not a sum of older
            // boundaries has an edge that creates a class.)
            let mut range = columns.range[j].clone();
            let (mut youngest, mut x) = columns.entries[range.start];
            if taken[youngest as usize] != NONE {
                // The heap gives the least key first.
                let key = |e: u32| u64::from(!e);
                work.clear();
                for &(e, c) in &columns.entries[range] {
                    work.push(Entry { key: key(e), c });
                }
                loop {
                    let top = work.pop_pivot(f).expect("a class to destroy");
                    (youngest, x) = (!(top.key as u32), top.c);
                    let owner = taken[youngest as usize];
                    if owner == NONE {
                        break;
                    }
                    let by = f.neg(x);
                    let Range { start, end } = columns.range[owner as usize];
                    for &(e, c) in &columns.entries[start + 1..end] {
                        work.push(Entry {
                            key: key(e),
                            c: f.mul(c, by),
                        });
                    }
                }
                range = columns.entries.len()..0;
                grow::push(&mut columns.entries, (youngest, x));
                while let Some(e) = work.pop_pivot(f) {
                    grow::push(&mut columns.entries, (!(e.key as u32), e.c));
                }
                range.end = columns.entries.len();
                columns.range[j] = range.clone();
            }
            if !F::IS_Z2 {
                let inverse = f.inv(x);
                for e in &mut columns.entries[range] {
                    e.1 = f.mul(e.1, inverse);
                }
            }
            taken[youngest as usize] = j as u32;
        }
        taken
    }

    /// The boundaries of `triangles` in terms of the edges left over that
    /// create a class. An edge paired with a neighbour is replaced by the
    /// rest of that triangle's boundary, the youngest first; the triangles are
    /// taken in the order of their names, neighbours in space together.
    fn boundaries<F: Field>(&self, f: &F, triangles: &[u32]) -> Columns<F::E> {
        let mut order: Vec<u32> = memory_phase::capacity_collect!(0..triangles.len() as u32);
        let name = |j: u32| triangles[j as usize].into();
        sort_by_words(&mut order, name, 0, &|_, _| 0);
        let mut columns = Columns {
            entries: Vec::new(),
            range: memory_phase::capacity_repeat!(0..0, triangles.len(), triangles.len() as u64),
        };
        let mut work = Working {
            near: memory_phase::capacity_vec!(NEAR, NEAR as u64),
            far: BinaryHeap::new(),
        };
        for j in order {
            let h = triangles[j as usize];
            let start = columns.entries.len();
            // The boundary has the signs + - + from the last edge.
            for (i, e) in self.facet_edges(h).into_iter().enumerate() {
                self.add(&mut work, e, f.sign(i == 1));
            }
            while let Some((e, x)) = work.pop(f, &self.edges) {
                let edge = &self.edges[e as usize];
                if edge.kind == Kind::Left {
                    grow::push(&mut columns.entries, (edge.mate, x));
                    continue;
                }
                let rest = self.facet_edges(edge.mate);
                let by = if rest[1] == e { x } else { f.neg(x) };
                for (i, other) in rest.into_iter().enumerate() {
                    if other != e {
                        self.add(&mut work, other, if i == 1 { f.neg(by) } else { by });
                    }
                }
            }
            columns.range[j as usize] = start..columns.entries.len();
        }
        columns
    }

    #[inline(always)]
    fn add<E: Copy + Ord>(&self, work: &mut Working<E>, e: u32, x: E) {
        let edge = &self.edges[e as usize];
        if edge.kind != Kind::Joins {
            work.push(&self.edges, (order_key(edge.value), e, x));
        }
    }
}

/// No simplex.
const NONE: u32 = u32::MAX;

/// Bit `k`: tetrahedron `t` gives its facet `k` the name.
#[inline(always)]
fn named(t: usize, cell: &Cell) -> u32 {
    (0..4).fold(0, |names, k| {
        names | u32::from(cell.n[k] > (t << 2 | k) as u32) << k
    })
}

/// Columns end to end, the entries of each from the youngest to the oldest.
struct Columns<E> {
    entries: Vec<(u32, E)>,
    range: Vec<Range<usize>>,
}

/// A sum of edges in no order, each with the key of its value. Most have a
/// few entries, and looking through all of them for the youngest is faster
/// than keeping them sorted. When there are more than [`NEAR`], they move to a
/// heap.
struct Working<E> {
    near: Vec<(u64, u32, E)>,
    /// (In the order of the edges; entries of one edge may stand in any.)
    far: BinaryHeap<(u64, u64, u32, E)>,
}

const NEAR: usize = 24;

impl<E: Copy + Ord> Working<E> {
    #[inline(always)]
    fn push(&mut self, edges: &[Edge], new: (u64, u32, E)) {
        if self.near.len() == NEAR {
            self.move_far(edges);
        }
        self.near.push(new);
    }

    #[cold]
    #[inline(never)]
    fn move_far(&mut self, edges: &[Edge]) {
        let far = |(key, e, x): (u64, u32, E)| (key, edges[e as usize].ends, e, x);
        grow::heap_extend(&mut self.far, self.near.drain(..).map(far));
    }

    /// Takes out the youngest edge with a coefficient other than zero.
    #[inline(always)]
    fn pop<F: Field<E = E>>(&mut self, f: &F, edges: &[Edge]) -> Option<(u32, E)> {
        let (mut youngest, mut top, mut tie) = (0, 0, false);
        for (i, e) in self.near.iter().enumerate() {
            tie = (tie & (e.0 <= top)) | (e.0 == top);
            (youngest, top) = if e.0 > top { (i, e.0) } else { (youngest, top) };
        }
        if tie || self.near.is_empty() || self.far.peek().is_some_and(|e| e.0 >= top) {
            return self.pop_equal(f, edges);
        }
        let (_, e, x) = self.near.swap_remove(youngest);
        Some((e, x))
    }

    /// [`Self::pop`] with equal values, or a part in the heap.
    #[inline(never)]
    fn pop_equal<F: Field<E = E>>(&mut self, f: &F, edges: &[Edge]) -> Option<(u32, E)> {
        loop {
            let place = |e: &(u64, u32, E)| (e.0, edges[e.1 as usize].ends, e.1);
            let near = self.near.iter().map(place).max();
            let far = self.far.peek().map(|e| (e.0, e.1, e.2));
            let (.., youngest) = near.max(far)?;
            let (mut sum, mut odd) = (f.zero(), false);
            self.near.retain(|&(_, e, x)| {
                if e == youngest {
                    (sum, odd) = (f.add(sum, x), !odd);
                }
                e != youngest
            });
            while self.far.peek().is_some_and(|e| e.2 == youngest) {
                let (.., x) = self.far.pop().expect("one was seen");
                (sum, odd) = (f.add(sum, x), !odd);
            }
            if if F::IS_Z2 { odd } else { !f.is_zero(sum) } {
                return Some((youngest, sum));
            }
        }
    }
}

/// A persistence pair that lasts, with the simplices that create and destroy
/// the class ([`NONE`]: nothing does).
struct Class {
    birth: f64,
    death: f64,
    by: [u32; 2],
}

impl Class {
    #[inline(always)]
    fn add(classes: &mut Vec<Class>, birth: f64, death: f64, by: [u32; 2]) {
        if death > birth {
            grow::push(classes, Class { birth, death, by });
        }
    }

    fn pair(&self, dimension: u32) -> DiagramPair {
        DiagramPair {
            dimension,
            birth: self.birth,
            death: self.death,
            birth_cell: self.by[0],
            death_cell: Some(self.by[1]).filter(|&destroyer| destroyer != NONE),
        }
    }
}

/// The classes of dimensions 0, 1 and 2 that last: of dimension 0 those up to
/// the limit in the order of [`Diagram`], of the others all, in no order.
type Classes = [Vec<Class>; 3];

/// The two words by which simplices of one dimension and one value are in order.
type Words<'a> = &'a dyn Fn(u32, usize) -> u64;

/// The pairs up to `limit` in the order of [`Diagram`], and where the
/// dimensions 0 to 3 start and the last one ends. The cells are the simplices'
/// names in `classes`.
fn in_order(
    [components, cycles, voids]: Classes,
    limit: f64,
    [edges, triangles, tetrahedra]: [Words; 3],
) -> (Vec<DiagramPair>, [usize; 5]) {
    let count = components.len() + cycles.len() + voids.len();
    let mut out = memory_phase::capacity_vec!(count, count as u64);
    out.extend(components.into_iter().map(|class| class.pair(0)));
    let first_cycle = out.len();
    write(&mut out, 1, limit, &cycles, [edges, triangles]);
    let first_void = out.len();
    write(&mut out, 2, limit, &voids, [triangles, tetrahedra]);
    let end = out.len();
    (out, [0, first_cycle, first_void, end, end])
}

/// Writes the pairs of one dimension up to `limit`: what is destroyed above it
/// is essential.
fn write(
    out: &mut Vec<DiagramPair>,
    dimension: u32,
    limit: f64,
    classes: &[Class],
    [creators, destroyers]: [Words; 2],
) {
    let (mut finite, mut essential) = (Vec::new(), Vec::new());
    for (c, i) in classes.iter().zip(0u32..) {
        if c.birth > limit {
            continue;
        }
        let stays = c.by[1] == NONE || c.death > limit;
        grow::push(if stays { &mut essential } else { &mut finite }, i);
    }
    let class = |i: u32| &classes[i as usize];
    sort_by_words(&mut finite, |i| order_key(class(i).death), 2, &|i, k| {
        destroyers(class(i).by[1], k)
    });
    sort_by_words(&mut essential, |i| order_key(class(i).birth), 2, &|i, k| {
        creators(class(i).by[0], k)
    });
    // (There is room for all classes.)
    out.extend(finite.into_iter().map(|i| class(i).pair(dimension)));
    out.extend(essential.into_iter().map(|i| {
        let &Class { birth, by, .. } = class(i);
        let death = f64::INFINITY;
        Class {
            birth,
            death,
            by: [by[0], NONE],
        }
        .pair(dimension)
    }));
}

/// Two vertices as one word that sorts like the pair.
#[inline(always)]
fn pack(a: u32, b: u32) -> u64 {
    u64::from(a) << 32 | u64::from(b)
}

/// The lesser of two values with a number each; of equal ones that with the
/// lower number (0 and -0 are equal, and differ).
#[inline(always)]
fn lesser(a: (f64, u32), b: (f64, u32)) -> (f64, u32) {
    if b.0 < a.0 || (b.0 == a.0 && b.1 < a.1) {
        b
    } else {
        a
    }
}

/// How many simplices wait for a kernel that takes two at a time.
const BATCH: usize = 64;

/// Two points, one per lane.
#[inline(always)]
fn lanes(a: &WeightedPoint, b: &WeightedPoint) -> [F64x2; 3] {
    [
        F64x2([a.p[0], b.p[0]]),
        F64x2([a.p[1], b.p[1]]),
        F64x2([a.p[2], b.p[2]]),
    ]
}

/// The place of a value in the order. Without weights the values of edges and
/// triangles are positive.
#[inline(always)]
fn key<const W: bool>(value: f64) -> u64 {
    if W {
        order_key(value)
    } else {
        value.to_bits()
    }
}

fn find(parent: &mut [u32], mut v: u32) -> u32 {
    while parent[v as usize] != v {
        let up = parent[parent[v as usize] as usize];
        parent[v as usize] = up;
        v = up;
    }
    v
}

#[cfg(test)]
mod tests {
    use super::super::weighted::{checked_frame, IN_SPACE};
    use super::super::{
        alpha_boundary_flat, alpha_bulk, alpha_complex, alpha_diagram_and_complex,
        alpha_persistence, FlatSimplices,
    };
    use super::*;
    use crate::triangulation::{linked_triangulation_3d, CELLS_OVERRIDE};
    use std::collections::{BTreeMap, BTreeSet};

    fn rng(seed: u64) -> impl FnMut() -> f64 {
        let mut s = seed;
        move || {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    fn complex(coords: &[f64]) -> Complex {
        let t = linked_triangulation_3d(coords, IN_SPACE).unwrap().unwrap();
        let vertices: BTreeSet<u32> = t.cells.iter().flat_map(|c| c.v).collect();
        let edges = t.cells.len() + vertices.len() + t.hull / 2;
        let c = if coords.chunks_exact(4).any(|c| c[3] != 0.0) {
            Complex::new::<true>(coords, t)
        } else {
            Complex::new::<false>(coords, t)
        };
        // (And number 0.)
        assert_eq!(c.edges.len(), edges);
        c
    }

    type Uniform<'a> = &'a mut dyn FnMut() -> f64;

    /// Clouds in general position and with ties of every kind, `n` points.
    fn clouds(n: usize) -> Vec<(&'static str, Vec<f64>)> {
        let mut u = rng(436);
        let tau = std::f64::consts::TAU;
        let grid = |i: usize| [i % 6, i / 6 % 6, i / 36].map(|x| x as f64);
        let mut cloud = |name, point: &mut dyn FnMut(usize, Uniform) -> [f64; 4]| {
            (name, (0..n).flat_map(|i| point(i, &mut u)).collect())
        };
        let on_sphere = |u: Uniform| {
            let (z, t) = (2.0 * u() - 1.0, tau * u());
            let s = (1.0 - z * z).sqrt();
            [s * t.cos(), s * t.sin(), z]
        };
        vec![
            cloud("cube", &mut |_, u| [u(), u(), u(), 0.0]),
            cloud("weighted cube", &mut |_, u| [u(), u(), u(), 0.03 * u()]),
            // Balls that swallow points.
            cloud("heavy", &mut |i, u| {
                [u(), u(), u(), if i % 7 == 0 { 0.2 * u() } else { 0.0 }]
            }),
            cloud("lattice", &mut |i, _| {
                let [x, y, z] = grid(i);
                [x, y, z, 0.0]
            }),
            cloud("weighted lattice", &mut |i, _| {
                let [x, y, z] = grid(i);
                [x, y, z, 0.25 * (i % 5) as f64]
            }),
            cloud("nearly a lattice", &mut |i, u| {
                let [x, y, z] = grid(i).map(|x| x + 1e-15 * u());
                [x, y, z, 0.0]
            }),
            cloud("sphere", &mut |_, u| {
                let [x, y, z] = on_sphere(u);
                [x, y, z, 0.0]
            }),
            cloud("weighted sphere", &mut |_, u| {
                let [x, y, z] = on_sphere(u);
                [x, y, z, 0.01 * u()]
            }),
            cloud("rings", &mut |i, _| {
                let t = tau * (i % 24) as f64 / 24.0;
                [t.cos(), t.sin(), (i / 24) as f64 * 0.25, 0.0]
            }),
            cloud("repeated", &mut |_, u| {
                let [x, y, z] = [u(), u(), u()].map(|x| (4.0 * x).floor());
                [x, y, z, (2.0 * u()).floor()]
            }),
        ]
    }

    /// The diagram, which has the same pairs as by the ordered boundary
    /// matrix, to the bit and in the same order. So has the one beside the
    /// complex, with the same cells, and the rows are those of the tables.
    fn checked(coords: &[f64], cutoff: f64, field: i32, what: &str) -> Vec<Pair> {
        let what = format!("{what}, cutoff {cutoff}, field {field}");
        let bits = |pairs: &[Pair]| -> Vec<(u32, u64, u64)> {
            let of = |p: &Pair| (p.dim, p.birth.to_bits(), p.death.to_bits());
            pairs.iter().map(of).collect()
        };
        let pairs = alpha_persistence(coords, cutoff, None, field).unwrap().0;
        let bulk = alpha_bulk(coords, cutoff).unwrap();
        let expected = bulk.persistence(field).unwrap();
        assert_eq!(bits(&pairs), bits(&expected.to_pairs()), "{what}");

        let both = alpha_diagram_and_complex(coords, cutoff, None, field).unwrap();
        assert_eq!(both.diagram, expected, "{what}");
        assert_eq!(bits(&both.diagram.to_pairs()), bits(&pairs), "{what}");
        let alone = alpha_complex(coords, cutoff, None).unwrap().0;
        for complex in [&both.complex, &alone] {
            let mut flat = FlatSimplices {
                offsets: vec![0],
                ..FlatSimplices::default()
            };
            for (row, value) in complex.rows() {
                flat.vertices.extend(row.iter().map(|&v| v as i32));
                flat.offsets.push(flat.vertices.len() as u32);
                flat.values.push(value);
            }
            let bits = |values: &[f64]| values.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
            let tables = bulk.flat();
            assert_eq!(complex.vertex_entries() as usize, flat.vertices.len());
            assert_eq!(bits(&flat.values), bits(&tables.values), "{what}");
            assert_eq!(flat, tables, "{what}");
        }
        pairs
    }

    /// For cutoffs between, at and just below endpoints.
    #[test]
    fn the_diagram_is_that_of_the_ordered_boundary() {
        // By dimension, the classes that end and those that do not.
        let mut classes = [[0; 2]; 3];
        let (mut attached, mut hidden, mut raised) = (0, 0, 0);
        for n in [4, 5, 9, 30, 150, 260] {
            for (name, coords) in clouds(n) {
                if checked_frame(&coords).unwrap().rank < 3 {
                    continue;
                }
                let c = complex(&coords);
                raised += usize::from(c.uneven);
                for (i, v) in c.vertices.iter().enumerate() {
                    hidden += usize::from(v.is_nan());
                    attached += usize::from(*v > -coords[4 * i + 3]);
                }
                let all = alpha_persistence(&coords, 0.0, None, 2).unwrap().0;
                let mut ends: Vec<f64> = all.iter().map(|p| p.death).collect();
                ends.retain(|&x| x > 0.0 && x < f64::INFINITY);
                ends.sort_unstable_by(f64::total_cmp);
                let mut cutoffs = vec![f64::INFINITY];
                for share in [0.1, 0.5, 0.9] {
                    if let Some(&x) = ends.get((share * ends.len() as f64) as usize) {
                        cutoffs.extend([x, x * (1.0 - 1e-9)]);
                    }
                }
                for cutoff in cutoffs {
                    for field in [2, 3, 5] {
                        for p in checked(&coords, cutoff, field, &format!("{name}, {n} points")) {
                            let essential = usize::from(p.death == f64::INFINITY);
                            classes[p.dim as usize][essential] += 1;
                        }
                    }
                }
            }
        }
        assert!(
            classes.iter().flatten().all(|&count| count > 100),
            "{classes:?}"
        );
        assert!(
            attached > 0 && hidden > 0 && raised > 0,
            "{attached} attached and {hidden} hidden vertices, {raised} raised clouds"
        );
    }

    #[test]
    fn a_radius_out_of_range_is_left_to_the_filtration() {
        for (exponent, message) in [
            (-540, super::super::UNDERFLOW),
            (515, super::super::OVERFLOW),
        ] {
            let s = 2f64.powi(exponent);
            let mut coords = [0.0; 16];
            for k in 0..3 {
                coords[4 * (k + 1) + k] = s;
            }
            let t = linked_triangulation_3d(&coords, IN_SPACE).unwrap().unwrap();
            assert!(Complex::of(&coords, t).is_none());
            let expected = alpha_boundary_flat(&coords, 0.0, None).err().unwrap();
            assert!(expected.to_string().contains(message));
            let [pairs, both, rows] = errors(&coords, None, 2);
            assert_eq!([&pairs, &both, &rows], [&expected; 3]);
        }
    }

    /// Four of these points are in a plane but for 2^-546 of their distances:
    /// the radius of their sphere is a double, its square is not.
    #[test]
    fn the_radius_of_a_nearly_flat_tetrahedron_out_of_range_is_refused() {
        let points = [
            [2.0, 0.0, -1.0],
            [0.0, 0.0, 0.0],
            [-1.0, 3.0, 0.0],
            [0.0, 0.0, 2.0],
            [3.0, -2f64.powi(-546), 3.0],
            [0.0, 3.0, 2.0],
        ];
        let row = |p: [f64; 3]| [p[0], p[1], p[2], 0.0].map(|x| x * 2f64.powi(48));
        let coords: Vec<f64> = points.into_iter().flat_map(row).collect();
        let expected = alpha_boundary_flat(&coords, 0.0, None).err().unwrap();
        assert!(expected.to_string().contains(super::super::OVERFLOW));
        let [pairs, both, rows] = errors(&coords, None, 2);
        assert_eq!([&pairs, &both, &rows], [&expected; 3]);
    }

    /// Of the diagram, the diagram with the complex, and the complex.
    fn errors(coords: &[f64], tolerance: Option<f64>, field: i32) -> [Error; 3] {
        [
            alpha_persistence(coords, 0.0, tolerance, field).err(),
            alpha_diagram_and_complex(coords, 0.0, tolerance, field).err(),
            alpha_complex(coords, 0.0, tolerance).err(),
        ]
        .map(|error| error.unwrap_or(Error::InvalidInput(String::new())))
    }

    /// A squared radius too near to the middle between two doubles for the
    /// kernel that takes two tetrahedra.
    #[test]
    fn a_radius_that_may_round_either_way_is_the_same() {
        let mut u = rng(20);
        let mut open = 0;
        for _ in 0..600_000 {
            // As flat as the second tier allows.
            let mut p = [[(); 3]; 4].map(|p| p.map(|()| u()));
            let height = 10f64.powf(-7.0 - 1.5 * u());
            p[3] = [0, 1, 2].map(|c| p[0][c] + p[1][c] - p[2][c] + height * u());
            let twice = p.map(|p| {
                let p = WeightedPoint { p, w: 0.0 };
                lanes(&p, &p)
            });
            let found = kernels::two_tetrahedra(&twice);
            let known = kernels::two_radii(&twice, found.value).1;
            let facets = found.bits.0[0] & u64::from(kernels::FACETS_KNOWN) != 0;
            let radius = found.bits.0[0] & u64::from(kernels::RADIUS_KNOWN) != 0;
            if facets && !radius && known.0[0] == 0 {
                open += 1;
                let coords: Vec<f64> = p.iter().flat_map(|p| [p[0], p[1], p[2], 0.0]).collect();
                checked(&coords, 0.0, 2, "flat");
            }
        }
        assert!(open > 5, "{open} radii");
    }

    /// The errors of the filtration come first and in its order, a refused
    /// field last.
    #[test]
    fn errors_are_those_of_the_ordered_boundary() {
        let points = [
            0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.,
        ];
        let [mut negative, mut infinite] = [points; 2];
        (negative[7], infinite[4]) = (-1.0, f64::INFINITY);
        // (In a plane, so the triangulation in space does not meet it first.)
        let tiny = 2f64.powi(-600);
        let flat = [0., 0., 0., 0., 1., tiny, 0., 0., tiny, 1., 0., 0.];
        for (coords, tolerance, most, field, message) in [
            (
                &points[..],
                Some(-1.0),
                None,
                4,
                "relativeProjectionTolerance",
            ),
            (&points[..3], None, None, 4, "multiple of 4"),
            (&negative[..], None, None, 4, "non-negative"),
            (&infinite[..], None, None, 4, "must be finite"),
            (&points[..], None, Some(4), 2, "more than 4 tetrahedra"),
            (&points[..], None, Some(4), 4, "more than 4 tetrahedra"),
            (&flat[..], None, None, 4, "orientations could underflow"),
            (&points[..], None, None, 4, "prime"),
        ] {
            CELLS_OVERRIDE.set(most);
            let expected = alpha_boundary_flat(coords, 0.0, tolerance)
                .and_then(|(boundary, _)| boundary.into_diagram(field))
                .err()
                .unwrap();
            assert!(expected.to_string().contains(message), "{expected}");
            let [pairs, both, rows] = errors(coords, tolerance, field);
            assert_eq!([&pairs, &both], [&expected; 2]);
            // (The complex alone has no field.)
            if message != "prime" {
                assert_eq!(rows, expected);
            }
            CELLS_OVERRIDE.set(None);
        }
    }

    /// Behind the way out is the neighbour with that facet and a new vertex.
    /// There the edge is the same, the new vertex is the third, and the way
    /// out is opposite the vertex that was the third.
    #[test]
    fn a_turn_goes_on_around_its_edge() {
        for state in 0..12 {
            let turn = Turn::new(state);
            assert_eq!(turn.0, START[state >> 1][state & 1].0);
            let (edge, out, third) = (turn.edge(), turn.out(), turn.third());
            let [a, b] = ENDS[edge];
            assert_eq!([a, b, out, third].iter().sum::<usize>(), 6);
            assert_eq!(EDGE[a][b] + EDGE[out][third], 5);
            for (k, l) in ENDS.iter().flat_map(|&[k, l]| [(k, l), (l, k)]) {
                let attached = kernels::angle_bit(k, l);
                assert_eq!(turn.attaches(attached), (k, l) == (out, third));
            }
            for new in 0..4 {
                // The vertices there, by their place here.
                let mut there: Vec<usize> = (0..4).filter(|&v| v != out).collect();
                there.insert(new, 4);
                let next = turn.next(new as u32);
                assert_eq!(ENDS[next.edge()].map(|v| there[v]), [a, b]);
                assert_eq!((there[next.out()], there[next.third()]), (third, 4));
            }
        }
    }

    /// The working column is a sum of edges: over F2 and F3, with equal
    /// values and entries that cancel, with and without the heap.
    #[test]
    fn a_working_column_gives_the_youngest_edge_first() {
        fn check<F: Field>(f: &F, coefficients: &[F::E], u: &mut impl FnMut() -> f64) {
            let edges: Vec<Edge> = (0..90u32)
                .map(|i| Edge {
                    value: f64::from(i / 3 % 20),
                    ends: u64::from(1000 - i),
                    mate: 0,
                    kind: Kind::Left,
                })
                .collect();
            let place = |e: u32| (edges[e as usize].value as u32, edges[e as usize].ends, e);
            let (mut heaps, mut lists, mut cancelled) = (0, 0, 0);
            for round in 0..200 {
                let mut work = Working {
                    near: Vec::new(),
                    far: BinaryHeap::new(),
                };
                let mut sum = BTreeMap::new();
                for _ in 0..[4, 20, 60][round % 3] {
                    // Pushes and pops alternate, and an edge comes back.
                    for _ in 0..1 + (3.0 * u()) as usize {
                        let e = ([6.0, 90.0][round % 2] * u()) as u32;
                        let x = coefficients[(coefficients.len() as f64 * u()) as usize];
                        work.push(&edges, (order_key(edges[e as usize].value), e, x));
                        let entry = sum.entry(place(e)).or_insert((f.zero(), false));
                        *entry = (f.add(entry.0, x), !entry.1);
                    }
                    if work.far.is_empty() {
                        lists += 1;
                    } else {
                        heaps += 1;
                    }
                    if u() < 0.3 {
                        let popped = work.pop(f, &edges);
                        let mut expected = None;
                        while let Some(((.., e), (x, odd))) = sum.pop_last() {
                            if if F::IS_Z2 { odd } else { !f.is_zero(x) } {
                                expected = Some((e, x));
                                break;
                            }
                            cancelled += 1;
                        }
                        assert_eq!(popped, expected);
                    }
                }
            }
            assert!(heaps > 100 && lists > 100 && cancelled > 100);
        }
        let mut u = rng(24);
        check(&Z2, &[Z2.one()], &mut u);
        let f = Zp::new(3);
        check(&f, &[f.one(), f.neg(f.one())], &mut u);
    }
}
