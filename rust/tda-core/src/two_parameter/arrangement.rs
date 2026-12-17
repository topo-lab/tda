//! The augmented arrangement of a presented module ([32](https://topolab.ai/tda/docs/references/#lesnick-and-wright-2015): anchors and the arrangement in section 3.1, barcode
//! templates in 3.3, Querying the Augmented Arrangement ([32](https://topolab.ai/tda/docs/references/#lesnick-and-wright-2015), Theorem 4.1). The templates use vineyard
//! updates in 6, reductions from scratch in 8.1): the lines of non-negative
//! slope cut into cells, each with a barcode template, so that the barcode
//! along any line is read off its cell's template with one push per grade
//! instead of a reduction.
//!
//! # Why a template suffices
//!
//! Along a line `L`, the barcode of the module is the reduction of its
//! presentation with every grade `g` replaced by its push `L(g)`, the first
//! point of `L` above `g` ([`super::Line::push`]); it depends only on the
//! order of the pushes. Comparable grades are pushed in their order. Two
//! incomparable grades `a = (a1, a2)` and `b = (b1, b2)`, `a1 < b1` and
//! `a2 > b2`, are pushed together exactly when `L` passes through their
//! least upper bound `u = (b1, a2)`, and `a` comes first when `L` passes
//! above `u`, `b` when below. The *anchors* are these bounds, and the
//! side of `L` relative to each anchor fixes one order of the generators
//! and one of the relations for every line on that side of all of them.
//! The pairing of the reduction along those orders, as pairs of grades, is
//! the cell's template: the barcode along `L` is `[L(a), L(b))` for each
//! pair, empty intervals left out, and `[L(a), inf)` for an unpaired
//! generator. A line through anchors takes the template of any cell next to
//! it (on paper some pushes are then equal, and the template's order is one
//! of the orders refining the line's).
//!
//! An anchor `u` only reorders the generators on the horizontal ray left of
//! `u` against those on the vertical ray below it, and the same for the
//! relations; an anchor that reorders no two generators and no two
//! relations (only a generator against a relation, which the reduction does
//! not see) changes no template and is left out.
//!
//! # The dual plane
//!
//! A line `t x - (1 - t) y = c` with `0 <= t <= 1` (horizontal at `t = 0`,
//! vertical at `t = 1`) is the point `(t, c)` of a strip, and the lines
//! through an anchor `u` form the segment `c = t u1 - (1 - t) u2` across it.
//! The cells are the faces of the arrangement of these segments, found by a
//! sweep in `t`: two segments cross inside the strip where the line through
//! both anchors has positive finite slope, several segments meet at a point
//! where that line holds several anchors, and at such a vertex their order
//! reverses. Every comparison is an exact sign of a 2x2 determinant of
//! differences of grades ([`super::cross`]).
//!
//! # Templates by vineyards
//!
//! Crossing the segment of an anchor `u` exchanges, in the order of the
//! generators, the block on the horizontal ray left of `u` with the block
//! on the vertical ray below it (adjacent there), and the same for the
//! relations: a sequence of adjacent transpositions, each updating the
//! reduction ([`super::vine`]). The cells are visited depth first along a
//! minimum spanning tree of their adjacency, weighted by the number of
//! transpositions of each crossing (the paper visits them along a path,
//! section 6.6); a crossing longer than a fresh reduction is done by
//! reordering and reducing again. Cells with the same pairing share one
//! stored template.

use std::cmp::Ordering;
use std::collections::HashMap;

use super::cross::{cross, cross_estimate, cross_inexact, exact_range, product_cmp, Diff, Extent};
use super::grid::NONE;
use super::slice::Line;
use super::vine::Vine;
use super::Presentation;
use crate::triangulation::times_pow2;
use crate::Error;

/// Most pairs of comparable anchors the sweep accepts: each can be a vertex
/// of the arrangement, and the arrangement keeps a template per face.
const MAX_PAIRS: usize = 1 << 25;
const ANCHOR_LIMIT: usize = NONE as usize / 2;
// There are k + 1 initial faces. Each vertex adds one fewer than its
// distinct endpoints. Each pair contributes only two such endpoints.
const _: () = assert!(ANCHOR_LIMIT + 2 * MAX_PAIRS < NONE as usize);

/// Elements (generators or relations) by grid row and by grid column.
struct Blocks {
    /// CSR by row index `iy`, elements sorted by `(ix, index)`.
    row_offsets: Vec<u32>,
    row_items: Vec<u32>,
    row_x: Vec<u32>,
    /// CSR by column index `ix`, elements sorted by `(iy, index)`.
    col_offsets: Vec<u32>,
    col_items: Vec<u32>,
    col_y: Vec<u32>,
}

impl Blocks {
    fn new(grades: &[(u32, u32)], nx: usize, ny: usize) -> Blocks {
        let csr = |key: &dyn Fn((u32, u32)) -> (u32, u32), n: usize| {
            let mut items: Vec<u32> = (0..grades.len() as u32).collect();
            items.sort_unstable_by_key(|&e| (key(grades[e as usize]), e));
            let mut offsets = vec![0u32; n + 1];
            for &e in &items {
                offsets[key(grades[e as usize]).0 as usize + 1] += 1;
            }
            for k in 0..n {
                offsets[k + 1] += offsets[k];
            }
            let along: Vec<u32> = items.iter().map(|&e| key(grades[e as usize]).1).collect();
            (offsets, items, along)
        };
        let (row_offsets, row_items, row_x) = csr(&|g| (g.1, g.0), ny);
        let (col_offsets, col_items, col_y) = csr(&|g| (g.0, g.1), nx);
        Blocks {
            row_offsets,
            row_items,
            row_x,
            col_offsets,
            col_items,
            col_y,
        }
    }

    /// The elements on row `iy` left of column `ix`: where they start in
    /// `row_items`, and how many.
    fn left(&self, ix: u32, iy: u32) -> (usize, usize) {
        let s = self.row_offsets[iy as usize] as usize;
        let e = self.row_offsets[iy as usize + 1] as usize;
        (s, self.row_x[s..e].partition_point(|&x| x < ix))
    }

    /// The elements on column `ix` below row `iy`.
    fn below(&self, ix: u32, iy: u32) -> (usize, usize) {
        let s = self.col_offsets[ix as usize] as usize;
        let e = self.col_offsets[ix as usize + 1] as usize;
        (s, self.col_y[s..e].partition_point(|&y| y < iy))
    }

    /// The anchors at which two of these elements trade places, with the
    /// number of exchanges.
    fn anchors(&self, out: &mut Vec<((u32, u32), u64)>) {
        let rows: Vec<(u32, u32)> = (0..self.row_offsets.len() - 1)
            .filter(|&iy| self.row_offsets[iy] < self.row_offsets[iy + 1])
            .map(|iy| (iy as u32, self.row_x[self.row_offsets[iy] as usize]))
            .collect();
        for ix in 0..self.col_offsets.len() - 1 {
            let (s, e) = (self.col_offsets[ix], self.col_offsets[ix + 1]);
            if s == e {
                continue;
            }
            let lowest = self.col_y[s as usize];
            for &(iy, leftmost) in &rows {
                if iy > lowest && leftmost < ix as u32 {
                    let (_, na) = self.left(ix as u32, iy);
                    let (_, nb) = self.below(ix as u32, iy);
                    out.push(((ix as u32, iy), (na * nb) as u64));
                }
            }
        }
    }
}

/// Counts of an arrangement.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ArrangementStats {
    /// Anchors kept: segments of the arrangement.
    pub anchors: usize,
    /// Vertices: lines of positive slope through two or more anchors.
    pub vertices: usize,
    /// Number of two-dimensional cells (faces) in the line arrangement.
    pub faces: usize,
    /// Distinct barcode templates among the faces.
    pub templates: usize,
    /// Adjacent transpositions made by the vineyard updates.
    pub transpositions: u64,
    /// Fresh reductions (the first one included).
    pub reductions: u64,
}

/// The augmented arrangement of a presented module: [`Arrangement::barcode`]
/// gives the barcode along a line, the same as [`Presentation::slice`],
/// from the template of the line's cell.
#[derive(Clone, Debug)]
pub struct Arrangement {
    xs: Vec<f64>,
    ys: Vec<f64>,
    /// The distinct grid grades of the generators and relations.
    grades: Vec<(u32, u32)>,
    /// The anchors kept, as grid grades: one segment each.
    anchors: Vec<(u32, u32)>,
    /// The anchors' coordinates scaled by `2^sx` and `2^sy`.
    scaled: Vec<[f64; 2]>,
    sx: i32,
    sy: i32,
    /// The extents of the scaled coordinates.
    extent: (Extent, Extent),
    /// The edges of each segment in order of `t`: CSR by anchor.
    edge_offsets: Vec<u32>,
    /// The vertex ending each edge (`NONE`: the edge reaches `t = 1`).
    edge_end: Vec<u32>,
    /// The faces below and above each edge.
    edge_below: Vec<u32>,
    edge_above: Vec<u32>,
    /// Two anchors on the line of each vertex, lower first.
    vertex_pair: Vec<(u32, u32)>,
    /// The anchors on each vertex's line, CSR, for replaying the sweep.
    vertex_offsets: Vec<u32>,
    vertex_items: Vec<u32>,
    /// The segments from the bottom at t = 0+.
    initial_order: Vec<u32>,
    /// The template of each face.
    face_template: Vec<u32>,
    /// Templates: CSR into `bars`.
    template_offsets: Vec<u32>,
    /// `[birth grade, death grade or NONE, multiplicity]`.
    bars: Vec<[u32; 3]>,
    stats: ArrangementStats,
}

impl Presentation {
    /// The augmented arrangement of the presented module.
    pub fn arrangement(&self) -> Result<Arrangement, Error> {
        Arrangement::new(self)
    }
}

impl Arrangement {
    /// Builds the arrangement and the template of every cell.
    pub fn new(p: &Presentation) -> Result<Arrangement, Error> {
        Self::bounded(p, ANCHOR_LIMIT)
    }

    fn bounded(p: &Presentation, anchor_limit: usize) -> Result<Arrangement, Error> {
        let nx = p.xs.len();
        let ny = p.ys.len();
        let mut grades: Vec<(u32, u32)> =
            p.row_grades.iter().chain(&p.col_grades).copied().collect();
        grades.sort_unstable();
        grades.dedup();
        let id = |g: &(u32, u32)| grades.binary_search(g).expect("a listed grade") as u32;
        let gen_grade: Vec<u32> = p.row_grades.iter().map(id).collect();
        let rel_grade: Vec<u32> = p.col_grades.iter().map(id).collect();
        let gens = Blocks::new(&p.row_grades, nx, ny);
        let rels = Blocks::new(&p.col_grades, nx, ny);

        // The anchors that reorder two generators or two relations.
        let mut found: Vec<((u32, u32), u64)> = Vec::new();
        gens.anchors(&mut found);
        rels.anchors(&mut found);
        found.sort_unstable_by_key(|f| f.0);
        let mut anchors: Vec<(u32, u32)> = Vec::new();
        let mut cost: Vec<u64> = Vec::new();
        for (u, c) in found {
            if anchors.last() == Some(&u) {
                *cost.last_mut().expect("pushed with the anchor") += c;
            } else {
                anchors.push(u);
                cost.push(c);
            }
        }
        let k = anchors.len();
        if k >= anchor_limit {
            return Err(Error::TooLarge(format!("arrangement: {k} anchors")));
        }

        // Scale each axis so that the exact signs stay in range.
        let mut ex = Extent::default();
        let mut ey = Extent::default();
        for &(ix, iy) in &anchors {
            ex.add(p.xs[ix as usize]);
            ey.add(p.ys[iy as usize]);
        }
        let sx = if ex.any { 500 - ex.top } else { 0 };
        let sy = if ey.any { 500 - ey.top } else { 0 };
        let extent = (ex.shifted(sx), ey.shifted(sy));
        if !exact_range(extent.0, extent.1) {
            return Err(Error::InvalidInput(
                "arrangement: the grades span too many binary orders of magnitude for exact \
                 arithmetic (more than about 2^1500 between the largest grade and the finest bit, \
                 over both axes)"
                    .into(),
            ));
        }
        let scaled: Vec<[f64; 2]> = anchors
            .iter()
            .map(|&(ix, iy)| {
                [
                    times_pow2(p.xs[ix as usize], sx),
                    times_pow2(p.ys[iy as usize], sy),
                ]
            })
            .collect();

        // Vertices: the lines of positive slope through two or more anchors,
        // in order of slope.
        let (vertex_pair, vertex_offsets, vertex_items) = vertices(&anchors, &scaled)?;
        let nv = vertex_pair.len();

        // The sweep. At t = 0+ the segments are ordered by -u2, then by the
        // slope u1 + u2.
        let mut order: Vec<u32> = (0..k as u32).collect();
        order.sort_unstable_by_key(|&u| {
            let (ix, iy) = anchors[u as usize];
            (std::cmp::Reverse(iy), ix)
        });
        let initial_order = order.clone();
        let mut pos = vec![0u32; k];
        for (q, &u) in order.iter().enumerate() {
            pos[u as usize] = q as u32;
        }
        let mut gap: Vec<u32> = (0..=k as u32).collect();
        let mut faces = k + 1;
        // Each segment has one edge per vertex on it, plus its last: the
        // edges are laid out by segment at once (CSR), in order of t.
        let mut edge_offsets = vec![0u32; k + 1];
        for &u in &vertex_items {
            edge_offsets[u as usize + 1] += 1;
        }
        for u in 0..k {
            edge_offsets[u + 1] += edge_offsets[u] + 1;
        }
        let total = edge_offsets[k] as usize;
        let mut cursor: Vec<u32> = edge_offsets[..k].to_vec();
        let mut edge_end = vec![NONE; total];
        let mut edge_below = vec![0u32; total];
        let mut edge_above = vec![0u32; total];
        let mut push_edge = |u: u32, end: u32, below: u32, above: u32| {
            let e = cursor[u as usize] as usize;
            cursor[u as usize] += 1;
            edge_end[e] = end;
            edge_below[e] = below;
            edge_above[e] = above;
        };
        for v in 0..nv {
            let members = &vertex_items[vertex_offsets[v] as usize..vertex_offsets[v + 1] as usize];
            let mut lo = u32::MAX;
            let mut hi = 0u32;
            for &u in members {
                lo = lo.min(pos[u as usize]);
                hi = hi.max(pos[u as usize]);
            }
            if (hi - lo) as usize + 1 != members.len() {
                return Err(Error::InvalidInput(
                    "arrangement: the sweep found the segments of a vertex apart (internal error)"
                        .into(),
                ));
            }
            let (lo, hi) = (lo as usize, hi as usize);
            for q in lo..=hi {
                push_edge(order[q], v as u32, gap[q], gap[q + 1]);
            }
            order[lo..=hi].reverse();
            for q in lo..=hi {
                pos[order[q] as usize] = q as u32;
            }
            for slot in &mut gap[lo + 1..=hi] {
                *slot = faces as u32;
                faces += 1;
            }
        }
        for q in 0..k {
            push_edge(order[q], NONE, gap[q], gap[q + 1]);
        }
        let mut edge_line = vec![0u32; total];
        for u in 0..k {
            edge_line[edge_offsets[u] as usize..edge_offsets[u + 1] as usize].fill(u as u32);
        }

        let mut arrangement = Arrangement {
            xs: p.xs.clone(),
            ys: p.ys.clone(),
            grades,
            anchors,
            scaled,
            sx,
            sy,
            extent,
            edge_offsets,
            edge_end,
            edge_below,
            edge_above,
            vertex_pair,
            vertex_offsets,
            vertex_items,
            initial_order,
            face_template: vec![NONE; faces],
            template_offsets: vec![0],
            bars: Vec::new(),
            stats: ArrangementStats {
                anchors: k,
                vertices: nv,
                faces,
                ..ArrangementStats::default()
            },
        };
        arrangement
            .fill_templates(p, &gen_grade, &rel_grade, &gens, &rels, &cost, &edge_line)
            .map(|()| arrangement)
    }

    /// Visits every face along a minimum spanning tree of their adjacency
    /// and records its template.
    #[allow(clippy::too_many_arguments)]
    fn fill_templates(
        &mut self,
        p: &Presentation,
        gen_grade: &[u32],
        rel_grade: &[u32],
        gens: &Blocks,
        rels: &Blocks,
        cost: &[u64],
        edge_line: &[u32],
    ) -> Result<(), Error> {
        let faces = self.stats.faces;
        let ne = self.edge_end.len();
        // Kruskal's algorithm on the edges by the cost of their anchor.
        let mut by_cost: Vec<u32> = (0..ne as u32).collect();
        by_cost.sort_unstable_by_key(|&e| (cost[edge_line[e as usize] as usize], e));
        let mut parent: Vec<u32> = (0..faces as u32).collect();
        fn find(parent: &mut [u32], mut a: u32) -> u32 {
            while parent[a as usize] != a {
                let up = parent[parent[a as usize] as usize];
                parent[a as usize] = up;
                a = up;
            }
            a
        }
        let mut tree: Vec<u32> = Vec::with_capacity(faces.saturating_sub(1));
        for &e in &by_cost {
            let a = find(&mut parent, self.edge_below[e as usize]);
            let b = find(&mut parent, self.edge_above[e as usize]);
            if a != b {
                parent[a as usize] = b;
                tree.push(e);
            }
        }
        // Adjacency of the tree, CSR by face.
        let mut adj_offsets = vec![0u32; faces + 1];
        for &e in &tree {
            adj_offsets[self.edge_below[e as usize] as usize + 1] += 1;
            adj_offsets[self.edge_above[e as usize] as usize + 1] += 1;
        }
        for f in 0..faces {
            adj_offsets[f + 1] += adj_offsets[f];
        }
        let mut fill = adj_offsets.clone();
        let mut adj = vec![0u32; 2 * tree.len()];
        for &e in &tree {
            for f in [self.edge_below[e as usize], self.edge_above[e as usize]] {
                adj[fill[f as usize] as usize] = e;
                fill[f as usize] += 1;
            }
        }

        // Face 0 lies below every segment at t = 0+: lines nearly horizontal
        // and above every grade, along which the pushes are in the order of
        // the first coordinate, then the second.
        let lex = |grades: &[(u32, u32)]| {
            let mut o: Vec<u32> = (0..grades.len() as u32).collect();
            o.sort_unstable_by_key(|&e| (grades[e as usize], e));
            o
        };
        let mut vine = Vine::new(
            p,
            gen_grade,
            rel_grade,
            lex(&p.row_grades),
            lex(&p.col_grades),
        );
        let ng = p.num_generators() as u64;
        let nr = p.num_relations() as u64;
        // A fresh reduction costs about nr columns of ng + nr bits each plus
        // the additions; a transposition is constant time or one addition.
        let reset_at = 64 + (ng + nr) * (ng + nr) / 32;
        let mut reductions = 1u64;
        let mut known: HashMap<[u64; 2], u32> = HashMap::new();
        let mut template_of = |vine: &Vine, this: &mut Arrangement| -> u32 {
            let h = vine.hash();
            if let Some(&t) = known.get(&h) {
                return t;
            }
            let t = (this.template_offsets.len() - 1) as u32;
            this.bars.extend(vine.template());
            this.template_offsets.push(this.bars.len() as u32);
            known.insert(h, t);
            t
        };
        self.face_template[0] = template_of(&vine, self);
        let mut stack: Vec<(u32, u32, u32)> = vec![(0, adj_offsets[0], NONE)];
        while let Some(top) = stack.last_mut() {
            let f = top.0;
            // Both descent and backtracking cross an edge from face f.
            // A child receives its template on descent only.
            let (e, child) = if top.1 < adj_offsets[f as usize + 1] {
                let e = adj[top.1 as usize];
                top.1 += 1;
                let (below, above) = (self.edge_below[e as usize], self.edge_above[e as usize]);
                let g = if below == f { above } else { below };
                if self.face_template[g as usize] != NONE {
                    continue;
                }
                (e, Some(g))
            } else {
                let (_, _, e) = stack.pop().expect("the top of the stack");
                if e == NONE {
                    break;
                }
                (e, None)
            };
            let u = self.anchors[edge_line[e as usize] as usize];
            if cross_anchor(
                &mut vine,
                gens,
                rels,
                u,
                self.edge_below[e as usize] == f,
                reset_at,
            )? {
                reductions += 1;
            }
            if let Some(g) = child {
                self.face_template[g as usize] = template_of(&vine, self);
                stack.push((g, adj_offsets[g as usize], e));
            }
        }
        if let Some(f) = self.face_template.iter().position(|&t| t == NONE) {
            return Err(Error::InvalidInput(format!(
                "arrangement: face {f} was not reached (internal error)"
            )));
        }
        self.stats.templates = self.template_offsets.len() - 1;
        self.stats.transpositions = vine.transpositions;
        self.stats.reductions = reductions;
        Ok(())
    }

    /// Counts of the arrangement.
    pub fn stats(&self) -> ArrangementStats {
        self.stats
    }

    /// The anchors kept, as indices `(into xs, into ys)` of the
    /// presentation's axes.
    pub fn anchors(&self) -> &[(u32, u32)] {
        &self.anchors
    }

    /// The face whose template gives the barcode along `line`.
    pub fn locate(&self, line: &Line) -> usize {
        if self.anchors.is_empty() {
            return 0;
        }
        self.query(line).locate()
    }

    /// The faces of many lines at once: the lines sorted by slope, and the
    /// sweep replayed through them, each line found by a binary search in
    /// the order of the segments at its slope. The same faces as
    /// [`Arrangement::locate`], in `O(V + n log k)` exact signs for `V`
    /// vertices, `n` lines and `k` anchors instead of `O(n k)`.
    pub fn locate_many(&self, lines: &[Line]) -> Vec<usize> {
        let k = self.anchors.len();
        if k == 0 {
            return vec![0; lines.len()];
        }
        let queries: Vec<Query> = lines.iter().map(|l| self.query(l)).collect();
        let mut out = vec![0usize; lines.len()];
        // Lines outside the exact range are located one by one; the others
        // are sorted by slope, d2 / d1 against e2 / e1 as d2 e1 against
        // e2 d1, exactly (t increases with the slope).
        let mut by_slope: Vec<usize> = Vec::with_capacity(lines.len());
        for (i, q) in queries.iter().enumerate() {
            if q.exact {
                by_slope.push(i);
            } else {
                out[i] = q.locate();
            }
        }
        by_slope.sort_by(|&i, &j| {
            let (d, e) = (lines[i].direction(), lines[j].direction());
            product_cmp(d[1], e[0], e[1], d[0])
        });
        let mut order = self.initial_order.clone();
        let mut pos = vec![0u32; k];
        for (q, &u) in order.iter().enumerate() {
            pos[u as usize] = q as u32;
        }
        let mut gap: Vec<u32> = (0..=k as u32).collect();
        let mut faces = k as u32 + 1;
        let mut next = 0;
        for &i in &by_slope {
            let q = &queries[i];
            // The order at the line's t: every vertex at t or before.
            while next < self.vertex_pair.len() && q.vertex_at_or_before(next as u32) {
                let members = &self.vertex_items
                    [self.vertex_offsets[next] as usize..self.vertex_offsets[next + 1] as usize];
                let lo = members
                    .iter()
                    .map(|&u| pos[u as usize])
                    .min()
                    .expect("two or more") as usize;
                let hi = lo + members.len() - 1;
                order[lo..=hi].reverse();
                for slot in lo..=hi {
                    pos[order[slot] as usize] = slot as u32;
                }
                for slot in &mut gap[lo + 1..=hi] {
                    *slot = faces;
                    faces += 1;
                }
                next += 1;
            }
            // The segments below the line's point form a prefix of the order.
            out[i] = gap[order.partition_point(|&u| q.side(u) > 0)] as usize;
        }
        out
    }

    /// A line prepared for exact signs against the anchors.
    // Querying the Augmented Arrangement (Lesnick and Wright, Theorem 4.1).
    fn query(&self, line: &Line) -> Query<'_> {
        let point = line.point();
        let dir = line.direction();
        let ps = [times_pow2(point[0], self.sx), times_pow2(point[1], self.sy)];
        let ds = [times_pow2(dir[0], self.sx), times_pow2(dir[1], self.sy)];
        // The query's values join the anchors' extents; scaling one down
        // into the subnormals would round it.
        let mut ok = true;
        let mut widen = |e: Extent, values: [f64; 2], s: i32| {
            let mut out = e;
            for v in values {
                let mut one = Extent::default();
                one.add(v);
                ok &= v == 0.0 || one.shifted(s).low >= -1074;
                out = out.join(one.shifted(s));
            }
            out
        };
        let qx = widen(self.extent.0, [point[0], dir[0]], self.sx);
        let qy = widen(self.extent.1, [point[1], dir[1]], self.sy);
        Query {
            a: self,
            p: ps,
            d1: Diff(ds[0], 0.0),
            d2: Diff(ds[1], 0.0),
            exact: ok && exact_range(qx, qy),
            horizontal: dir[1] == 0.0,
            vertical: dir[0] == 0.0,
        }
    }

    /// The barcode along `line`, as [`Presentation::slice`] gives it:
    /// intervals `[birth, death)` in the line's parameter, sorted, empty
    /// ones left out.
    pub fn barcode(&self, line: &Line) -> Vec<[f64; 2]> {
        self.barcode_in(line, self.locate(line))
    }

    /// The barcodes along many lines, each as [`Arrangement::barcode`]
    /// gives it; the lines are located by one sweep
    /// ([`Arrangement::locate_many`]) when that costs less than a scan of
    /// the anchors per line.
    pub fn barcodes(&self, lines: &[Line]) -> Vec<Vec<[f64; 2]>> {
        let k = self.anchors.len() as u64;
        let sweep = (lines.len() as u64) * k > 2 * (self.vertex_pair.len() as u64 + k);
        let faces: Vec<usize> = if sweep {
            self.locate_many(lines)
        } else {
            lines.iter().map(|l| self.locate(l)).collect()
        };
        lines
            .iter()
            .zip(faces)
            .map(|(l, f)| self.barcode_in(l, f))
            .collect()
    }

    /// The barcode along `line` from the template of face `face`.
    fn barcode_in(&self, line: &Line, face: usize) -> Vec<[f64; 2]> {
        let t = self.face_template[face] as usize;
        let push = |g: u32| {
            let (ix, iy) = self.grades[g as usize];
            line.push([self.xs[ix as usize], self.ys[iy as usize]])
        };
        let mut out: Vec<[f64; 2]> = Vec::new();
        for &[b, d, m] in
            &self.bars[self.template_offsets[t] as usize..self.template_offsets[t + 1] as usize]
        {
            let birth = push(b);
            if birth == f64::INFINITY {
                continue;
            }
            let death = if d == NONE { f64::INFINITY } else { push(d) };
            if death > birth {
                for _ in 0..m {
                    out.push([birth, death]);
                }
            }
        }
        out.sort_unstable_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
        out
    }
}

/// A query line in the arrangement's scaled coordinates.
struct Query<'a> {
    a: &'a Arrangement,
    p: [f64; 2],
    d1: Diff,
    d2: Diff,
    /// Whether every sign against the anchors can be exact.
    exact: bool,
    horizontal: bool,
    vertical: bool,
}

impl Query<'_> {
    #[inline]
    fn sign(&self, a1: Diff, a2: Diff, b1: Diff, b2: Diff) -> i32 {
        if self.exact {
            cross(a1, a2, b1, b2)
        } else {
            cross_inexact(a1, a2, b1, b2)
        }
    }

    /// The sign of `cross(d, u - p)`: > 0 when the line passes below the
    /// anchor (its point in the dual plane above the segment of u), with
    /// the rule for a line through the anchor: a horizontal line orders the
    /// anchor's blocks as the lines above it do, a vertical one as those
    /// below it, any other either way (here: as those below).
    fn side(&self, u: u32) -> i32 {
        let a = self.a.scaled[u as usize];
        match self.sign(
            self.d1,
            self.d2,
            Diff(a[0], self.p[0]),
            Diff(a[1], self.p[1]),
        ) {
            0 if self.horizontal => -1,
            0 => 1,
            s => s,
        }
    }

    /// Whether vertex `v` lies at the line's `t` or before (the slope of the
    /// vertex's line at most the line's).
    fn vertex_at_or_before(&self, v: u32) -> bool {
        let (a, b) = self.a.vertex_pair[v as usize];
        let (a, b) = (self.a.scaled[a as usize], self.a.scaled[b as usize]);
        self.sign(self.d1, self.d2, Diff(b[0], a[0]), Diff(b[1], a[1])) <= 0
    }

    /// Whether the segment of `u` is above that of `v` at the line's `t`:
    /// `cross(d, v - u) > 0` (v lies above the parallel to the line through
    /// u); tied at `t`, compared just right of `t` (just left at `t = 1`),
    /// where the steeper segment (larger `u1 + u2`) is higher (lower).
    fn higher(&self, u: u32, v: u32) -> Ordering {
        let (a, b) = (self.a.scaled[u as usize], self.a.scaled[v as usize]);
        let s = self.sign(self.d1, self.d2, Diff(b[0], a[0]), Diff(b[1], a[1]));
        if s != 0 {
            return if s > 0 {
                Ordering::Greater
            } else {
                Ordering::Less
            };
        }
        let (gu, gv) = (self.a.anchors[u as usize], self.a.anchors[v as usize]);
        if self.vertical {
            gv.1.cmp(&gu.1)
        } else {
            gu.0.cmp(&gv.0)
        }
    }

    /// The face of the line by a scan of the anchors.
    fn locate(&self) -> usize {
        let a = self.a;
        // v(u) = cross(d, u - p) > 0: the line passes below the anchor. The
        // segment just below the line's point has the least positive v, the
        // one just above the greatest other v (v(b) - v(u) = cross(d, b -
        // u), so the order of v is the order of `higher`). Each v is
        // estimated with an error bound first; signs and comparisons the
        // bounds cannot decide are exact.
        let mut below: Option<(u32, f64, f64)> = None;
        let mut above: Option<(u32, f64, f64)> = None;
        for (u, s) in a.scaled.iter().enumerate() {
            let u = u as u32;
            let (b1, b2) = (Diff(s[0], self.p[0]), Diff(s[1], self.p[1]));
            let (v, bound) = if self.exact {
                cross_estimate(self.d1, self.d2, b1, b2).unwrap_or((0.0, f64::INFINITY))
            } else {
                (0.0, f64::INFINITY)
            };
            let side = if v > bound {
                1
            } else if -v > bound {
                -1
            } else {
                self.side(u)
            };
            // Whether u comes before the best so far: by the estimates when
            // their intervals are apart, exactly otherwise.
            let before = |best: (u32, f64, f64), want: Ordering| -> bool {
                let (b, bv, bb) = best;
                if v + bound < bv - bb {
                    want == Ordering::Greater
                } else if v - bound > bv + bb {
                    want == Ordering::Less
                } else {
                    self.higher(u, b) == want
                }
            };
            if side > 0 {
                if below.is_none_or(|best| before(best, Ordering::Greater)) {
                    below = Some((u, v, bound));
                }
            } else if above.is_none_or(|best| before(best, Ordering::Less)) {
                above = Some((u, v, bound));
            }
        }
        let (u, take_above) = match (below, above) {
            (Some(b), _) => (b.0, true),
            (None, Some(b)) => (b.0, false),
            (None, None) => return 0,
        };
        // The edge of u at the line's t: past every vertex of u at t or
        // before.
        let s = a.edge_offsets[u as usize] as usize;
        let e = a.edge_offsets[u as usize + 1] as usize;
        let j = a.edge_end[s..e - 1].partition_point(|&v| self.vertex_at_or_before(v));
        if take_above {
            a.edge_above[s + j] as usize
        } else {
            a.edge_below[s + j] as usize
        }
    }
}

/// Crosses the segment of anchor `u` upwards (`up`) or downwards: the block
/// of elements left of `u` and the block below it trade places, among the
/// generators and among the relations. Returns whether it reduced afresh.
fn cross_anchor(
    vine: &mut Vine,
    gens: &Blocks,
    rels: &Blocks,
    u: (u32, u32),
    up: bool,
    reset_at: u64,
) -> Result<bool, Error> {
    let (ix, iy) = u;
    let (ga, na) = gens.left(ix, iy);
    let (gb, nb) = gens.below(ix, iy);
    let (ra, ma) = rels.left(ix, iy);
    let (rb, mb) = rels.below(ix, iy);
    let work = (na * nb + ma * mb) as u64;
    let fresh = work > reset_at;
    // Below the segment the left block comes first, above it the lower one.
    let place = |at: &[u32], pos: &[u32], a: &[u32], b: &[u32]| -> Result<usize, Error> {
        let (first, second) = if up { (a, b) } else { (b, a) };
        let p = pos[first[0] as usize] as usize;
        let fits = first
            .iter()
            .chain(second)
            .enumerate()
            .all(|(q, &x)| at.get(p + q) == Some(&x));
        if fits {
            Ok(p)
        } else {
            Err(Error::InvalidInput(
                "arrangement: the blocks of an anchor are not adjacent (internal error)".into(),
            ))
        }
    };
    if na > 0 && nb > 0 {
        let a = &gens.row_items[ga..ga + na];
        let b = &gens.col_items[gb..gb + nb];
        let p = place(&vine.row_at, &vine.row_pos, a, b)?;
        let (n1, n2) = if up { (na, nb) } else { (nb, na) };
        if fresh {
            vine.rotate_rows(p, n1, n2);
        } else {
            vine.move_rows(p, n1, n2);
        }
    }
    if ma > 0 && mb > 0 {
        let a = &rels.row_items[ra..ra + ma];
        let b = &rels.col_items[rb..rb + mb];
        let p = place(&vine.col_at, &vine.col_pos, a, b)?;
        let (n1, n2) = if up { (ma, mb) } else { (mb, ma) };
        if fresh {
            vine.rotate_cols(p, n1, n2);
        } else {
            vine.move_cols(p, n1, n2);
        }
    }
    if fresh {
        vine.reduce();
    }
    Ok(fresh)
}

/// The lines of positive finite slope through two or more anchors, by
/// slope: a pair of anchors on each (lower first) and the anchors on each,
/// CSR.
#[allow(clippy::type_complexity)]
fn vertices(
    anchors: &[(u32, u32)],
    scaled: &[[f64; 2]],
) -> Result<(Vec<(u32, u32)>, Vec<u32>, Vec<u32>), Error> {
    let mut pairs: Vec<(u32, u32)> = Vec::new();
    for (a, &(ax, ay)) in anchors.iter().enumerate() {
        for (b, &(bx, by)) in anchors.iter().enumerate() {
            if ax < bx && ay < by {
                if pairs.len() == MAX_PAIRS {
                    return Err(Error::TooLarge(format!(
                        "arrangement: more than {MAX_PAIRS} pairs of comparable anchors; coarsen \
                         the presentation"
                    )));
                }
                pairs.push((a as u32, b as u32));
            }
        }
    }
    let d = |p: u32, q: u32, axis: usize| Diff(scaled[q as usize][axis], scaled[p as usize][axis]);
    // By slope, then (parallel lines) from the lowest; equal on one line.
    let cmp = |p: &(u32, u32), q: &(u32, u32)| -> Ordering {
        let (a, b) = *p;
        let (c, e) = *q;
        let s = cross(d(a, b, 0), d(a, b, 1), d(c, e, 0), d(c, e, 1));
        if s != 0 {
            return if s > 0 {
                Ordering::Less
            } else {
                Ordering::Greater
            };
        }
        let o = cross(d(a, b, 0), d(a, b, 1), d(a, c, 0), d(a, c, 1));
        0.cmp(&o)
    };
    pairs.sort_unstable_by(cmp);
    let mut vertex_pair = Vec::new();
    let mut offsets = vec![0u32];
    let mut items: Vec<u32> = Vec::new();
    let mut i = 0;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && cmp(&pairs[i], &pairs[j]) == Ordering::Equal {
            j += 1;
        }
        let start = items.len();
        for &(a, b) in &pairs[i..j] {
            items.push(a);
            items.push(b);
        }
        items[start..].sort_unstable();
        let mut w = start;
        for r in start..items.len() {
            if r == start || items[r] != items[w - 1] {
                items[w] = items[r];
                w += 1;
            }
        }
        items.truncate(w);
        vertex_pair.push(pairs[i]);
        offsets.push(items.len() as u32);
        i = j;
    }
    Ok((vertex_pair, offsets, items))
}

#[cfg(test)]
mod arrangement_contracts {
    use super::*;

    fn generators(xs: Vec<f64>, ys: Vec<f64>, row_grades: Vec<(u32, u32)>) -> Presentation {
        Presentation {
            xs,
            ys,
            row_grades,
            offsets: vec![0],
            ..Presentation::default()
        }
    }

    #[test]
    fn an_inverted_axis_breaks_vertex_contiguity() {
        // Deliberately corrupt a private grid after indexing. The declared
        // order of lines no longer agrees with the order of their crossings.
        let axis = vec![0., 1., 2., 3., 4.];
        let mut p = generators(
            axis.clone(),
            axis,
            (1..=4).flat_map(|i| [(0, i), (i, 0)]).collect(),
        );
        assert_eq!(p.arrangement().unwrap().anchors().len(), 16);
        p.xs.swap(1, 2);
        assert_eq!(
            p.arrangement().unwrap_err(),
            Error::InvalidInput(
                "arrangement: the sweep found the segments of a vertex apart (internal error)"
                    .into()
            )
        );
    }

    #[test]
    fn anchor_limit_and_walk_invariants() {
        let p = generators(vec![0., 1.], vec![0., 1.], vec![(0, 1), (1, 0)]);
        assert_eq!(
            Arrangement::bounded(&p, 1).unwrap_err(),
            Error::TooLarge("arrangement: 1 anchors".into())
        );
        let mut a = Arrangement::bounded(&p, 2).unwrap();
        assert_eq!(a.stats().faces, 2);
        assert_eq!(a.edge_below, [0]);
        assert_eq!(a.edge_above, [1]);
        let generators = Blocks::new(&p.row_grades, 2, 2);
        let relations = Blocks::new(&[], 2, 2);
        let walk = |a: &mut Arrangement| {
            a.face_template = vec![NONE; a.stats.faces];
            a.fill_templates(&p, &[0, 1], &[], &generators, &relations, &[1], &[0])
        };
        a.edge_below[0] = 1;
        a.edge_above[0] = 0;
        assert_eq!(
            walk(&mut a),
            Err(Error::InvalidInput(
                "arrangement: the blocks of an anchor are not adjacent (internal error)".into()
            ))
        );
        a.edge_below[0] = 0;
        a.edge_above[0] = 1;
        a.stats.faces = 3;
        assert_eq!(
            walk(&mut a),
            Err(Error::InvalidInput(
                "arrangement: face 2 was not reached (internal error)".into()
            ))
        );
    }

    #[test]
    fn exact_range_and_individual_queries() {
        let axis = vec![0., f64::from_bits(1), f64::MAX];
        let p = generators(axis.clone(), axis, vec![(1, 0), (2, 0), (0, 1), (0, 2)]);
        assert!(
            matches!(p.arrangement(),Err(Error::InvalidInput(e)) if e.contains("span too many binary orders"))
        );
        let p = generators(vec![0., 1.], vec![0., 1.], vec![(1, 0), (0, 1)]);
        let a = p.arrangement().unwrap();
        assert_eq!(a.anchors(), [(1, 1)]);
        let lines = [
            Line::new([0., 0.], [1., 1.]).unwrap(),
            Line::new([-2f64.powi(700), 0.], [1., 1.]).unwrap(),
            Line::new([0., -2f64.powi(700)], [1., 1.]).unwrap(),
            Line::new([0., 0.], [1., 0.]).unwrap(),
        ];
        assert!(a.query(&lines[0]).exact);
        assert!(!a.query(&lines[1]).exact);
        assert_eq!(a.locate_many(&lines), lines.map(|l| a.locate(&l)));
        assert_eq!(a.barcodes(&lines), lines.map(|l| p.slice(&l)));
        let empty = generators(vec![], vec![], vec![]).arrangement().unwrap();
        assert_eq!(empty.query(&lines[0]).locate(), 0);
    }

    #[test]
    fn large_crossing_rebuilds_both_directions() {
        // One anchor with two blocks of ten independent generators.
        // Their 100 inversions exceed 64 + floor(20^2 / 32).
        let p = generators(vec![0., 1.], vec![0., 1.], [(0, 1), (1, 0)].repeat(10));
        let a = p.arrangement().unwrap();
        assert_eq!(a.anchors(), [(1, 1)]);
        assert_eq!(a.stats().reductions, 3);
        for x in [-1., 0., 1.] {
            let line = Line::new([x, 0.], [1., 1.]).unwrap();
            let bars = a.barcode(&line);
            assert_eq!(bars.len(), 20);
            assert!(bars.iter().all(|bar| bar[1] == f64::INFINITY));
            assert_eq!(bars, p.slice(&line));
        }
    }

    #[test]
    fn crossing_requires_the_correct_adjacent_generator_and_relation_blocks() {
        let mut p = generators(vec![0., 1.], vec![0., 1.], vec![(1, 0), (0, 1)]);
        p.col_grades = p.row_grades.clone();
        p.offsets = vec![0; 3];
        let b = Blocks::new(&p.row_grades, 2, 2);
        let new = |g, r| Vine::new(&p, &[0, 1], &[0, 1], g, r);
        for (rows, cols) in [(vec![0, 1], vec![1, 0]), (vec![1, 0], vec![0, 1])] {
            let mut v = new(rows, cols);
            let e = cross_anchor(&mut v, &b, &b, (1, 1), true, 0).unwrap_err();
            assert!(e.to_string().contains("not adjacent"));
        }
        for reset in [0, 2] {
            let mut v = new(vec![1, 0], vec![1, 0]);
            for up in [true, false] {
                assert_eq!(
                    cross_anchor(&mut v, &b, &b, (1, 1), up, reset).unwrap(),
                    reset == 0
                );
                let perm = if up { [0, 1] } else { [1, 0] };
                assert_eq!(v.row_at, perm);
                assert_eq!(v.col_at, perm);
            }
        }
    }

    #[test]
    fn products_of_incomparable_axis_generators_exceed_the_pair_limit() {
        let axis: Vec<_> = (0..=110).map(f64::from).collect();
        let row_grades = (1..=110).flat_map(|i| [(0, i), (i, 0)]).collect();
        let p = generators(axis.clone(), axis, row_grades);
        let per_axis = 110usize * 109 / 2;
        assert!(per_axis * per_axis > MAX_PAIRS);
        assert_eq!(p.arrangement().unwrap_err(),Error::TooLarge(format!("arrangement: more than {MAX_PAIRS} pairs of comparable anchors; coarsen the presentation")));
    }

    #[test]
    fn comparable_anchor_pairs_exceed_the_limit_before_sorting() {
        let anchors: Vec<_> = (0..8193).map(|i| (i, i)).collect();
        assert!((anchors.len() - 1) * anchors.len() / 2 > MAX_PAIRS);
        let scaled: Vec<_> = anchors
            .iter()
            .map(|&(x, y)| [f64::from(x), f64::from(y)])
            .collect();
        assert!(
            matches!(vertices(&anchors,&scaled),Err(Error::TooLarge(e)) if e.contains("pairs of comparable anchors"))
        );
    }
}
