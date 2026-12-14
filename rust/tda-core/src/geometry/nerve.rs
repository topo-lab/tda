//! The nerve of a family of sets, by clique expansion of their pairwise
//! intersection graph, shared by the full Čech complex ([`super::cech`])
//! and the ellipsoidal Čech complex.
//!
//! Input: `n` vertices and the edges of the pairwise graph, each with its
//! value, an upper bound and a witness (a fixed number of doubles the value
//! rule defines: a ball's center and squared radius for the Čech complex, a
//! point of the intersection for the ellipsoids). Level by level, every
//! simplex `p` is extended by each common neighbour `v` greater than its last
//! vertex (a candidate must be a clique: a nerve simplex has all its edges);
//! the candidate `s = p + [v]` gets a certified value from a [`NerveRule`]:
//!
//! 1. the **witness-inheritance shortcut**: a facet whose witness
//!    certifies the candidate too ([`NerveRule::covers`], tried on the parent
//!    only, or on the facets omitting the last vertex, then the one before,
//!    ..., the first: [`InheritFrom`]) gives the candidate's certificate
//!    ([`NerveRule::inherit`]);
//! 2. otherwise the rule computes it ([`NerveRule::solve`]).
//!
//! A certificate is a value (the filtration value before repair), an upper
//! bound, and the witness written into a buffer, which the candidate's own
//! cofaces read in turn (so the top dimension keeps no upper bound or
//! witness). Then:
//!
//! * **closure**: a candidate with a facet that is not in the complex (its
//!   value was above the cutoff) is dropped, either before its value is
//!   computed ([`Closure::BeforeValue`], used by both Čech builders) or
//!   after ([`Closure::AfterValue`]);
//! * **monotonicity repair against every facet**: the value is raised to the
//!   largest facet value, `faces = max(0, f_0, ..., f_d)` in facet order
//!   with `std::max` semantics, and `value = faces` when
//!   `value < faces` (counted in [`NerveStats::repairs`]); so a face is never
//!   above a coface, whatever rounding the rule's arithmetic does;
//! * **cutoff** ([`Cutoff`]), then the candidate is kept;
//! * **simplex budget**: the run stops with [`BudgetExceeded`] as soon as
//!   the simplices kept so far, vertices and edges included, exceed
//!   [`NerveOptions::max_simplices`] (checked after the vertices, after the
//!   edges and after every kept candidate).
//!
//! Every level keeps the order in which its simplices were found (the
//! edges' order for dimension 1, then parent by parent, candidates
//! ascending); facets are looked
//! up through a lexicographic index of each level.

use super::cpp_max;
use crate::grow;

/// A simplex of the level below a candidate, as the rule sees it.
#[derive(Clone, Copy, Debug)]
pub struct Facet<'a> {
    /// Its vertices, ascending.
    pub vertices: &'a [u32],
    /// Its value, after its own repair.
    pub value: f64,
    /// The upper bound of its certificate.
    pub upper: f64,
    /// Its witness ([`NerveRule::witness_len`] doubles).
    pub witness: &'a [f64],
}

/// What a rule returns for a candidate, beside the witness it writes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Certificate {
    /// The filtration value before the monotonicity repair.
    pub value: f64,
    /// An upper bound the rule keeps with the simplex (for its cofaces).
    pub upper: f64,
}

/// The value rule of a nerve.
pub trait NerveRule {
    /// Doubles per witness.
    fn witness_len(&self) -> usize;
    /// Whether the witness of `facet` certifies the candidate `facet + [opposite]`.
    fn covers(&mut self, facet: &Facet<'_>, opposite: u32) -> bool;
    /// The candidate's certificate when `facet` covers it; writes its witness.
    fn inherit(&mut self, facet: &Facet<'_>, witness: &mut [f64]) -> Certificate;
    /// The certificate of the candidate `simplex` (ascending) from scratch;
    /// writes its witness.
    fn solve(&mut self, simplex: &[u32], witness: &mut [f64]) -> Certificate;
}

/// Which facets the witness-inheritance shortcut tries.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum InheritFrom {
    /// None: every candidate is solved.
    Nothing,
    /// The parent (the facet without the candidate's last vertex) only.
    Parent,
    /// The facet without the last vertex, then without the one before, ...,
    /// then without the first; the first that covers.
    Facets,
}

/// When a candidate with a missing facet is dropped.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Closure {
    /// Before its value is computed.
    BeforeValue,
    /// After (its solve is counted in [`NerveStats::solved`]).
    AfterValue,
}

/// Which repaired values are kept.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Cutoff {
    /// `value <= c` (a NaN value is dropped).
    AtMost(f64),
    /// Not `value > c` (a NaN value is kept).
    NotAbove(f64),
}

impl Cutoff {
    #[inline(always)]
    fn keeps(self, value: f64) -> bool {
        match self {
            Cutoff::AtMost(c) => value <= c,
            Cutoff::NotAbove(c) => !(value > c),
        }
    }
}

/// The parameters of [`expand`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NerveOptions {
    /// Largest simplex dimension.
    pub max_dimension: usize,
    /// Most simplices, vertices and edges included.
    pub max_simplices: usize,
    /// See [`InheritFrom`].
    pub inherit_from: InheritFrom,
    /// See [`Closure`].
    pub closure: Closure,
    /// See [`Cutoff`]; not applied to the edges, which the caller chose.
    pub cutoff: Cutoff,
}

impl Default for NerveOptions {
    /// The full Čech builder's settings with its defaults: simplices up to
    /// dimension 3, the explicit complex's limit of
    /// [`MAX_SIMPLICES`](crate::complex::MAX_SIMPLICES) simplices, witnesses
    /// inherited from any covering facet, a candidate with a missing facet
    /// dropped before its value is computed, and no cutoff
    /// (`Cutoff::AtMost(f64::INFINITY)`).
    fn default() -> Self {
        NerveOptions {
            max_dimension: 3,
            max_simplices: crate::complex::MAX_SIMPLICES,
            inherit_from: InheritFrom::Facets,
            closure: Closure::BeforeValue,
            cutoff: Cutoff::AtMost(f64::INFINITY),
        }
    }
}

/// The pairwise graph: edge `k` is `u[k] < v[k]`, with its value, upper bound
/// and witness (`witnesses[k * len .. (k + 1) * len]`). No edge twice.
#[derive(Clone, Copy, Debug)]
pub struct Edges<'a> {
    /// Smaller endpoints.
    pub u: &'a [u32],
    /// Larger endpoints.
    pub v: &'a [u32],
    /// Values.
    pub values: &'a [f64],
    /// Upper bounds.
    pub uppers: &'a [f64],
    /// Witnesses, [`NerveRule::witness_len`] per edge. Read, with
    /// `uppers`, only when [`NerveOptions::max_dimension`] is 2 or more:
    /// otherwise it may be empty.
    pub witnesses: &'a [f64],
}

/// The simplices of one dimension, in the order they were found.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct NerveLevel {
    /// Vertices per simplex (dimension + 1).
    pub width: usize,
    /// `width` ascending vertex ids per simplex.
    pub vertices: Vec<u32>,
    /// Value per simplex.
    pub values: Vec<f64>,
}

impl NerveLevel {
    /// Number of simplices.
    pub fn len(&self) -> usize {
        self.values.len()
    }
    /// Whether there is none.
    pub fn is_empty(&self) -> bool {
        self.values.is_empty()
    }
}

/// Counters of one run.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct NerveStats {
    /// Candidates certified by a facet's witness.
    pub inherited: usize,
    /// Candidates the rule solved.
    pub solved: usize,
    /// Values raised to a facet's value.
    pub repairs: usize,
    /// Candidates dropped for a missing facet.
    pub not_closed: usize,
    /// Candidates dropped by the cutoff.
    pub above_cutoff: usize,
}

/// The nerve: `levels[d]` holds the simplices of dimension `d` (vertices at
/// value 0, the edges as given, then what the expansion kept).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Nerve {
    /// By dimension.
    pub levels: Vec<NerveLevel>,
    /// Counters.
    pub stats: NerveStats,
}

impl Nerve {
    /// Total number of simplices.
    pub fn len(&self) -> usize {
        self.levels.iter().map(NerveLevel::len).sum()
    }
    /// Whether there is none.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

/// The run kept more than [`NerveOptions::max_simplices`] simplices.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BudgetExceeded {
    /// The budget.
    pub limit: usize,
}

/// One level while it is expanded: rows in the order found, with a
/// lexicographic index for the facet lookup.
struct Level {
    width: usize,
    wlen: usize,
    verts: Vec<u32>,
    values: Vec<f64>,
    uppers: Vec<f64>,
    witnesses: Vec<f64>,
    /// Row indices in lexicographic order; empty when the rows already are.
    sorted: Vec<u32>,
    /// `first[a]..first[a + 1]`: the positions (in lexicographic order) of
    /// the rows starting with vertex `a`.
    first: Vec<u32>,
}

impl Level {
    fn new(width: usize, wlen: usize) -> Self {
        Level {
            width,
            wlen,
            verts: Vec::new(),
            values: Vec::new(),
            uppers: Vec::new(),
            witnesses: Vec::new(),
            sorted: Vec::new(),
            first: Vec::new(),
        }
    }

    #[inline(always)]
    fn len(&self) -> usize {
        self.values.len()
    }

    #[inline(always)]
    fn row(&self, i: usize) -> &[u32] {
        &self.verts[i * self.width..(i + 1) * self.width]
    }

    #[inline(always)]
    fn facet(&self, i: usize) -> Facet<'_> {
        Facet {
            vertices: self.row(i),
            value: self.values[i],
            upper: self.uppers[i],
            witness: &self.witnesses[i * self.wlen..(i + 1) * self.wlen],
        }
    }

    #[inline(always)]
    fn at(&self, position: usize) -> usize {
        if self.sorted.is_empty() {
            position
        } else {
            self.sorted[position] as usize
        }
    }

    fn index(&mut self, n: usize) {
        let w = self.width;
        let rows = self.len();
        let in_order =
            (1..rows).all(|i| self.verts[(i - 1) * w..i * w] < self.verts[i * w..(i + 1) * w]);
        self.sorted.clear();
        if !in_order {
            let verts = &self.verts;
            let mut order: Vec<u32> = memory_phase::capacity_collect!(0..rows as u32);
            order.sort_unstable_by(|&a, &b| {
                let (a, b) = (a as usize, b as usize);
                verts[a * w..(a + 1) * w].cmp(&verts[b * w..(b + 1) * w])
            });
            self.sorted = order;
        }
        self.first.clear();
        memory_phase::capacity_resize!(self.first, n + 1, (n) as u64 + 1u64, 0);
        for i in 0..rows {
            self.first[self.verts[i * w] as usize + 1] += 1;
        }
        for a in 0..n {
            self.first[a + 1] += self.first[a];
        }
    }

    /// The row equal to `key` (`width` ascending ids).
    fn find(&self, key: &[u32]) -> Option<usize> {
        let (mut lo, mut hi) = (
            self.first[key[0] as usize] as usize,
            self.first[key[0] as usize + 1] as usize,
        );
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let r = self.at(mid);
            match self.row(r)[1..].cmp(&key[1..]) {
                core::cmp::Ordering::Equal => return Some(r),
                core::cmp::Ordering::Less => lo = mid + 1,
                core::cmp::Ordering::Greater => hi = mid,
            }
        }
        None
    }

    fn into_output(self) -> NerveLevel {
        NerveLevel {
            width: self.width,
            vertices: self.verts,
            values: self.values,
        }
    }
}

/// The nerve of `n` vertices over the pairwise graph `edges` (see the module
/// documentation).
pub fn expand<R: NerveRule>(
    n: usize,
    edges: &Edges<'_>,
    rule: &mut R,
    opts: &NerveOptions,
) -> Result<Nerve, BudgetExceeded> {
    let budget = |count: usize| {
        if count > opts.max_simplices {
            Err(BudgetExceeded {
                limit: opts.max_simplices,
            })
        } else {
            Ok(())
        }
    };
    // A refusal from here on is reported as building the filtration.
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(6);
    let wlen = rule.witness_len();
    let mut out = Nerve::default();
    budget(n)?;
    out.levels.push(NerveLevel {
        width: 1,
        vertices: memory_phase::capacity_collect!(0..n as u32),
        values: memory_phase::capacity_repeat!(0.0, n, (n) as u64),
    });
    if opts.max_dimension == 0 {
        return Ok(out);
    }
    let m_edges = edges.values.len();
    let mut emitted = n;
    budget(emitted + m_edges)?;
    let mut level = Level::new(2, wlen);
    memory_phase::capacity_reserve!(level.verts, 2 * m_edges, 2u64 * (m_edges) as u64, reserve);
    let mut nbr: Vec<Vec<u32>> = memory_phase::capacity_repeat!(Vec::new(), n, (n) as u64);
    for k in 0..m_edges {
        let (a, b) = (edges.u[k], edges.v[k]);
        debug_assert!(a < b && (b as usize) < n);
        nbr[a as usize].push(b);
        level.verts.extend_from_slice(&[a, b]);
    }
    for list in &mut nbr {
        if !list.windows(2).all(|p| p[0] < p[1]) {
            list.sort_unstable();
        }
    }
    grow::extend(&mut level.values, edges.values);
    // A level's upper bounds and witnesses are read by its cofaces only.
    if opts.max_dimension >= 2 {
        grow::extend(&mut level.uppers, edges.uppers);
        grow::extend(&mut level.witnesses, &edges.witnesses[..m_edges * wlen]);
    }

    let mut cand: Vec<u32> = Vec::new();
    let mut merged: Vec<u32> = Vec::new();
    let mut s: Vec<u32> = Vec::new();
    let mut key: Vec<u32> = Vec::new();
    let mut facet_row: Vec<Option<usize>> = Vec::new();
    let mut witness = memory_phase::capacity_repeat!(0.0f64, wlen, (wlen) as u64);
    let mut d = 2usize;
    while d <= opts.max_dimension && level.len() > 0 {
        level.index(n);
        emitted += level.len();
        let m = d + 1;
        let mut next = Level::new(m, wlen);
        // The top level has no coface to read its certificates.
        let certified = d < opts.max_dimension;
        memory_phase::capacity_resize!(s, m, (m) as u64, 0);
        memory_phase::capacity_resize!(key, d, (d) as u64, 0);
        memory_phase::capacity_resize!(facet_row, m, (m) as u64, None);
        for e in 0..level.len() {
            let parent = level.row(e);
            // Candidates: neighbours greater than the last vertex, common to every vertex.
            cand.clear();
            cand.extend_from_slice(&nbr[parent[d - 1] as usize]);
            let mut vi = 0;
            while vi + 1 < d && !cand.is_empty() {
                let list = &nbr[parent[vi] as usize];
                merged.clear();
                let (mut x, mut y) = (0, 0);
                while x < cand.len() && y < list.len() {
                    match cand[x].cmp(&list[y]) {
                        core::cmp::Ordering::Less => x += 1,
                        core::cmp::Ordering::Greater => y += 1,
                        core::cmp::Ordering::Equal => {
                            merged.push(cand[x]);
                            x += 1;
                            y += 1;
                        }
                    }
                }
                core::mem::swap(&mut cand, &mut merged);
                vi += 1;
            }
            for &v in &cand {
                s[..d].copy_from_slice(level.row(e));
                s[d] = v;
                // The facets: the one omitting v is the parent; find the others.
                facet_row[d] = Some(e);
                let mut closed = true;
                for j in 0..d {
                    let mut at = 0;
                    for (t, &x) in s.iter().enumerate() {
                        if t != j {
                            key[at] = x;
                            at += 1;
                        }
                    }
                    facet_row[j] = level.find(&key);
                    if facet_row[j].is_none() {
                        closed = false;
                        if opts.closure == Closure::BeforeValue {
                            break;
                        }
                    }
                }
                if !closed && opts.closure == Closure::BeforeValue {
                    out.stats.not_closed += 1;
                    continue;
                }

                // The value: a facet's witness, or the rule from scratch.
                let mut cert = None;
                let tried = match opts.inherit_from {
                    InheritFrom::Nothing => 0,
                    InheritFrom::Parent => 1,
                    InheritFrom::Facets => m,
                };
                for j in (m - tried..m).rev() {
                    if let Some(f) = facet_row[j] {
                        let facet = level.facet(f);
                        if rule.covers(&facet, s[j]) {
                            cert = Some(rule.inherit(&facet, &mut witness));
                            out.stats.inherited += 1;
                            break;
                        }
                    }
                }
                let cert = match cert {
                    Some(c) => c,
                    None => {
                        out.stats.solved += 1;
                        rule.solve(&s, &mut witness)
                    }
                };
                if !closed {
                    out.stats.not_closed += 1;
                    continue;
                }

                // Monotone against every facet, then the cutoff.
                let mut faces = 0.0f64;
                for f in facet_row.iter().take(m) {
                    faces = cpp_max(faces, level.values[f.unwrap()]);
                }
                let mut value = cert.value;
                if value < faces {
                    value = faces;
                    out.stats.repairs += 1;
                }
                if !opts.cutoff.keeps(value) {
                    out.stats.above_cutoff += 1;
                    continue;
                }
                grow::extend(&mut next.verts, &s);
                grow::push(&mut next.values, value);
                if certified {
                    grow::push(&mut next.uppers, cert.upper);
                    grow::extend(&mut next.witnesses, &witness);
                }
                budget(emitted + next.len())?;
            }
        }
        let done = core::mem::replace(&mut level, next);
        out.levels.push(done.into_output());
        d += 1;
    }
    out.levels.push(level.into_output());
    // Levels the expansion found empty hold nothing; the vertices stay.
    while out.levels.len() > 1 && out.levels.last().is_some_and(NerveLevel::is_empty) {
        out.levels.pop();
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A rule whose witness is one number naming the simplex it was made
    /// for (the sum of `10^v` over its vertices), and whose facets "cover"
    /// when the opposite vertex is in `covers_with`: records which facet each
    /// candidate inherited from.
    struct Recorder {
        covers_with: Vec<u32>,
        inherited_from: Vec<(Vec<u32>, f64)>,
    }

    fn tag(s: &[u32]) -> f64 {
        s.iter().map(|&v| 10f64.powi(v as i32)).sum()
    }

    impl NerveRule for Recorder {
        fn witness_len(&self) -> usize {
            1
        }
        fn covers(&mut self, _facet: &Facet<'_>, opposite: u32) -> bool {
            self.covers_with.contains(&opposite)
        }
        fn inherit(&mut self, facet: &Facet<'_>, witness: &mut [f64]) -> Certificate {
            witness[0] = facet.witness[0];
            self.inherited_from
                .push((facet.vertices.to_vec(), facet.witness[0]));
            Certificate {
                value: facet.value,
                upper: facet.upper,
            }
        }
        fn solve(&mut self, simplex: &[u32], witness: &mut [f64]) -> Certificate {
            witness[0] = tag(simplex);
            Certificate {
                value: 1.0,
                upper: 1.0,
            }
        }
    }

    fn complete_graph(n: u32) -> (Vec<u32>, Vec<u32>, Vec<f64>, Vec<f64>) {
        let (mut u, mut v, mut values, mut witnesses) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for a in 0..n {
            for b in a + 1..n {
                u.push(a);
                v.push(b);
                values.push(1.0);
                witnesses.push(tag(&[a, b]));
            }
        }
        (u, v, values, witnesses)
    }

    fn opts(inherit_from: InheritFrom) -> NerveOptions {
        NerveOptions {
            max_dimension: 2,
            max_simplices: usize::MAX,
            inherit_from,
            closure: Closure::BeforeValue,
            cutoff: Cutoff::AtMost(10.0),
        }
    }

    /// The facets are tried omitting the last vertex first, then the one
    /// before, ...: the triangle [0, 1, 2] inherits from [0, 1] when 2 covers
    /// (the parent), else from [0, 2] when 1 covers, else from [1, 2].
    #[test]
    fn inheritance_tries_the_facets_from_the_last_vertex_down() {
        let (u, v, values, witnesses) = complete_graph(3);
        let edges = Edges {
            u: &u,
            v: &v,
            values: &values,
            uppers: &values,
            witnesses: &witnesses,
        };
        for (covers_with, from) in [
            (vec![0, 1, 2], vec![0, 1]),
            (vec![0, 1], vec![0, 2]),
            (vec![0], vec![1, 2]),
        ] {
            let mut rule = Recorder {
                covers_with,
                inherited_from: Vec::new(),
            };
            let nerve = expand(3, &edges, &mut rule, &opts(InheritFrom::Facets)).unwrap();
            assert_eq!(nerve.stats.inherited, 1);
            assert_eq!(rule.inherited_from, vec![(from.clone(), tag(&from))]);
        }
        // Parent only: [0, 2] and [1, 2] are not tried.
        let mut rule = Recorder {
            covers_with: vec![0, 1],
            inherited_from: Vec::new(),
        };
        let nerve = expand(3, &edges, &mut rule, &opts(InheritFrom::Parent)).unwrap();
        assert_eq!((nerve.stats.inherited, nerve.stats.solved), (0, 1));
    }

    /// Closure before the value skips the solve; after it, the solve is
    /// counted and the candidate still dropped. The repair raises to every
    /// facet; the budget counts vertices, edges and kept candidates.
    #[test]
    fn unsorted_neighbour_contracts() {
        assert!(Nerve::default().is_empty());
        let mut rule = Recorder {
            covers_with: vec![0, 1, 2],
            inherited_from: Vec::new(),
        };
        let edges = Edges {
            u: &[0, 1, 0],
            v: &[2, 2, 1],
            values: &[1.; 3],
            uppers: &[1.; 3],
            witnesses: &[101., 110., 11.],
        };
        let o = NerveOptions {
            inherit_from: InheritFrom::Nothing,
            ..Default::default()
        };
        let nerve = expand(3, &edges, &mut rule, &o).unwrap();
        assert_eq!(nerve.levels[2].vertices, [0, 1, 2]);
        assert_eq!(nerve.stats.solved, 1);
        assert!(rule.inherited_from.is_empty());
    }

    #[test]
    fn closure_repair_cutoff_and_budget() {
        let (u, v, mut values, witnesses) = complete_graph(4);
        // The edge [2, 3] above the others: its cofaces are raised to it.
        values[5] = 5.0;
        let edges = Edges {
            u: &u,
            v: &v,
            values: &values,
            uppers: &values,
            witnesses: &witnesses,
        };
        let mut rule = Recorder {
            covers_with: vec![],
            inherited_from: Vec::new(),
        };
        let mut o = opts(InheritFrom::Facets);
        o.max_dimension = 3;
        let nerve = expand(4, &edges, &mut rule, &o).unwrap();
        // Triangles [0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]: those with the
        // edge [2, 3] are raised to 5, and so is the tetrahedron.
        assert_eq!(nerve.levels[2].values, vec![1.0, 1.0, 5.0, 5.0]);
        assert_eq!(nerve.levels[3].values, vec![5.0]);
        assert_eq!(nerve.stats.repairs, 3);
        // A cutoff of 4 drops them, and the tetrahedron (a candidate from its
        // parent [0, 1, 2]) misses two facets.
        o.cutoff = Cutoff::AtMost(4.0);
        let nerve = expand(4, &edges, &mut rule, &o).unwrap();
        assert_eq!(nerve.levels[2].vertices, vec![0, 1, 2, 0, 1, 3]);
        assert_eq!(nerve.levels.len(), 3);
        assert_eq!((nerve.stats.above_cutoff, nerve.stats.not_closed), (2, 1));
        // After the value: the tetrahedron is solved, then dropped.
        o.closure = Closure::AfterValue;
        let nerve = expand(4, &edges, &mut rule, &o).unwrap();
        assert_eq!((nerve.stats.solved, nerve.stats.not_closed), (5, 1));
        // Budget: 4 vertices + 6 edges + 4 triangles + 1 tetrahedron = 15.
        o.cutoff = Cutoff::AtMost(10.0);
        o.max_simplices = 15;
        assert_eq!(expand(4, &edges, &mut rule, &o).unwrap().len(), 15);
        o.max_simplices = 14;
        assert_eq!(
            expand(4, &edges, &mut rule, &o),
            Err(BudgetExceeded { limit: 14 })
        );
        o.max_simplices = 9;
        assert_eq!(
            expand(4, &edges, &mut rule, &o),
            Err(BudgetExceeded { limit: 9 })
        );
        o.max_simplices = 3;
        assert_eq!(
            expand(4, &edges, &mut rule, &o),
            Err(BudgetExceeded { limit: 3 })
        );
    }

    /// A NaN value is dropped by `AtMost` and kept by `NotAbove`, and the
    /// repair leaves it NaN (`std::max(NaN, f)` is NaN).
    #[test]
    fn nan_values_and_the_cutoffs() {
        struct NanRule(bool);
        impl NerveRule for NanRule {
            fn witness_len(&self) -> usize {
                0
            }
            fn covers(&mut self, _: &Facet<'_>, _: u32) -> bool {
                self.0
            }
            fn inherit(&mut self, _: &Facet<'_>, _: &mut [f64]) -> Certificate {
                assert!(self.0);
                Certificate {
                    value: f64::NAN,
                    upper: f64::NAN,
                }
            }
            fn solve(&mut self, _: &[u32], _: &mut [f64]) -> Certificate {
                Certificate {
                    value: f64::NAN,
                    upper: f64::NAN,
                }
            }
        }
        let (u, v, values, _) = complete_graph(3);
        let edges = Edges {
            u: &u,
            v: &v,
            values: &values,
            uppers: &values,
            witnesses: &[],
        };
        let mut o = opts(InheritFrom::Facets);
        let dropped = expand(3, &edges, &mut NanRule(false), &o).unwrap();
        assert_eq!(
            (
                dropped.levels.len(),
                dropped.stats.above_cutoff,
                dropped.stats.repairs
            ),
            (2, 1, 0)
        );
        o.cutoff = Cutoff::NotAbove(10.0);
        let kept = expand(3, &edges, &mut NanRule(false), &o).unwrap();
        assert!(kept.levels[2].values[0].is_nan());
        assert_eq!((kept.stats.solved, kept.stats.inherited), (1, 0));
        let inherited = expand(3, &edges, &mut NanRule(true), &o).unwrap();
        assert_eq!((inherited.stats.solved, inherited.stats.inherited), (0, 1));
        assert!(inherited.levels[2].values[0].is_nan());
    }

    /// Edges given out of lexicographic order: found and emitted in the
    /// order given, facets still found.
    #[test]
    fn edges_in_any_order() {
        let (u, v, values, witnesses) = complete_graph(4);
        let order = [5usize, 0, 3, 1, 4, 2];
        let pick = |x: &Vec<u32>| order.iter().map(|&i| x[i]).collect::<Vec<u32>>();
        let (u2, v2) = (pick(&u), pick(&v));
        let values2: Vec<f64> = order.iter().map(|&i| values[i]).collect();
        let w2: Vec<f64> = order.iter().map(|&i| witnesses[i]).collect();
        let edges = Edges {
            u: &u2,
            v: &v2,
            values: &values2,
            uppers: &values2,
            witnesses: &w2,
        };
        let mut rule = Recorder {
            covers_with: vec![],
            inherited_from: Vec::new(),
        };
        let mut o = opts(InheritFrom::Facets);
        o.max_dimension = 3;
        let nerve = expand(4, &edges, &mut rule, &o).unwrap();
        assert_eq!(
            nerve.levels[1].vertices,
            vec![2, 3, 0, 1, 1, 2, 0, 2, 1, 3, 0, 3]
        );
        assert_eq!(nerve.levels[2].len(), 4);
        assert_eq!(nerve.levels[3].len(), 1);
    }
}
