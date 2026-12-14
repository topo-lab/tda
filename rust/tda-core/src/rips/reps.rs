//! Representatives of the Rips pairs: cocycles (cohomology) and cycles
//! (homology).
//!
//! Both are computed on the uncollapsed filtration, the one whose simplices
//! the caller sees (the edge collapse changes the complex, so its cocycles
//! are not cocycles of the Rips complex), with every working column bounded
//! in memory (`WORKING_BYTES`; past it, `Error::TooLarge`). When only cycles
//! are asked for and the uncollapsed reduction outgrows that bound, the
//! cycles are computed on the collapsed filtration instead: its complexes
//! are subcomplexes of the Rips complexes, homotopy equivalent through the
//! inclusions, so its cycles are cycles of the Rips complex and represent
//! the same bars.
//!
//! * **Cocycles.** The cohomology reduction of `reduce.rs` already holds one:
//!   the reduction column `V` of a pair `(σ, τ)` is `σ` plus later simplices
//!   whose coboundaries were added, and its coboundary has no simplex before
//!   `τ`. So it is a cocycle of the complex just before `τ`, vanishing before
//!   `σ`. An essential class's column reduces to zero: a cocycle of the whole
//!   complex. H0: the indicator of the component that a death edge merges
//!   into the other, as it was just before (union by size: the smaller one),
//!   and of every final component for the essential classes.
//! * **Cycles.** A second, homology-side reduction over the boundary columns
//!   of the death simplices `τ` found by the cohomology pass, in increasing
//!   filtration order ([12](https://topolab.ai/tda/docs/references/#de-silva-morozov-and-vejdemo-johansson-2011): the pairs are the same, so only those
//!   columns are needed). The reduced column of `τ` is a cycle whose latest
//!   simplex is `σ` and which is the boundary of a chain created by `τ`. A low
//!   that is the facet of an apparent pair (never a column, see `sweep.rs`)
//!   is cancelled with the boundary of its apparent cofacet. Past the pivot
//!   the reduction goes on ("exhaustive", as in Ripser's
//!   `tight-representative-cycles` branch): every entry below `σ` that is a
//!   low of an earlier column is cancelled too, which tends to give shorter
//!   cycles made of early simplices. H0: `∂(death edge)`, the 0-cycle
//!   `[u] - [v]` on the two vertices it joins.

use super::adj::{Adj, DenseAdj, SparseAdj, MAX_VERTS, NONE};
use super::graph::Edges;
use super::reduce::{self, compact_from, Ctx, Record};
use super::simplex::Binom;
use super::{bitset_limit, collapse, sweep, use_dense, RipsOptions};
use crate::field::{Field, Zp, Z2};
use crate::heap::{Entry, RadixHeap};
use crate::pivots::PivotMap;
use crate::{Error, Pair};

/// Memory the representative path lets one working column take (and twice
/// that for the columns it stores per dimension) before it refuses the input
/// with [`Error::TooLarge`] rather than run the module out of memory. Without
/// the edge collapse, a long-lived class in a dense filtration (a noisy
/// circle of a few thousand points at the enclosing radius) can fill a
/// working column with tens of millions of entries.
const WORKING_BYTES: usize = 1 << 28;

#[cfg(test)]
thread_local! {
    static LIMIT_OVERRIDE: core::cell::Cell<Option<usize>> = const { core::cell::Cell::new(None) };
    /// Treat the uncollapsed attempt as too large (tests the fallback).
    static FORCE_COLLAPSE: core::cell::Cell<bool> = const { core::cell::Cell::new(false) };
}

/// [`WORKING_BYTES`] in entries of a field.
fn entry_limit<F: Field>() -> usize {
    #[cfg(test)]
    if let Some(v) = LIMIT_OVERRIDE.with(|c| c.get()) {
        return v;
    }
    WORKING_BYTES / core::mem::size_of::<Entry<F::E>>().max(1)
}

fn too_large(d: usize, what: &str) -> String {
    format!(
        "the {what} of dimension {d} outgrew {} MiB: representatives are computed without the edge collapse; \
         use a maxEdgeLength below the enclosing radius, or fewer points (ripsPersistence without \
         representatives gives the diagram alone)",
        WORKING_BYTES >> 20
    )
}

/// Which representatives to compute.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RepresentativeKind {
    /// Homology: chains of simplices with zero boundary, every simplex
    /// present at the birth (the loop, surface, ... that the bar stands for).
    Cycles,
    /// Cohomology: cochains with zero coboundary up to the death, vanishing
    /// before the birth (what Ripser's cohomology reduction holds).
    Cocycles,
}

/// Representatives of some of the pairs, flattened. Representative `i`
/// stands for `pairs[pair[i]]` (increasing in `i`); its simplices are
/// `simplex_start[i] .. simplex_start[i + 1]`, in filtration order, each
/// with `dim + 1` vertex ids (ascending) in
/// `vertices[vertex_start[i] .. vertex_start[i + 1]]` and one coefficient
/// in `(-p/2, p/2]` in `coefficients` (always 1 over Z/2). Simplices are
/// oriented by their ascending vertex order.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Representatives {
    /// The pair each representative stands for (index into the pairs).
    pub pair: Vec<u32>,
    /// Offsets into `coefficients` (one entry per simplex); length `len + 1`.
    pub simplex_start: Vec<u32>,
    /// Offsets into `vertices`; length `len + 1`.
    pub vertex_start: Vec<u32>,
    /// Vertex ids, `dim + 1` per simplex.
    pub vertices: Vec<u32>,
    /// Field coefficient per simplex, in `(-p/2, p/2]`.
    pub coefficients: Vec<i32>,
}

/// A Rips diagram with representatives.
#[derive(Clone, Debug, PartialEq)]
pub struct RipsRepresentatives {
    /// The pairs, as `rips_from_points` returns them (same multiset).
    pub pairs: Vec<Pair>,
    /// The representatives of the requested pairs.
    pub representatives: Representatives,
}

/// Collects representatives in any order; `finish` sorts them by pair.
struct Builder {
    /// (pair, start in `coefficients`, start in `vertices`) per representative.
    items: Vec<(u32, u32, u32)>,
    vertices: Vec<u32>,
    coefficients: Vec<i32>,
}

impl Builder {
    fn new() -> Self {
        Builder {
            items: Vec::new(),
            vertices: Vec::new(),
            coefficients: Vec::new(),
        }
    }

    fn begin(&mut self, pair: usize) {
        self.items.push((
            pair as u32,
            self.coefficients.len() as u32,
            self.vertices.len() as u32,
        ));
    }

    /// The current lengths, for [`Builder::rollback`].
    fn mark(&self) -> (usize, usize, usize) {
        (
            self.items.len(),
            self.vertices.len(),
            self.coefficients.len(),
        )
    }

    /// Forgets every representative begun after `mark`.
    fn rollback(&mut self, mark: (usize, usize, usize)) {
        self.items.truncate(mark.0);
        self.vertices.truncate(mark.1);
        self.coefficients.truncate(mark.2);
    }

    fn simplex(&mut self, vertices: &[u32], c: i32) {
        self.vertices.extend_from_slice(vertices);
        self.coefficients.push(c);
    }

    fn finish(self) -> Representatives {
        let Builder {
            mut items,
            vertices,
            coefficients,
        } = self;
        let ends: Vec<(u32, u32)> =
            memory_phase::capacity_collect!((0..items.len()).map(|i| match items.get(i + 1) {
                Some(&(_, s, v)) => (s, v),
                None => (coefficients.len() as u32, vertices.len() as u32),
            }));
        let mut order: Vec<usize> = memory_phase::capacity_collect!(0..items.len());
        order.sort_unstable_by_key(|&i| items[i].0);
        let mut out = Representatives {
            pair: memory_phase::capacity_vec!(items.len(), (items.len()) as u64),
            simplex_start: memory_phase::capacity_vec!(
                items.len() + 1,
                (items.len()) as u64 + 1u64
            ),
            vertex_start: memory_phase::capacity_vec!(items.len() + 1, (items.len()) as u64 + 1u64),
            vertices: memory_phase::capacity_vec!(vertices.len(), (vertices.len()) as u64),
            coefficients: memory_phase::capacity_vec!(
                coefficients.len(),
                (coefficients.len()) as u64
            ),
        };
        out.simplex_start.push(0);
        out.vertex_start.push(0);
        for &i in &order {
            let (pair, s0, v0) = items[i];
            let (s1, v1) = ends[i];
            out.pair.push(pair);
            out.coefficients
                .extend_from_slice(&coefficients[s0 as usize..s1 as usize]);
            out.vertices
                .extend_from_slice(&vertices[v0 as usize..v1 as usize]);
            out.simplex_start.push(out.coefficients.len() as u32);
            out.vertex_start.push(out.vertices.len() as u32);
        }
        items.clear();
        out
    }
}

/// H0 by union-find, as `super::h0`, plus the representatives of H0 when
/// `want` (the death edges' boundaries, or the components' indicators).
fn h0(
    e: &Edges,
    out: &mut Vec<Pair>,
    kind: RepresentativeKind,
    want: bool,
    p: u32,
    reps: &mut Builder,
) -> Vec<bool> {
    let n = e.n;
    let mut parent: Vec<u32> = memory_phase::capacity_collect!(0..n as u32);
    let mut size = memory_phase::capacity_repeat!(1u32, n, (n) as u64);
    // Component member lists (cocycles only): next[v], and the last member
    // of each root's list.
    let lists = want && kind == RepresentativeKind::Cocycles;
    let mut next = if lists {
        memory_phase::capacity_repeat!(NONE, n, (n) as u64)
    } else {
        Vec::new()
    };
    let mut last: Vec<u32> = if lists {
        memory_phase::capacity_collect!(0..n as u32)
    } else {
        Vec::new()
    };
    let mut members: Vec<u32> = Vec::new();
    let collect = |next: &[u32], root: u32, members: &mut Vec<u32>| {
        members.clear();
        let mut x = root;
        while x != NONE {
            members.push(x);
            x = next[x as usize];
        }
        members.sort_unstable();
    };
    let find = |parent: &mut Vec<u32>, mut x: u32| {
        while parent[x as usize] != x {
            let g = parent[parent[x as usize] as usize];
            parent[x as usize] = g;
            x = g;
        }
        x
    };
    let minus_one = if p == 2 { 1 } else { -1 };
    let mut is_mst = memory_phase::capacity_repeat!(false, e.len(), (e.len()) as u64);
    for (r, merged) in is_mst.iter_mut().enumerate() {
        let a = find(&mut parent, e.u[r]);
        let b = find(&mut parent, e.v[r]);
        if a == b {
            continue;
        }
        let (big, small) = if size[a as usize] >= size[b as usize] {
            (a, b)
        } else {
            (b, a)
        };
        if e.d[r] > 0.0 {
            if want {
                reps.begin(out.len());
                match kind {
                    RepresentativeKind::Cycles => {
                        // ∂[v, u] = [u] - [v], v < u.
                        reps.simplex(&[e.v[r]], minus_one);
                        reps.simplex(&[e.u[r]], 1);
                    }
                    RepresentativeKind::Cocycles => {
                        collect(&next, small, &mut members);
                        for &x in &members {
                            reps.simplex(&[x], 1);
                        }
                    }
                }
            }
            out.push(Pair {
                dim: 0,
                birth: 0.0,
                death: e.d[r],
            });
        }
        parent[small as usize] = big;
        size[big as usize] += size[small as usize];
        if lists {
            next[last[big as usize] as usize] = small;
            last[big as usize] = last[small as usize];
        }
        *merged = true;
    }
    for v in 0..n as u32 {
        if parent[v as usize] != v {
            continue;
        }
        if lists {
            reps.begin(out.len());
            collect(&next, v, &mut members);
            for &x in &members {
                reps.simplex(&[x], 1);
            }
        }
        out.push(Pair {
            dim: 0,
            birth: 0.0,
            death: f64::INFINITY,
        });
    }
    is_mst
}

/// Cancels the entry `k` (coefficient `c`, just popped as the working
/// column's latest entry) with a column whose latest entry is `k`: a stored
/// reduced column, or the boundary of `k`'s apparent cofacet. Pushes the
/// rest of that column, scaled. False if there is none.
#[allow(clippy::too_many_arguments)]
#[inline]
fn cancel<A: Adj, F: Field>(
    ctx: &Ctx<'_, A>,
    f: &F,
    d: usize,
    lows: &PivotMap,
    off: &[u32],
    store: &[Entry<F::E>],
    heap: &mut RadixHeap<F::E>,
    k: u64,
    c: F::E,
) -> bool {
    if let Some(slot) = lows.get(k) {
        let col = &store[off[slot as usize] as usize..off[slot as usize + 1] as usize];
        let factor = f.neg(f.mul(c, f.inv(col[0].c)));
        for e in &col[1..] {
            heap.push(Entry {
                key: !e.key,
                c: f.mul(factor, e.c),
            });
        }
        return true;
    }
    if let Some((t, neg)) = ctx.apparent_cofacet(k, d) {
        let factor = f.neg(f.mul(c, f.inv(f.sign(neg))));
        ctx.boundary(t, d + 1, |fk, fneg| {
            if fk != k {
                heap.push(Entry {
                    key: !fk,
                    c: f.mul(factor, f.sign(fneg)),
                });
            }
        });
        return true;
    }
    false
}

/// The cycles of the dimension-`d` pairs: the homology reduction of the
/// boundary columns of the death simplices, in increasing order. The working
/// column is a max-queue (keys stored complemented in the min radix heap).
fn cycles<A: Adj, F: Field>(
    ctx: &Ctx<'_, A>,
    f: &F,
    d: usize,
    deaths: &mut [(u64, u64, u32)],
    reps: &mut Builder,
) -> Result<(), String> {
    deaths.sort_unstable_by_key(|x| x.0);
    // Columns after the last reported pair are never needed.
    let Some(last) = deaths.iter().rposition(|x| x.2 != NONE) else {
        return Ok(());
    };
    let limit = entry_limit::<F>();
    let mut scratch: Vec<Entry<F::E>> = Vec::new();
    let deaths = &deaths[..=last];
    let mut lows = PivotMap::with_capacity(deaths.len());
    let mut off: Vec<u32> =
        memory_phase::capacity_vec!(deaths.len() + 1, (deaths.len()) as u64 + 1u64);
    off.push(0);
    let mut store: Vec<Entry<F::E>> = Vec::new();
    let mut heap: RadixHeap<F::E> = RadixHeap::new();
    let mut column: Vec<Entry<F::E>> = Vec::new();
    let mut verts = [0u32; MAX_VERTS];
    for &(tau, sigma, pair) in deaths {
        heap.clear();
        ctx.boundary(tau, d + 1, |k, neg| {
            heap.push(Entry {
                key: !k,
                c: f.sign(neg),
            })
        });
        let start = compact_from(limit);
        let mut heap_at = start;
        let mut bound = |heap: &mut RadixHeap<F::E>| -> Result<(), String> {
            if heap.len() > heap_at.min(limit) {
                heap.compact(f, &mut scratch);
                heap_at = start.max(2 * heap.len());
                if heap.len() > limit / 2 {
                    return Err(too_large(d, "working column of the cycle pass"));
                }
            }
            Ok(())
        };
        // Reduce until the latest entry is the birth σ.
        // The dual pass recorded (sigma,tau). Earlier columns must
        // cancel every higher pivot and cannot cancel sigma itself.
        let c = loop {
            let e = heap
                .pop_pivot(f)
                .expect("paired death column cannot vanish before its recorded birth");
            let k = !e.key;
            if k == sigma {
                break e.c;
            }
            let eliminated = cancel(ctx, f, d, &lows, &off, &store, &mut heap, k, e.c);
            assert!(
                eliminated,
                "death {tau:#x} does not reduce to its birth {sigma:#x}, unexpected pivot {k:#x}"
            );
            bound(&mut heap)?;
        };
        column.clear();
        column.push(Entry { key: sigma, c });
        if pair == NONE {
            // Not reported (zero length): store the column as it stands.
            while let Some(e) = heap.pop_pivot(f) {
                column.push(Entry {
                    key: !e.key,
                    c: e.c,
                });
            }
        } else {
            // Exhaustive reduction below the pivot.
            while let Some(e) = heap.pop_pivot(f) {
                let k = !e.key;
                if cancel(ctx, f, d, &lows, &off, &store, &mut heap, k, e.c) {
                    bound(&mut heap)?;
                } else {
                    column.push(Entry { key: k, c: e.c });
                }
            }
            reps.begin(pair as usize);
            for e in column.iter().rev() {
                let nv = ctx.verts(e.key, d, &mut verts);
                reps.simplex(&verts[..nv], f.signed(e.c));
            }
        }
        lows.insert(sigma, (off.len() - 1) as u32);
        store.extend_from_slice(&column);
        if store.len() > 2 * limit {
            return Err(too_large(d, "stored columns of the cycle pass"));
        }
        off.push(store.len() as u32);
    }
    Ok(())
}

/// The filtration and what to record, for [`higher_with`].
struct Job<'a> {
    e: &'a Edges,
    is_mst: &'a [bool],
    binom: &'a Binom,
    kind: RepresentativeKind,
    /// `want[d]`: representatives of dimension `d`; `want.len() = max_dim + 1`.
    want: &'a [bool],
}

/// Dimensions `1..=max_dim`, with representatives where `job.want` says.
fn higher_with<A: Adj, F: Field>(
    adj: &A,
    f: &F,
    job: &Job<'_>,
    out: &mut Vec<Pair>,
    reps: &mut Builder,
) -> Result<(), String> {
    let Job {
        e,
        is_mst,
        binom,
        kind,
        want,
    } = *job;
    let bits = e.n <= bitset_limit();
    let (lens_min, cols1) = if bits {
        sweep::sweep_edges(e, is_mst)
    } else {
        sweep::sweep_edges_lists(e, adj, is_mst)
    };
    let ctx = Ctx {
        adj,
        e,
        binom,
        lens_min: &lens_min,
    };
    let mut prev = None;
    let mut cols1 = Some(cols1);
    let mut verts = [0u32; MAX_VERTS];
    for (d, &wanted) in want.iter().enumerate().skip(1) {
        let cols = match &prev {
            None => cols1.take().unwrap_or_default(),
            Some(prev) if bits => sweep::sweep_simplices(e, d, binom, prev),
            Some(prev) => sweep::sweep_simplices_lists(e, adj, d, binom, prev),
        };
        let mut rec = Record::new(
            true,
            wanted && kind == RepresentativeKind::Cocycles,
            wanted && kind == RepresentativeKind::Cycles,
        );
        let pivots = reduce::reduce(&ctx, f, d, &cols, entry_limit::<F>(), out, &mut rec)
            .ok_or_else(|| too_large(d, "cohomology reduction"))?;
        for (i, &(pair, start)) in rec.items.iter().enumerate() {
            let end = rec
                .items
                .get(i + 1)
                .map_or(rec.store.len(), |x| x.1 as usize);
            reps.begin(pair as usize);
            for e in &rec.store[start as usize..end] {
                let nv = ctx.verts(e.key, d, &mut verts);
                reps.simplex(&verts[..nv], f.signed(e.c));
            }
        }
        if rec.cycles {
            cycles(&ctx, f, d, &mut rec.deaths, reps)?;
        }
        prev = Some(pivots);
    }
    Ok(())
}

/// The diagram and the representatives of the dimensions in `dims` (others
/// ignored) for the edges of a filtration.
pub(crate) fn run(
    edges: Edges,
    opts: &RipsOptions,
    kind: RepresentativeKind,
    dims: &[usize],
) -> Result<RipsRepresentatives, Error> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(4);
    let mut want =
        memory_phase::capacity_repeat!(false, opts.max_dim + 1, (opts.max_dim) as u64 + 1u64);
    for &d in dims {
        if d <= opts.max_dim {
            want[d] = true;
        }
    }
    let mut pairs = Vec::new();
    let mut reps = Builder::new();
    let is_mst = h0(&edges, &mut pairs, kind, want[0], opts.modulus, &mut reps);
    if opts.max_dim > 0 && edges.len() > 0 {
        let n = edges.n;
        let binom = super::key_table(n, opts.max_dim, edges.len())?;
        let z = Zp::new(opts.modulus);
        let higher = |e: &Edges, is_mst: &[bool], out: &mut Vec<Pair>, r: &mut Builder| {
            let job = Job {
                e,
                is_mst,
                binom: &binom,
                kind,
                want: &want,
            };
            match (opts.modulus == 2, use_dense(e)) {
                (true, true) => higher_with(&DenseAdj::new(e), &Z2, &job, out, r),
                (true, false) => higher_with(&SparseAdj::new(e), &Z2, &job, out, r),
                (false, true) => higher_with(&DenseAdj::new(e), &z, &job, out, r),
                (false, false) => higher_with(&SparseAdj::new(e), &z, &job, out, r),
            }
        };
        let (h0_pairs, h0_reps) = (pairs.len(), reps.mark());
        let first = {
            #[cfg(test)]
            if FORCE_COLLAPSE.with(|c| c.get()) {
                Err("forced".to_string())
            } else {
                higher(&edges, &is_mst, &mut pairs, &mut reps)
            }
            #[cfg(not(test))]
            higher(&edges, &is_mst, &mut pairs, &mut reps)
        };
        if let Err(m) = first {
            // Cycles of the collapsed filtration are cycles of the Rips
            // complex representing the same bars (its complexes are
            // subcomplexes, homotopy equivalent through the inclusions),
            // so when no cocycle of dimension >= 1 is asked for, the
            // collapse is a way out. Cocycles of the collapsed complex
            // are not cocycles of the Rips complex.
            let no_cocycles = kind == RepresentativeKind::Cycles || !want[1..].contains(&true);
            if !no_cocycles || edges.n > bitset_limit() {
                return Err(Error::TooLarge(m));
            }
            pairs.truncate(h0_pairs);
            reps.rollback(h0_reps);
            let c = if use_dense(&edges) {
                collapse::collapse(&edges, &DenseAdj::new(&edges))
            } else {
                collapse::collapse(&edges, &SparseAdj::new(&edges))
            };
            let mst = super::h0(&c, &mut Vec::new());
            higher(&c, &mst, &mut pairs, &mut reps).map_err(Error::TooLarge)?;
        }
    }
    Ok(RipsRepresentatives {
        pairs,
        representatives: reps.finish(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rips::{rips_representatives_from_points, Collapse};

    fn cloud(seed: u64, n: usize, dim: usize) -> Vec<f64> {
        let mut s = seed;
        (0..n * dim)
            .map(|_| {
                s = s
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                (s >> 11) as f64 / (1u64 << 53) as f64
            })
            .collect()
    }

    // Small inputs found by varying the budget, compaction point and
    // seed. Refusals happen in the reduced-column store, the compacted
    // heap, and the compacted change of basis, respectively.
    #[test]
    fn cocycle_budget_contracts() {
        use crate::rips::{
            rips_from_distance_matrix, rips_from_points, rips_representatives_from_distance_matrix,
        };
        for modulus in [2, 5] {
            let opts = RipsOptions {
                threshold: f64::INFINITY,
                max_dim: 1,
                modulus,
                collapse: Collapse::Never,
            };
            let kind = RepresentativeKind::Cocycles;
            for (seed, n, dim, limit) in [(14, 6, 2, 1), (3, 14, 3, 12)] {
                let pts = cloud(seed, n, dim);
                LIMIT_OVERRIDE.set(Some(limit));
                reduce::COMPACT_OVERRIDE.set(Some(1));
                let refused = rips_representatives_from_points(&pts, dim, &opts, kind, &[1]);
                LIMIT_OVERRIDE.set(None);
                reduce::COMPACT_OVERRIDE.set(None);
                assert_eq!(
                    refused.unwrap_err(),
                    Error::TooLarge(too_large(1, "cohomology reduction"))
                );
                let retry = rips_representatives_from_points(&pts, dim, &opts, kind, &[1]).unwrap();
                assert_eq!(retry.pairs, rips_from_points(&pts, dim, &opts).unwrap());
            }
            let opts = RipsOptions {
                threshold: 0.65,
                ..opts
            };
            let m = cloud(4, 7, 7);
            let run = || rips_representatives_from_distance_matrix(&m, 7, &opts, kind, &[1]);
            LIMIT_OVERRIDE.set(Some(1));
            reduce::COMPACT_OVERRIDE.set(Some(1));
            let refused = run();
            LIMIT_OVERRIDE.set(None);
            reduce::COMPACT_OVERRIDE.set(None);
            assert_eq!(
                refused.unwrap_err(),
                Error::TooLarge(too_large(1, "cohomology reduction"))
            );
            assert_eq!(
                run().unwrap().pairs,
                rips_from_distance_matrix(&m, 7, &opts).unwrap()
            );
        }
    }

    #[test]
    fn higher_budget_contracts_for_second_degree_and_cycle_restoration() {
        use crate::{
            complex::Complex,
            rips::{self, graph},
        };
        let sorted = |pairs: Vec<Pair>| {
            let mut ids: Vec<_> = pairs
                .into_iter()
                .filter(|p| p.dim > 0 && p.dim <= 2 && p.death > p.birth)
                .map(|p| (p.dim, p.birth.to_bits(), p.death.to_bits()))
                .collect();
            ids.sort_unstable();
            ids
        };
        for modulus in [2, 5] {
            let opts = RipsOptions {
                modulus,
                max_dim: 2,
                threshold: f64::INFINITY,
                collapse: Collapse::Never,
            };
            let pts = cloud(38, 9, 3);
            let (e, _) = graph::edges_from_points(&pts, 3, opts.threshold);
            let mst = rips::h0(&e, &mut Vec::new());
            let binom = Binom::new(9, 4);
            let run = |limit, max_dim, target: &mut Vec<Pair>| {
                rips::higher(
                    &e,
                    &mst,
                    &binom,
                    &RipsOptions { max_dim, ..opts },
                    limit,
                    target,
                )
            };
            // The same one-entry column budget succeeds in H1, then
            // fails in H2. Retry against the explicit chain complex.
            assert!(run(1, 1, &mut Vec::new()));
            assert!(!run(1, 2, &mut Vec::new()));
            let mut pairs = Vec::new();
            assert!(run(usize::MAX, 2, &mut pairs));
            let mut full = Complex::flag_from_points(&pts, 3, opts.threshold, 3).unwrap();
            let reference = full.persistence(modulus as i32).unwrap().to_pairs();
            assert_eq!(sorted(pairs), sorted(reference));

            let pts = cloud(6, 5, 3);
            let (e, _) = graph::edges_from_points(&pts, 3, opts.threshold);
            let mst = rips::h0(&e, &mut Vec::new());
            let adj = DenseAdj::new(&e);
            let binom = Binom::new(5, 3);
            let job = Job {
                e: &e,
                is_mst: &mst,
                binom: &binom,
                kind: RepresentativeKind::Cycles,
                want: &[false, true],
            };
            let restore = |pairs: &mut Vec<Pair>, target: &mut Builder| {
                if modulus == 2 {
                    higher_with(&adj, &Z2, &job, pairs, target)
                } else {
                    higher_with(&adj, &Zp::new(modulus), &job, pairs, target)
                }
            };
            LIMIT_OVERRIDE.set(Some(1));
            reduce::COMPACT_OVERRIDE.set(Some(1));
            let refused = restore(&mut Vec::new(), &mut Builder::new());
            LIMIT_OVERRIDE.set(None);
            reduce::COMPACT_OVERRIDE.set(None);
            assert_eq!(
                refused,
                Err(too_large(1, "working column of the cycle pass"))
            );
            let mut builder = Builder::new();
            let mut pairs = Vec::new();
            restore(&mut pairs, &mut builder).unwrap();
            let reps = builder.finish();
            assert!(!pairs.is_empty());
            assert_eq!(reps.pair.len(), pairs.len());
            for span in reps.simplex_start.windows(2) {
                let mut boundary = [0i32; 5];
                for j in span[0] as usize..span[1] as usize {
                    boundary[reps.vertices[2 * j] as usize] -= reps.coefficients[j];
                    boundary[reps.vertices[2 * j + 1] as usize] += reps.coefficients[j];
                }
                assert!(boundary.iter().all(|x| x.rem_euclid(modulus as i32) == 0));
            }
        }
    }
    #[test]
    fn cycle_budget_contracts() {
        use crate::rips::{self, graph};
        // The bound can trigger above the pivot, below it during
        // exhaustive reduction, or on retaining a complete column.
        for (seed, n, dim, limit, what) in [
            (2, 5, 2, 1, "working column"),
            (7, 7, 3, 5, "working column"),
            (1, 14, 3, 6, "stored columns"),
        ] {
            let pts = cloud(seed, n, dim);
            let (e, _) = graph::edges_from_points(&pts, dim, f64::INFINITY);
            let adj = DenseAdj::new(&e);
            let mst = rips::h0(&e, &mut Vec::new());
            let (lens_min, cols) = sweep::sweep_edges(&e, &mst);
            let binom = Binom::new(n, 3);
            let ctx = Ctx {
                e: &e,
                adj: &adj,
                binom: &binom,
                lens_min: &lens_min,
            };
            let mut rec = Record::new(true, false, true);
            let mut pairs = Vec::new();
            reduce::reduce(&ctx, &Z2, 1, &cols, 4096, &mut pairs, &mut rec).unwrap();
            assert!(!pairs.is_empty());
            LIMIT_OVERRIDE.set(Some(limit));
            reduce::COMPACT_OVERRIDE.set(Some(limit));
            let refused = cycles(&ctx, &Z2, 1, &mut rec.deaths, &mut Builder::new());
            LIMIT_OVERRIDE.set(None);
            reduce::COMPACT_OVERRIDE.set(None);
            assert_eq!(
                refused,
                Err(too_large(1, &format!("{what} of the cycle pass")))
            );
            let mut builder = Builder::new();
            cycles(&ctx, &Z2, 1, &mut rec.deaths, &mut builder).unwrap();
            assert_eq!(builder.finish().pair.len(), pairs.len());
        }
    }

    /// Compacting the working columns at every step changes no output: it
    /// only merges entries that a pop would merge anyway.
    #[test]
    fn compaction_changes_nothing() {
        for case in 0..40u64 {
            let n = 10 + (case % 25) as usize;
            let dim = 1 + (case % 3) as usize;
            let pts = cloud(case, n, dim);
            let opts = RipsOptions {
                threshold: f64::INFINITY,
                max_dim: 1 + (case % 2) as usize,
                modulus: [2, 3, 5][(case % 3) as usize],
                collapse: Collapse::Auto,
            };
            let dims: Vec<usize> = (0..=opts.max_dim).collect();
            for kind in [RepresentativeKind::Cycles, RepresentativeKind::Cocycles] {
                let want = rips_representatives_from_points(&pts, dim, &opts, kind, &dims).unwrap();
                reduce::COMPACT_OVERRIDE.with(|c| c.set(Some(1)));
                let got = rips_representatives_from_points(&pts, dim, &opts, kind, &dims);
                reduce::COMPACT_OVERRIDE.with(|c| c.set(None));
                assert_eq!(got.unwrap(), want, "case {case} {kind:?}");
            }
        }
    }

    /// Cycles of the collapsed filtration (the fallback) on random clouds: the
    /// same pairs, zero boundaries, the birth attained, and per bar value an
    /// invertible pairing with the cocycles of the uncollapsed filtration.
    #[test]
    #[allow(clippy::type_complexity, clippy::needless_range_loop)] // test bookkeeping
    fn collapsed_cycles_represent_the_bars() {
        let mut checked = 0;
        for case in 0..66u64 {
            let n = 8 + (case % 20) as usize;
            let dim = 2 + (case % 2) as usize;
            // Add two unit squares with identical bars. The pairing
            // matrix then has a second row in all three characteristics.
            let pts = if case < 60 {
                cloud(100 + case, n, dim)
            } else {
                [0., 5.]
                    .into_iter()
                    .flat_map(|x| [[x, 0., 0.], [x, 1., 0.], [x + 1., 0., 0.], [x + 1., 1., 0.]])
                    .flat_map(|p| p.into_iter().take(dim))
                    .collect()
            };
            let opts = RipsOptions {
                threshold: if case >= 63 {
                    1.5
                } else if case >= 60 {
                    1.1
                } else if case % 3 == 0 {
                    0.5
                } else {
                    f64::INFINITY
                },
                max_dim: 1 + (case % 2) as usize,
                modulus: [2, 3, 7][(case % 3) as usize],
                collapse: Collapse::Auto,
            };
            let p = i64::from(opts.modulus);
            let dims: Vec<usize> = (1..=opts.max_dim).collect();
            let coc = rips_representatives_from_points(
                &pts,
                dim,
                &opts,
                RepresentativeKind::Cocycles,
                &dims,
            )
            .unwrap();
            FORCE_COLLAPSE.with(|c| c.set(true));
            let cyc = rips_representatives_from_points(
                &pts,
                dim,
                &opts,
                RepresentativeKind::Cycles,
                &dims,
            );
            FORCE_COLLAPSE.with(|c| c.set(false));
            let cyc = cyc.unwrap();
            let mut a = cyc.pairs.clone();
            let mut b = coc.pairs.clone();
            crate::sort_pairs(&mut a);
            crate::sort_pairs(&mut b);
            assert_eq!(a, b, "case {case}");
            let dist = |i: u32, j: u32| -> f64 {
                let (i, j) = (i.min(j) as usize, i.max(j) as usize);
                let mut s = 0.0f64;
                for k in 0..dim {
                    let t = pts[i * dim + k] - pts[j * dim + k];
                    s += t * t;
                }
                s.sqrt()
            };
            let rep = |r: &RipsRepresentatives, i: usize| -> (u32, Vec<(Vec<u32>, i64)>) {
                let reps = &r.representatives;
                let k = r.pairs[reps.pair[i] as usize].dim as usize;
                let (s0, s1, v0) = (
                    reps.simplex_start[i] as usize,
                    reps.simplex_start[i + 1] as usize,
                    reps.vertex_start[i] as usize,
                );
                let simplices = (s0..s1)
                    .map(|x| {
                        let at = v0 + (x - s0) * (k + 1);
                        (
                            reps.vertices[at..at + k + 1].to_vec(),
                            i64::from(reps.coefficients[x]),
                        )
                    })
                    .collect();
                (reps.pair[i], simplices)
            };
            // Group the bars of each kind by value.
            let mut groups: std::collections::HashMap<(u32, u64, u64), (Vec<usize>, Vec<usize>)> =
                Default::default();
            for i in 0..cyc.representatives.pair.len() {
                let q = cyc.pairs[cyc.representatives.pair[i] as usize];
                groups
                    .entry((q.dim, q.birth.to_bits(), q.death.to_bits()))
                    .or_default()
                    .0
                    .push(i);
            }
            for i in 0..coc.representatives.pair.len() {
                let q = coc.pairs[coc.representatives.pair[i] as usize];
                if let Some(g) = groups.get_mut(&(q.dim, q.birth.to_bits(), q.death.to_bits())) {
                    g.1.push(i);
                }
            }
            if case >= 63 {
                assert_eq!(groups.len(), 1);
                assert_eq!(
                    groups[&(1, 1f64.to_bits(), 2f64.sqrt().to_bits())].0.len(),
                    2
                );
            }
            for ((k, b, _), (zs, fs)) in groups {
                assert_eq!(zs.len(), fs.len(), "case {case}");
                let zs: Vec<_> = zs.iter().map(|&i| rep(&cyc, i).1).collect();
                let fs: Vec<_> = fs.iter().map(|&i| rep(&coc, i).1).collect();
                let birth = f64::from_bits(b);
                for z in &zs {
                    // Zero boundary over Z/p; every simplex at most the birth, one at it.
                    let mut bd: std::collections::HashMap<Vec<u32>, i64> = Default::default();
                    let mut top = 0.0f64;
                    for (s, c) in z {
                        for j in 0..s.len() {
                            let mut face = s.clone();
                            face.remove(j);
                            *bd.entry(face).or_insert(0) += if j % 2 == 0 { *c } else { -*c };
                        }
                        let mut d = 0.0f64;
                        for x in 0..s.len() {
                            for y in 0..x {
                                d = d.max(dist(s[x], s[y]));
                            }
                        }
                        assert!(d <= birth, "case {case}");
                        top = top.max(d);
                    }
                    assert!(
                        bd.values().all(|c| c.rem_euclid(p) == 0),
                        "case {case} H{k}"
                    );
                    assert_eq!(top, birth, "case {case} H{k}");
                }
                // Pairing matrix, by Gaussian elimination mod p.
                let mut m: Vec<Vec<i64>> = fs
                    .iter()
                    .map(|f| {
                        let fv: std::collections::HashMap<&Vec<u32>, i64> =
                            f.iter().map(|(s, c)| (s, *c)).collect();
                        zs.iter()
                            .map(|z| {
                                z.iter()
                                    .map(|(s, c)| fv.get(s).map_or(0, |v| v * c))
                                    .sum::<i64>()
                                    .rem_euclid(p)
                            })
                            .collect()
                    })
                    .collect();
                let r = m.len();
                if case >= 60 {
                    assert_eq!(r, 2);
                }
                for col in 0..r {
                    let row = (col..r)
                        .find(|&x| m[x][col] != 0)
                        .expect("singular pairing");
                    m.swap(col, row);
                    let inv = (1..p).find(|&x| x * m[col][col] % p == 1).unwrap();
                    for x in col + 1..r {
                        let factor = m[x][col] * inv % p;
                        for y in col..r {
                            m[x][y] = (m[x][y] - factor * m[col][y]).rem_euclid(p);
                        }
                    }
                }
                checked += r;
            }
        }
        assert!(checked > 100, "{checked}");
    }

    /// Past the memory bound the input is refused with an error (the module
    /// survives), in the cohomology pass and in the cycle pass alike.
    #[test]
    fn memory_bound_refuses() {
        // A noisy circle at the enclosing radius: one long-lived class with
        // long columns.
        let mut pts = Vec::new();
        let raw = cloud(7, 2 * 80, 1);
        for i in 0..80 {
            let t = 2.0 * core::f64::consts::PI * (i as f64) / 80.0 + 0.05 * raw[2 * i];
            let r = 1.0 + 0.1 * (raw[2 * i + 1] - 0.5);
            pts.push(r * t.cos());
            pts.push(r * t.sin());
        }
        let opts = RipsOptions {
            threshold: f64::INFINITY,
            max_dim: 1,
            modulus: 2,
            collapse: Collapse::Auto,
        };
        for kind in [RepresentativeKind::Cycles, RepresentativeKind::Cocycles] {
            assert!(rips_representatives_from_points(&pts, 2, &opts, kind, &[1]).is_ok());
            LIMIT_OVERRIDE.with(|c| c.set(Some(8)));
            reduce::COMPACT_OVERRIDE.with(|c| c.set(Some(4)));
            let r = rips_representatives_from_points(&pts, 2, &opts, kind, &[1]);
            LIMIT_OVERRIDE.with(|c| c.set(None));
            reduce::COMPACT_OVERRIDE.with(|c| c.set(None));
            let error = r.expect_err("the working set exceeds eight entries");
            assert!(
                matches!(&error, Error::TooLarge(m) if m.contains("outgrew")),
                "{kind:?}: {error}"
            );
        }
    }
}

#[cfg(test)]
mod graph_contracts {
    use super::*;
    use crate::rips::{self, rips_representatives_from_points as compute, Collapse};
    #[test]
    fn square_and_isolated_points() {
        let mut pts = vec![0., 0., 0., 1., 1., 0., 1., 1.];
        for i in 1..=40 {
            pts.extend([5. * f64::from(i), 0.]);
        }
        for modulus in [2, 5] {
            let opts = RipsOptions {
                threshold: 1.1,
                max_dim: 2,
                modulus,
                collapse: Collapse::Auto,
            };
            for kind in [RepresentativeKind::Cycles, RepresentativeKind::Cocycles] {
                let reference = compute(&pts, 2, &opts, kind, &[1, 2]).unwrap();
                let holes: Vec<_> = reference
                    .pairs
                    .iter()
                    .filter(|p| p.dim > 0)
                    .map(|p| (p.dim, p.birth, p.death))
                    .collect();
                assert_eq!(holes, [(1, 1., f64::INFINITY)]);
                rips::BITSET_OVERRIDE.with(|c| c.set(Some(0)));
                let sparse = compute(&pts, 2, &opts, kind, &[1, 2]);
                rips::BITSET_OVERRIDE.with(|c| c.set(None));
                assert_eq!(sparse.unwrap(), reference);
                FORCE_COLLAPSE.with(|c| c.set(true));
                let collapsed = compute(&pts, 2, &opts, kind, &[1, 2]);
                FORCE_COLLAPSE.with(|c| c.set(false));
                if kind == RepresentativeKind::Cycles {
                    assert_eq!(collapsed.unwrap(), reference);
                } else {
                    assert_eq!(collapsed.unwrap_err(), Error::TooLarge("forced".into()));
                }
            }
            let large = RipsOptions { max_dim: 9, ..opts };
            // C(60,9) = 14,783,142,660 does not fit the low word.
            let v = vec![0.; 60];
            assert_eq!(
                compute(&v, 1, &large, RepresentativeKind::Cycles, &[1]).unwrap_err(),
                rips::colex_too_large(60, 9)
            );
        }
    }
    #[test]
    fn square_cycle_storage_limits() {
        let pts = [0., 0., 0., 1., 1., 0., 1., 1.];
        let (e, _) = rips::graph::edges_from_points(&pts, 2, f64::INFINITY);
        let adj = DenseAdj::new(&e);
        let mst = rips::h0(&e, &mut Vec::new());
        let (lens_min, cols) = sweep::sweep_edges(&e, &mst);
        let binom = Binom::new(4, 3);
        let ctx = Ctx {
            adj: &adj,
            e: &e,
            binom: &binom,
            lens_min: &lens_min,
        };
        let mut rec = Record::new(true, false, true);
        let mut pairs = Vec::new();
        reduce::reduce(&ctx, &Z2, 1, &cols, 100, &mut pairs, &mut rec).unwrap();
        assert_eq!(pairs.len(), 1);
        assert_eq!((pairs[0].birth, pairs[0].death), (1., 2f64.sqrt()));
        for (limit, what) in [
            (1, "working column"),
            (2, "working column"),
            (3, "working column"),
        ] {
            LIMIT_OVERRIDE.with(|c| c.set(Some(limit)));
            reduce::COMPACT_OVERRIDE.with(|c| c.set(Some(1)));
            let result = cycles(&ctx, &Z2, 1, &mut rec.deaths, &mut Builder::new());
            reduce::COMPACT_OVERRIDE.with(|c| c.set(None));
            LIMIT_OVERRIDE.with(|c| c.set(None));
            assert_eq!(
                result,
                Err(too_large(1, &format!("{what} of the cycle pass")))
            );
        }
    }
}
