//! Persistent cohomology with clearing over implicit coboundaries.
//!
//! Columns are the `d`-simplices left by the sweep (not cleared, not
//! apparent), processed in decreasing filtration order. The pivot of a
//! coboundary column is its *earliest* cofacet (smallest key). Reduced
//! columns are stored as the list of simplices whose coboundaries sum to
//! them (the reduction matrix `V`), and re-enumerated when added again.
//! Apparent pairs are never stored: when a pivot `τ` is the apparent cofacet
//! of a facet `σ'`, the column of `σ'` is just `δσ'`.

use super::adj::{Adj, MAX_VERTS, NONE};
use super::graph::Edges;
use super::simplex::{key, rank_of, Binom};
use crate::field::Field;
use crate::heap::{Entry, RadixHeap};
use crate::pivots::PivotMap;
use crate::Pair;

/// What a reduction keeps besides the pairs, for the representatives of
/// `reps.rs`: the reduction column of every reported pair (the cocycles) and
/// the death simplex of every pair (the columns of the cycle pass). The
/// plain diagram passes `Record::new(false, false, false)`: one test per
/// pair.
pub(crate) struct Record<E> {
    /// Compact the working column and the reduction column once they grow
    /// past an eighth of the heap limit, and give up (return `None`) when a
    /// compacted one still holds more than half the limit or the stored
    /// columns more than twice it: the representative path has no collapse
    /// to fall back on, so it bounds its memory instead of running out.
    pub compact: bool,
    /// Keep the reduction column of every reported pair.
    pub cocycles: bool,
    /// Keep `(τ, σ, pair)` of every pair with a death simplex.
    pub cycles: bool,
    /// (position of the pair in `out`, start in `store`) per kept column.
    pub items: Vec<(u32, u32)>,
    pub store: Vec<Entry<E>>,
    /// (τ, σ, position in `out` or `NONE` for a zero-length pair).
    pub deaths: Vec<(u64, u64, u32)>,
}

impl<E: Copy> Record<E> {
    pub fn new(compact: bool, cocycles: bool, cycles: bool) -> Self {
        Record {
            compact,
            cocycles,
            cycles,
            items: Vec::new(),
            store: Vec::new(),
            deaths: Vec::new(),
        }
    }

    #[inline(always)]
    fn any(&self) -> bool {
        self.cocycles || self.cycles
    }

    /// The column `sigma` reduced: paired with the pivot `tau` (`None`: an
    /// essential class); `pushed` is the position of its pair in `out`
    /// (`None`: a zero-length pair, not reported); `v` is the reduction
    /// column, consolidated: `sigma` plus the later simplices whose
    /// coboundaries were added, i.e. the cocycle.
    fn pair(
        &mut self,
        sigma: u64,
        tau: Option<u64>,
        pushed: Option<usize>,
        v: &[Entry<E>],
    ) -> Result<(), crate::Error> {
        if self.cocycles {
            if let Some(i) = pushed {
                crate::memory::push(&mut self.items, (i as u32, self.store.len() as u32))?;
                crate::memory::extend(&mut self.store, v)?;
            }
        }
        if self.cycles {
            if let Some(t) = tau {
                self.deaths
                    .push((t, sigma, pushed.map_or(NONE, |i| i as u32)));
            }
        }

        Ok(())
    }
}

pub(crate) struct Ctx<'a, A: Adj> {
    pub adj: &'a A,
    pub e: &'a Edges,
    pub binom: &'a Binom,
    /// Smallest lens vertex per edge rank (`NONE` if the lens is empty):
    /// the apparent cofacet of an edge is `edge ∪ {lens_min}`.
    pub lens_min: &'a [u32],
}

impl<A: Adj> Ctx<'_, A> {
    fn try_coboundary(
        &self,
        k: u64,
        d: usize,
        mut emit: impl FnMut(u64, bool) -> Result<(), crate::Error>,
    ) -> Result<(), crate::Error> {
        let mut failure = None;
        self.coboundary(k, d, |key, neg| {
            if failure.is_none() {
                failure = emit(key, neg).err();
            }
        });
        if let Some(e) = failure {
            Err(e)
        } else {
            Ok(())
        }
    }

    /// Sorted vertices of the `d`-simplex `k`; returns `d + 1`.
    #[inline]
    pub fn verts(&self, k: u64, d: usize, out: &mut [u32; MAX_VERTS]) -> usize {
        let r = rank_of(k) as usize;
        let (a, b) = (self.e.u[r], self.e.v[r]);
        let mut s = [0u32; MAX_VERTS];
        self.binom
            .decode(k & 0xFFFF_FFFF, d - 1, self.e.n, &mut s[..d - 1]);
        // Merge {b < a} into the sorted S.
        let (mut i, mut o) = (0usize, 0usize);
        for x in [b, a] {
            while i < d - 1 && s[i] < x {
                out[o] = s[i];
                o += 1;
                i += 1;
            }
            out[o] = x;
            o += 1;
        }
        while i < d - 1 {
            out[o] = s[i];
            o += 1;
            i += 1;
        }
        d + 1
    }

    /// Calls `emit(cofacet key, sign is negative)` for every cofacet of the
    /// `d`-simplex `k`. The sign is that of `k` in the boundary of the
    /// cofacet: `(-1)^#{v in k : v < x}` for the added vertex `x`.
    #[inline]
    pub fn coboundary<G: FnMut(u64, bool)>(&self, k: u64, d: usize, mut emit: G) {
        let r = rank_of(k);
        if d == 1 {
            let (a, b) = (self.e.u[r as usize], self.e.v[r as usize]);
            // b < a; ranks reported as (rank(b, x), rank(a, x)).
            self.adj.for_common2(b, a, |x, rb, ra| {
                let below = (x > b) as u32 + (x > a) as u32;
                let kk = if rb.max(ra) < r {
                    key(r, u64::from(x))
                } else if ra > rb {
                    // New max edge {a, x}; the remaining vertex is b.
                    key(ra, u64::from(b))
                } else {
                    key(rb, u64::from(a))
                };
                emit(kk, below & 1 == 1);
                true
            });
            return;
        }
        let mut v = [0u32; MAX_VERTS];
        let nv = self.verts(k, d, &mut v);
        let (a, b) = (self.e.u[r as usize], self.e.v[r as usize]);
        // S: the vertices off the max edge.
        let mut s = [0u32; MAX_VERTS];
        let mut ns = 0;
        for &x in &v[..nv] {
            if x != a && x != b {
                s[ns] = x;
                ns += 1;
            }
        }
        // colex(v \ {v_i}) for a new max edge {v_i, x}.
        let mut rem = [0u64; MAX_VERTS];
        for (i, slot) in rem.iter_mut().enumerate().take(nv) {
            let mut c = 0u64;
            for (j, &x) in v[..nv].iter().enumerate() {
                if j < i {
                    c += self.binom.c(x, j + 1);
                } else if j > i {
                    c += self.binom.c(x, j);
                }
            }
            *slot = c;
        }
        // colex(S ∪ {x}) = ins[pos] + C(x, pos + 1), pos = #{s < x}.
        let mut ins = [0u64; MAX_VERTS];
        for (pos, slot) in ins.iter_mut().enumerate().take(ns + 1) {
            let mut c = 0u64;
            for (i, &x) in s[..ns].iter().enumerate() {
                c += self.binom.c(x, if i < pos { i + 1 } else { i + 2 });
            }
            *slot = c;
        }
        let (mut below, mut pos) = (0usize, 0usize);
        self.adj.for_common(&v[..nv], |x, ranks| {
            while below < nv && v[below] < x {
                below += 1;
            }
            while pos < ns && s[pos] < x {
                pos += 1;
            }
            let (mut rho, mut arg) = (ranks[0], 0usize);
            for (i, &q) in ranks.iter().enumerate().skip(1) {
                if q > rho {
                    rho = q;
                    arg = i;
                }
            }
            let kk = if rho < r {
                key(r, ins[pos] + self.binom.c(x, pos + 1))
            } else {
                key(rho, rem[arg])
            };
            emit(kk, below & 1 == 1);
            true
        });
    }

    /// If the `k`-simplex `t` (`k >= 2`) is the apparent cofacet of its
    /// latest facet `σ'`, returns `σ'` and whether `σ'` has sign `-1` in the
    /// boundary of `t`.
    #[inline]
    pub fn apparent_facet(&self, t: u64, k: usize) -> Option<(u64, bool)> {
        let r = rank_of(t);
        let (a, b) = (self.e.u[r as usize], self.e.v[r as usize]);
        if k == 2 {
            let w = t as u32;
            if self.lens_min[r as usize] != w {
                return None;
            }
            let below = (w > a) as u32 + (w > b) as u32;
            return Some((key(r, 0), below & 1 == 1));
        }
        let mut s = [0u32; MAX_VERTS];
        self.binom
            .decode(t & 0xFFFF_FFFF, k - 1, self.e.n, &mut s[..k - 1]);
        let s1 = s[0];
        // Vertices of σ' = t \ {s1}, sorted.
        let mut fv = [0u32; MAX_VERTS];
        let mut nf = 0;
        let mut inserted = [false; 2];
        let ab = [b, a];
        for &x in &s[1..k - 1] {
            for (j, &y) in ab.iter().enumerate() {
                if !inserted[j] && y < x {
                    fv[nf] = y;
                    nf += 1;
                    inserted[j] = true;
                }
            }
            fv[nf] = x;
            nf += 1;
        }
        for (j, &y) in ab.iter().enumerate() {
            if !inserted[j] {
                fv[nf] = y;
                nf += 1;
            }
        }
        // Is there a vertex x < s1 joined to all of σ' below rank r?
        let mut found = false;
        self.adj.for_common(&fv[..nf], |x, ranks| {
            if x >= s1 {
                return false;
            }
            if ranks.iter().all(|&q| q < r) {
                found = true;
                return false;
            }
            true
        });
        if found {
            return None;
        }
        let below = fv[..nf].iter().filter(|&&y| y < s1).count();
        Some((key(r, self.binom.colex(&s[1..k - 1])), below & 1 == 1))
    }

    /// Calls `emit(facet key, sign is negative)` for every facet of the
    /// `k`-simplex `t` (`k >= 2`): `t` without its `i`-th vertex (ascending),
    /// with sign `(-1)^i`. A facet's key is that of its own max edge.
    #[inline]
    #[allow(clippy::needless_range_loop)] // a symmetric table filled by index pairs
    pub fn boundary<G: FnMut(u64, bool)>(&self, t: u64, k: usize, mut emit: G) {
        debug_assert!(k >= 2);
        let mut v = [0u32; MAX_VERTS];
        let nv = self.verts(t, k, &mut v);
        if k == 2 {
            let (a, b, c) = (v[0], v[1], v[2]);
            emit(key(self.adj.rank(b, c), 0), false);
            emit(key(self.adj.rank(a, c), 0), true);
            emit(key(self.adj.rank(a, b), 0), false);
            return;
        }
        let mut rk = [[0u32; MAX_VERTS]; MAX_VERTS];
        for a in 0..nv {
            for b in a + 1..nv {
                let r = self.adj.rank(v[a], v[b]);
                rk[a][b] = r;
                rk[b][a] = r;
            }
        }
        let mut s = [0u32; MAX_VERTS];
        for i in 0..nv {
            // The facet's max edge: the largest rank among its pairs.
            let (mut best, mut ba, mut bb) = (0u32, usize::MAX, usize::MAX);
            for a in 0..nv {
                if a == i {
                    continue;
                }
                for b in a + 1..nv {
                    if b != i && (ba == usize::MAX || rk[a][b] > best) {
                        best = rk[a][b];
                        ba = a;
                        bb = b;
                    }
                }
            }
            let mut ns = 0;
            for (a, &x) in v[..nv].iter().enumerate() {
                if a != i && a != ba && a != bb {
                    s[ns] = x;
                    ns += 1;
                }
            }
            emit(key(best, self.binom.colex(&s[..ns])), i % 2 == 1);
        }
    }

    /// If the `d`-simplex `s` (`d >= 1`) is the facet of a zero-persistence
    /// apparent pair, returns the cofacet and whether `s` has sign `-1` in its
    /// boundary. That cofacet is `s ∪ {x}` for the smallest `x` joined to all
    /// of `s` below the rank of its max edge, provided `x` is below the
    /// smallest vertex off that edge (see `sweep.rs`).
    #[inline]
    pub fn apparent_cofacet(&self, s: u64, d: usize) -> Option<(u64, bool)> {
        let r = rank_of(s);
        let (a, b) = (self.e.u[r as usize], self.e.v[r as usize]);
        if d == 1 {
            let x = self.lens_min[r as usize];
            if x == NONE {
                return None;
            }
            let below = (x > a) as u32 + (x > b) as u32;
            return Some((key(r, u64::from(x)), below & 1 == 1));
        }
        let mut v = [0u32; MAX_VERTS];
        let nv = self.verts(s, d, &mut v);
        let mut rest = [0u32; MAX_VERTS];
        let mut nr = 0;
        for &x in &v[..nv] {
            if x != a && x != b {
                rest[nr] = x;
                nr += 1;
            }
        }
        let s1 = rest[0];
        let mut found = None;
        self.adj.for_common(&v[..nv], |x, ranks| {
            if x >= s1 {
                return false;
            }
            if ranks.iter().all(|&q| q < r) {
                found = Some(x);
                return false;
            }
            true
        });
        let x = found?;
        // S ∪ {x} with x below all of S.
        let mut t = [0u32; MAX_VERTS];
        t[0] = x;
        t[1..=nr].copy_from_slice(&rest[..nr]);
        let below = v[..nv].iter().filter(|&&y| y < x).count();
        Some((key(r, self.binom.colex(&t[..=nr])), below & 1 == 1))
    }

    #[inline]
    fn diam(&self, k: u64) -> f64 {
        self.e.d[rank_of(k) as usize]
    }
}

#[cfg(test)]
thread_local! {
    pub(crate) static COMPACT_OVERRIDE: core::cell::Cell<Option<usize>> = const { core::cell::Cell::new(None) };
}

/// Size at which a working column starts being compacted
/// (`Record::compact`): an eighth of the limit, so that columns which fit
/// comfortably never pay for sorting (compaction is a memory bound, not a
/// speedup: on the 1,000-point torus it cost a fifth of the time).
#[inline]
pub(crate) fn compact_from(limit: usize) -> usize {
    #[cfg(test)]
    if let Some(v) = COMPACT_OVERRIDE.with(|c| c.get()) {
        return v;
    }
    (limit / 8).max(1 << 16)
}

/// Reduces the coboundary columns of dimension `d`, appending the finite
/// and essential pairs of `H_d` to `out`. Returns the non-apparent pivots
/// (the `(d+1)`-simplices to clear in the next dimension), or `None` if a
/// working column outgrew `heap_limit` entries (the caller then collapses
/// the filtration and starts again).
pub(crate) fn reduce<A: Adj, F: Field>(
    ctx: &Ctx<'_, A>,
    f: &F,
    d: usize,
    columns: &[u64],
    heap_limit: usize,
    out: &mut Vec<Pair>,
    rec: &mut Record<F::E>,
) -> Result<Option<PivotMap>, crate::Error> {
    Ok({
        let dim = d as u32;
        let mut pivots = PivotMap::try_with_capacity(columns.len())?;
        // Reduction matrix V, one slot per pivot: the simplices whose
        // coboundaries sum to the reduced column, and the pivot coefficient.
        let mut v_off: Vec<u32> = crate::memory::filled(1, 0)?;
        let mut v_store: Vec<Entry<F::E>> = Vec::new();
        let mut piv_coef: Vec<F::E> = Vec::new();

        let mut heap: RadixHeap<F::E> = RadixHeap::new();
        let mut scratch: Vec<Entry<F::E>> = Vec::new();
        let mut cof: Vec<Entry<F::E>> = Vec::new();
        let mut vcol: Vec<Entry<F::E>> = Vec::new();

        for &sigma in columns {
            let birth = ctx.diam(sigma);
            cof.clear();
            ctx.try_coboundary(sigma, d, |k, neg| {
                crate::memory::push(
                    &mut cof,
                    Entry {
                        key: k,
                        c: f.sign(neg),
                    },
                )
            })?;
            let Some(&first) = cof.iter().min_by_key(|e| e.key) else {
                if rec.any() {
                    let v = [Entry {
                        key: sigma,
                        c: f.one(),
                    }];
                    rec.pair(sigma, None, Some(out.len()), &v)?;
                }
                crate::memory::push(
                    out,
                    Pair {
                        dim,
                        birth,
                        death: f64::INFINITY,
                    },
                )?;
                continue;
            };
            // Emergent pair: the unreduced pivot is free.
            if !pivots.contains(first.key) && ctx.apparent_facet(first.key, d + 1).is_none() {
                let slot = piv_coef.len() as u32;
                pivots.try_insert(first.key, slot)?;
                crate::memory::push(
                    &mut v_store,
                    Entry {
                        key: sigma,
                        c: f.one(),
                    },
                )?;
                crate::memory::push(&mut v_off, v_store.len() as u32)?;
                crate::memory::push(&mut piv_coef, first.c)?;
                let death = ctx.diam(first.key);
                if rec.any() {
                    let pushed = (death > birth).then_some(out.len());
                    rec.pair(
                        sigma,
                        Some(first.key),
                        pushed,
                        &v_store[v_store.len() - 1..],
                    )?;
                }
                if death > birth {
                    crate::memory::push(out, Pair { dim, birth, death })?;
                }
                continue;
            }
            heap.clear();
            for &e in &cof {
                heap.try_push(e)?;
            }
            vcol.clear();
            crate::memory::push(
                &mut vcol,
                Entry {
                    key: sigma,
                    c: f.one(),
                },
            )?;
            let start = compact_from(heap_limit);
            let (mut heap_at, mut vcol_at) = (start, start);
            let mut piv = heap.try_pop_pivot(f)?;
            loop {
                if heap.len() > heap_limit {
                    return Ok(None);
                }
                let Some(p) = piv else {
                    if rec.any() {
                        consolidate(f, &mut vcol);
                        rec.pair(sigma, None, Some(out.len()), &vcol)?;
                    }
                    crate::memory::push(
                        out,
                        Pair {
                            dim,
                            birth,
                            death: f64::INFINITY,
                        },
                    )?;
                    break;
                };
                if let Some(slot) = pivots.get(p.key) {
                    // Add the stored column with pivot p, scaled to cancel p.
                    let factor = f.neg(f.mul(p.c, f.inv(piv_coef[slot as usize])));
                    let (s, t) = (
                        v_off[slot as usize] as usize,
                        v_off[slot as usize + 1] as usize,
                    );
                    for &ve in &v_store[s..t] {
                        let c = f.mul(factor, ve.c);
                        crate::memory::push(&mut vcol, Entry { key: ve.key, c })?;
                        // Entries at or below p cancel in total: skip them.
                        ctx.try_coboundary(ve.key, d, |k, neg| {
                            if k > p.key {
                                heap.try_push(Entry {
                                    key: k,
                                    c: f.mul(c, f.sign(neg)),
                                })?;
                            }
                            Ok(())
                        })?;
                        // Past half the limit after compacting, give up: the
                        // next compaction would come too soon to pay off.
                        if rec.compact && heap.len() > heap_at.min(heap_limit) {
                            heap.try_compact(f, &mut scratch)?;
                            heap_at = start.max(2 * heap.len());
                            if heap.len() > heap_limit / 2 {
                                return Ok(None);
                            }
                        }
                    }
                    if rec.compact && vcol.len() > vcol_at.min(heap_limit) {
                        consolidate(f, &mut vcol);
                        vcol_at = start.max(2 * vcol.len());
                        if vcol.len() > heap_limit / 2 {
                            return Ok(None);
                        }
                    }
                    piv = heap.try_pop_pivot(f)?;
                } else if let Some((facet, neg)) = ctx.apparent_facet(p.key, d + 1) {
                    let factor = f.neg(f.mul(p.c, f.inv(f.sign(neg))));
                    crate::memory::push(
                        &mut vcol,
                        Entry {
                            key: facet,
                            c: factor,
                        },
                    )?;
                    ctx.try_coboundary(facet, d, |k, neg| {
                        if k > p.key {
                            heap.try_push(Entry {
                                key: k,
                                c: f.mul(factor, f.sign(neg)),
                            })?;
                        }
                        Ok(())
                    })?;
                    piv = heap.try_pop_pivot(f)?;
                } else {
                    let slot = piv_coef.len() as u32;
                    pivots.try_insert(p.key, slot)?;
                    consolidate(f, &mut vcol);
                    crate::memory::extend(&mut v_store, &vcol)?;
                    if rec.compact && v_store.len() > 2 * heap_limit {
                        return Ok(None);
                    }
                    crate::memory::push(&mut v_off, v_store.len() as u32)?;
                    crate::memory::push(&mut piv_coef, p.c)?;
                    let death = ctx.diam(p.key);
                    if rec.any() {
                        let pushed = (death > birth).then_some(out.len());
                        rec.pair(sigma, Some(p.key), pushed, &vcol)?;
                    }
                    if death > birth {
                        crate::memory::push(out, Pair { dim, birth, death })?;
                    }
                    break;
                }
            }
        }
        Some(pivots)
    })
}

/// Sorts a V column by key and sums duplicate keys, dropping zeros.
fn consolidate<F: Field>(f: &F, v: &mut Vec<Entry<F::E>>) {
    v.sort_unstable_by_key(|e| e.key);
    let mut w = 0usize;
    let mut i = 0usize;
    while i < v.len() {
        let k = v[i].key;
        let mut c = v[i].c;
        let mut count = 1usize;
        let mut j = i + 1;
        while j < v.len() && v[j].key == k {
            c = f.add(c, v[j].c);
            count += 1;
            j += 1;
        }
        let keep = if F::IS_Z2 {
            count % 2 == 1
        } else {
            !f.is_zero(c)
        };
        if keep {
            v[w] = Entry { key: k, c };
            w += 1;
        }
        i = j;
    }
    v.truncate(w);
}
