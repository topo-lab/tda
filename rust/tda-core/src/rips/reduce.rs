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

pub(crate) struct Ctx<'a, A: Adj> {
    pub adj: &'a A,
    pub e: &'a Edges,
    pub binom: &'a Binom,
    /// Smallest lens vertex per edge rank (`NONE` if the lens is empty):
    /// the apparent cofacet of an edge is `edge ∪ {lens_min}`.
    pub lens_min: &'a [u32],
}

impl<A: Adj> Ctx<'_, A> {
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

    #[inline]
    fn diam(&self, k: u64) -> f64 {
        self.e.d[rank_of(k) as usize]
    }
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
) -> Option<PivotMap> {
    let dim = d as u32;
    let mut pivots = PivotMap::with_capacity(columns.len());
    // Reduction matrix V, one slot per pivot: the simplices whose
    // coboundaries sum to the reduced column, and the pivot coefficient.
    let mut v_off: Vec<u32> = vec![0];
    let mut v_store: Vec<Entry<F::E>> = Vec::new();
    let mut piv_coef: Vec<F::E> = Vec::new();

    let mut heap: RadixHeap<F::E> = RadixHeap::new();
    let mut cof: Vec<Entry<F::E>> = Vec::new();
    let mut vcol: Vec<Entry<F::E>> = Vec::new();

    for &sigma in columns {
        let birth = ctx.diam(sigma);
        cof.clear();
        ctx.coboundary(sigma, d, |k, neg| {
            cof.push(Entry {
                key: k,
                c: f.sign(neg),
            })
        });
        let Some(&first) = cof.iter().min_by_key(|e| e.key) else {
            out.push(Pair {
                dim,
                birth,
                death: f64::INFINITY,
            });
            continue;
        };
        // Emergent pair: the unreduced pivot is free.
        if !pivots.contains(first.key) && ctx.apparent_facet(first.key, d + 1).is_none() {
            let slot = piv_coef.len() as u32;
            pivots.insert(first.key, slot);
            v_store.push(Entry {
                key: sigma,
                c: f.one(),
            });
            v_off.push(v_store.len() as u32);
            piv_coef.push(first.c);
            let death = ctx.diam(first.key);
            if death > birth {
                out.push(Pair { dim, birth, death });
            }
            continue;
        }
        heap.clear();
        for &e in &cof {
            heap.push(e);
        }
        vcol.clear();
        vcol.push(Entry {
            key: sigma,
            c: f.one(),
        });
        let mut piv = heap.pop_pivot(f);
        loop {
            if heap.len() > heap_limit {
                return None;
            }
            let Some(p) = piv else {
                out.push(Pair {
                    dim,
                    birth,
                    death: f64::INFINITY,
                });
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
                    vcol.push(Entry { key: ve.key, c });
                    // Entries at or below p cancel in total: skip them.
                    ctx.coboundary(ve.key, d, |k, neg| {
                        if k > p.key {
                            heap.push(Entry {
                                key: k,
                                c: f.mul(c, f.sign(neg)),
                            });
                        }
                    });
                }
                piv = heap.pop_pivot(f);
            } else if let Some((facet, neg)) = ctx.apparent_facet(p.key, d + 1) {
                let factor = f.neg(f.mul(p.c, f.inv(f.sign(neg))));
                vcol.push(Entry {
                    key: facet,
                    c: factor,
                });
                ctx.coboundary(facet, d, |k, neg| {
                    if k > p.key {
                        heap.push(Entry {
                            key: k,
                            c: f.mul(factor, f.sign(neg)),
                        });
                    }
                });
                piv = heap.pop_pivot(f);
            } else {
                let slot = piv_coef.len() as u32;
                pivots.insert(p.key, slot);
                consolidate(f, &mut vcol);
                v_store.extend_from_slice(&vcol);
                v_off.push(v_store.len() as u32);
                piv_coef.push(p.c);
                let death = ctx.diam(p.key);
                if death > birth {
                    out.push(Pair { dim, birth, death });
                }
                break;
            }
        }
    }
    Some(pivots)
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

#[allow(dead_code)]
const _: u32 = NONE;
