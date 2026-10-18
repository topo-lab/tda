//! Edge collapse of a flag filtration (Boissonnat–Pritam, SoCG 2020;
//! Glisse–Pritam, "Swap, Shift and Trim to Edge Collapse a Filtration",
//! SoCG 2022), written from the papers.
//!
//! An edge `e = {u, v}` of a graph `G` is *dominated* by a vertex `w` if
//! every common neighbour of `u` and `v` other than `w` is a neighbour of
//! `w` (and `w` itself is a common neighbour). Then the flag complex of `G`
//! collapses onto that of `G - e`, so the inclusion is a homotopy
//! equivalence.
//!
//! Time is the edge rank. Edges are processed from the last to the first.
//! When edge `k` is processed, the edges `j < k` sit at their own times and
//! the edges `j > k` at their already-decided times `T(j)` (or are gone).
//! Edge `k` is moved to the first time `t >= k` at which it is not dominated
//! in the graph at time `t`, or removed if it stays dominated. On `[k, t)`
//! the graph with `e` deflates onto the graph without it, so every inclusion
//! of the new filtration into the old one is a homotopy equivalence; the
//! persistence modules are isomorphic and the diagram (in rank-time, hence
//! in values) is unchanged. Domination can only start failing when a new
//! common neighbour appears, so only those times are examined.

use super::adj::{Adj, NONE};
use super::graph::Edges;
use super::sweep::Bits;

/// Collapses the filtration; returns the surviving edges at their new
/// values, sorted by (new time, old rank).
pub(crate) fn collapse<A: Adj>(e: &Edges, adj: &A) -> Result<Edges, crate::Error> {
    Ok({
        let m = e.len();
        let mut fin = crate::memory::filled(m, NONE)?;
        // `now`: edges of rank < k (the graph at time k). `kept`: edges of rank
        // < k plus the processed edges that survive (at any later time).
        let mut now = Bits::try_new(e.n)?;
        for r in 0..m {
            now.add_edge(e.u[r], e.v[r]);
        }
        let mut kept = Bits::try_new(e.n)?;
        for r in 0..m {
            kept.add_edge(e.u[r], e.v[r]);
        }
        let w = e.n.div_ceil(64);
        let mut lens = crate::memory::filled(w, 0u64)?;
        let mut later = crate::memory::filled(w, 0u64)?;
        let mut cand = crate::memory::filled(w, 0u64)?;
        let mut events: Vec<(u32, u32)> = Vec::new();
        let mut cbits = crate::memory::filled(w, 0u64)?;
        for k in (0..m).rev() {
            let (u, v) = (e.u[k], e.v[k]);
            now.remove_edge(u, v);
            let k32 = k as u32;
            // Time-k lens: common neighbours through edges of rank < k. Later
            // arrivals: common neighbours in the kept graph outside the lens.
            let mut any = 0u64;
            let mut any_later = 0u64;
            {
                let (ru, rv) = (now.row(u), now.row(v));
                let (ku, kv) = (kept.row(u), kept.row(v));
                for i in 0..w {
                    lens[i] = ru[i] & rv[i];
                    later[i] = ku[i] & kv[i] & !lens[i];
                    any |= lens[i];
                    any_later |= later[i];
                }
            }
            // Dominated at time k? A dominator is a vertex of L adjacent (rank
            // < k) to every other vertex of L. Test the first remaining
            // candidate c; if some y in L misses it, every dominator must be y
            // or adjacent to y, so the candidates shrink to N[y] (and lose c).
            // Each step is O(n / 64) and either succeeds or shrinks the set.
            let dom = if any != 0 {
                find_dominator(&now, &lens, &mut cand)
            } else {
                None
            };
            let Some(mut dom) = dom else {
                fin[k] = k32;
                continue;
            };
            if any_later == 0 {
                // Dominated now and no common neighbour ever arrives: trimmed.
                kept.remove_edge(u, v);
                continue;
            }
            let time = |r: u32| {
                if r == NONE {
                    NONE
                } else if r < k32 {
                    r
                } else {
                    fin[r as usize]
                }
            };
            events.clear();
            for (i, &word) in later.iter().enumerate() {
                let mut z = word;
                while z != 0 {
                    let x = (i * 64) as u32 + z.trailing_zeros();
                    z &= z - 1;
                    let c = time(adj.rank(u, x)).max(time(adj.rank(v, x)));
                    crate::memory::push(&mut events, (c, x))?;
                }
            }
            events.sort_unstable();
            // C, the common neighbours present so far, as a bitset.
            cbits.copy_from_slice(&lens);
            let mut t_end = NONE;
            let mut i = 0;
            while i < events.len() {
                let t = events[i].0;
                let start = i;
                while i < events.len() && events[i].0 == t {
                    let x = events[i].1;
                    cbits[x as usize >> 6] |= 1u64 << (x & 63);
                    i += 1;
                }
                // Adjacent at time t through an edge of rank >= k (decided).
                let late = |a: u32, b: u32| {
                    let r = adj.rank(a, b);
                    r != NONE && fin[r as usize] <= t
                };
                let at = |a: u32, b: u32| {
                    let row = now.row(a);
                    row[b as usize >> 6] >> (b & 63) & 1 == 1 || late(a, b)
                };
                // The current dominator survives if it sees the newcomers.
                if events[start..i]
                    .iter()
                    .all(|&(_, x)| x == dom || at(dom, x))
                {
                    continue;
                }
                // Otherwise look for a new one by witnesses, as in
                // `find_dominator`: if y in C misses candidate c, every
                // dominator is y or adjacent to y. Adjacency through edges of
                // rank < k is a bitset operation; only the rest needs lookups.
                cand.copy_from_slice(&cbits);
                let mut found = None;
                while let Some(ci) = cand.iter().position(|&z| z != 0) {
                    let c = (ci * 64) as u32 + cand[ci].trailing_zeros();
                    let crow = now.row(c);
                    let mut witness = None;
                    'scan: for j in 0..w {
                        let mut miss = cbits[j] & !crow[j];
                        if j == ci {
                            miss &= !(1u64 << (c & 63));
                        }
                        while miss != 0 {
                            let y = (j * 64) as u32 + miss.trailing_zeros();
                            miss &= miss - 1;
                            if !late(c, y) {
                                witness = Some(y);
                                break 'scan;
                            }
                        }
                    }
                    let Some(y) = witness else {
                        found = Some(c);
                        break;
                    };
                    cand[ci] &= !(1u64 << (c & 63));
                    let yrow = now.row(y);
                    for j in 0..w {
                        let ybit = if j == y as usize >> 6 {
                            1u64 << (y & 63)
                        } else {
                            0
                        };
                        let mut rest = cand[j] & !yrow[j] & !ybit;
                        while rest != 0 {
                            let x = (j * 64) as u32 + rest.trailing_zeros();
                            rest &= rest - 1;
                            if !late(x, y) {
                                cand[j] &= !(1u64 << (x & 63));
                            }
                        }
                    }
                }
                match found {
                    Some(c) => dom = c,
                    None => {
                        t_end = t;
                        break;
                    }
                }
            }
            fin[k] = t_end;
            if t_end == NONE {
                kept.remove_edge(u, v);
            }
        }
        // Survivors, ordered by (new time, old rank).
        let mut keep: Vec<(u32, u32)> = crate::memory::collect(
            (0..m as u32)
                .filter(|&k| fin[k as usize] != NONE)
                .map(|k| (fin[k as usize], k)),
            m,
        )?;
        keep.sort_unstable();
        let mut out = Edges {
            n: e.n,
            u: crate::memory::capacity(keep.len())?,
            v: crate::memory::capacity(keep.len())?,
            d: crate::memory::capacity(keep.len())?,
        };
        for (t, k) in keep {
            out.u.push(e.u[k as usize]);
            out.v.push(e.v[k as usize]);
            out.d.push(e.d[t as usize]);
        }
        out
    })
}

/// A vertex of `l` adjacent (in `g`) to every other vertex of `l`, if any.
/// `cand` is scratch of the same length as `l`.
fn find_dominator(g: &Bits, l: &[u64], cand: &mut [u64]) -> Option<u32> {
    cand.copy_from_slice(l);
    loop {
        let i = cand.iter().position(|&c| c != 0)?;
        let c = (i * 64) as u32 + cand[i].trailing_zeros();
        let row = g.row(c);
        let (ci, cb) = (c as usize >> 6, 1u64 << (c & 63));
        // A vertex of L that c misses, if any.
        let mut witness = None;
        for j in 0..l.len() {
            let mut miss = l[j] & !row[j];
            if j == ci {
                miss &= !cb;
            }
            if miss != 0 {
                witness = Some((j * 64) as u32 + miss.trailing_zeros());
                break;
            }
        }
        let Some(y) = witness else {
            return Some(c);
        };
        cand[ci] &= !cb;
        let yrow = g.row(y);
        let (yi, yb) = (y as usize >> 6, 1u64 << (y & 63));
        for j in 0..l.len() {
            let keep = if j == yi { yrow[j] | yb } else { yrow[j] };
            cand[j] &= keep;
        }
    }
}
