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
pub(crate) fn collapse<A: Adj>(e: &Edges, adj: &A) -> Edges {
    let m = e.len();
    let mut fin = vec![NONE; m];
    // `now`: edges of rank < k (the graph at time k). `kept`: edges of rank
    // < k plus the processed edges that survive (at any later time).
    let mut now = Bits::new(e.n);
    for r in 0..m {
        now.add_edge(e.u[r], e.v[r]);
    }
    let mut kept = Bits::new(e.n);
    for r in 0..m {
        kept.add_edge(e.u[r], e.v[r]);
    }
    let w = e.n.div_ceil(64);
    let mut lens = vec![0u64; w];
    let mut later = vec![0u64; w];
    let mut events: Vec<(u32, u32)> = Vec::new();
    let mut cset: Vec<u32> = Vec::new();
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
        // Dominated at time k? Some w in L adjacent (rank < k) to all of L.
        let mut dom: Option<u32> = None;
        if any != 0 {
            'cand: for i in 0..w {
                let mut z = lens[i];
                while z != 0 {
                    let x = (i * 64) as u32 + z.trailing_zeros();
                    z &= z - 1;
                    let row = now.row(x);
                    let me = (x as usize >> 6, 1u64 << (x & 63));
                    let mut ok = true;
                    for j in 0..w {
                        let mut miss = lens[j] & !row[j];
                        if j == me.0 {
                            miss &= !me.1;
                        }
                        if miss != 0 {
                            ok = false;
                            break;
                        }
                    }
                    if ok {
                        dom = Some(x);
                        break 'cand;
                    }
                }
            }
        }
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
                events.push((c, x));
            }
        }
        events.sort_unstable();
        cset.clear();
        for (i, &word) in lens.iter().enumerate() {
            let mut z = word;
            while z != 0 {
                cset.push((i * 64) as u32 + z.trailing_zeros());
                z &= z - 1;
            }
        }
        let mut t_end = NONE;
        let mut i = 0;
        while i < events.len() {
            let t = events[i].0;
            let start = cset.len();
            while i < events.len() && events[i].0 == t {
                cset.push(events[i].1);
                i += 1;
            }
            let at = |a: u32, b: u32| time(adj.rank(a, b)) <= t;
            // The current dominator survives if it sees the newcomers.
            if cset[start..].iter().all(|&x| x == dom || at(dom, x)) {
                continue;
            }
            // Otherwise look for a new one among all common neighbours.
            let found = cset
                .iter()
                .copied()
                .find(|&cand| cset.iter().all(|&y| y == cand || at(cand, y)));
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
    let mut keep: Vec<(u32, u32)> = (0..m as u32)
        .filter(|&k| fin[k as usize] != NONE)
        .map(|k| (fin[k as usize], k))
        .collect();
    keep.sort_unstable();
    let mut out = Edges {
        n: e.n,
        u: Vec::with_capacity(keep.len()),
        v: Vec::with_capacity(keep.len()),
        d: Vec::with_capacity(keep.len()),
    };
    for (t, k) in keep {
        out.u.push(e.u[k as usize]);
        out.v.push(e.v[k as usize]);
        out.d.push(e.d[t as usize]);
    }
    out
}
