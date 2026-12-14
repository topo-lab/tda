//! Rank adjacency of the filtered graph: `rank(a, b)` is the position of the
//! edge `{a, b}` in the filtration, or [`NONE`] if the edge is absent.
//!
//! Two backends: a dense `n x n` rank matrix (small or dense graphs) and a
//! CSR list sorted by neighbour (sparse graphs). The reduction code is
//! generic over [`Adj`], so each backend gets its own monomorphized loops.

use super::graph::Edges;

/// Marker for "no edge"; larger than every rank.
pub(crate) const NONE: u32 = u32::MAX;

pub(crate) trait Adj {
    /// Rank of edge `{a, b}`, or `NONE`.
    fn rank(&self, a: u32, b: u32) -> u32;

    /// Calls `f(x, rank(a, x), rank(b, x))` for every common neighbour `x`
    /// of `a` and `b`, in increasing `x`, until `f` returns `false`.
    fn for_common2<F: FnMut(u32, u32, u32) -> bool>(&self, a: u32, b: u32, f: F);

    /// Calls `f(x, ranks)` with `ranks[i] = rank(verts[i], x)` for every
    /// common neighbour `x` of all of `verts` (at least two vertices), in
    /// increasing `x`, until `f` returns `false`.
    fn for_common<F: FnMut(u32, &[u32]) -> bool>(&self, verts: &[u32], f: F);
}

/// Dense rank matrix, `NONE` on the diagonal and for absent edges.
pub(crate) struct DenseAdj {
    n: usize,
    rm: Vec<u32>,
}

impl DenseAdj {
    pub fn new(e: &Edges) -> Self {
        #[cfg(target_arch = "wasm32")]
        memory_phase::set(2);
        let n = e.n;
        let mut rm = memory_phase::capacity_repeat!(NONE, n * n, (n) as u64 * (n) as u64);
        for r in 0..e.len() {
            let (u, v) = (e.u[r] as usize, e.v[r] as usize);
            rm[u * n + v] = r as u32;
            rm[v * n + u] = r as u32;
        }
        DenseAdj { n, rm }
    }
}

impl Adj for DenseAdj {
    #[inline(always)]
    fn rank(&self, a: u32, b: u32) -> u32 {
        self.rm[a as usize * self.n + b as usize]
    }

    #[inline(always)]
    fn for_common2<F: FnMut(u32, u32, u32) -> bool>(&self, a: u32, b: u32, mut f: F) {
        let n = self.n;
        let ra = &self.rm[a as usize * n..(a as usize + 1) * n];
        let rb = &self.rm[b as usize * n..(b as usize + 1) * n];
        for (x, (&p, &q)) in ra.iter().zip(rb).enumerate() {
            if p.max(q) != NONE && !f(x as u32, p, q) {
                return;
            }
        }
    }

    #[inline]
    fn for_common<F: FnMut(u32, &[u32]) -> bool>(&self, verts: &[u32], mut f: F) {
        let n = self.n;
        let mut ranks = [0u32; MAX_VERTS];
        let k = verts.len();
        'x: for x in 0..n {
            for (i, &v) in verts.iter().enumerate() {
                let r = self.rm[v as usize * n + x];
                if r == NONE {
                    continue 'x;
                }
                ranks[i] = r;
            }
            if !f(x as u32, &ranks[..k]) {
                return;
            }
        }
    }
}

/// Upper bound on simplex size handled by the fixed-size scratch arrays.
pub(crate) const MAX_VERTS: usize = 12;

/// CSR adjacency: the neighbours of each vertex sorted by vertex index, each
/// with the rank of the connecting edge.
pub(crate) struct SparseAdj {
    off: Vec<u32>,
    nbr: Vec<u32>,
    rnk: Vec<u32>,
}

impl SparseAdj {
    pub fn new(e: &Edges) -> Self {
        #[cfg(target_arch = "wasm32")]
        memory_phase::set(2);
        let n = e.n;
        let m = e.len();
        let mut deg = memory_phase::capacity_repeat!(0u32, n + 1, (n) as u64 + 1u64);
        for r in 0..m {
            deg[e.u[r] as usize] += 1;
            deg[e.v[r] as usize] += 1;
        }
        let mut off = memory_phase::capacity_repeat!(0u32, n + 1, (n) as u64 + 1u64);
        for i in 0..n {
            off[i + 1] = off[i] + deg[i];
        }
        // Visit the edges in colex order (u ascending, then v ascending).
        // Vertex w then receives its neighbours v < w (while u == w) before
        // its neighbours u > w (later u), each run ascending: every list
        // comes out sorted without a per-list sort.
        let mut keys: Vec<u64> = memory_phase::capacity_collect!(
            (0..m).map(|r| (u64::from(e.u[r]) << 32) | u64::from(e.v[r]))
        );
        let mut ranks: Vec<u32> = memory_phase::capacity_collect!(0..m as u32);
        crate::sort::radix_sort(&mut keys, &mut ranks);
        let mut fill: Vec<u32> = off[..n].to_vec();
        let mut nbr = memory_phase::capacity_repeat!(0u32, 2 * m, 2u64 * (m) as u64);
        let mut rnk = memory_phase::capacity_repeat!(0u32, 2 * m, 2u64 * (m) as u64);
        for (&k, &r) in keys.iter().zip(&ranks) {
            let (u, v) = ((k >> 32) as usize, (k as u32) as usize);
            let pu = fill[u] as usize;
            nbr[pu] = v as u32;
            rnk[pu] = r;
            fill[u] += 1;
            let pv = fill[v] as usize;
            nbr[pv] = u as u32;
            rnk[pv] = r;
            fill[v] += 1;
        }
        SparseAdj { off, nbr, rnk }
    }

    #[inline(always)]
    fn list(&self, v: u32) -> (&[u32], &[u32]) {
        let (s, t) = (
            self.off[v as usize] as usize,
            self.off[v as usize + 1] as usize,
        );
        (&self.nbr[s..t], &self.rnk[s..t])
    }
}

impl Adj for SparseAdj {
    #[inline]
    fn rank(&self, a: u32, b: u32) -> u32 {
        let (la, lb) = (self.list(a), self.list(b));
        let ((nb, rk), x) = if la.0.len() <= lb.0.len() {
            (la, b)
        } else {
            (lb, a)
        };
        match nb.binary_search(&x) {
            Ok(i) => rk[i],
            Err(_) => NONE,
        }
    }

    #[inline(always)]
    fn for_common2<F: FnMut(u32, u32, u32) -> bool>(&self, a: u32, b: u32, mut f: F) {
        let (na, ra) = self.list(a);
        let (nb, rb) = self.list(b);
        let (mut i, mut j) = (0usize, 0usize);
        while i < na.len() && j < nb.len() {
            let (x, y) = (na[i], nb[j]);
            if x < y {
                i += 1;
            } else if y < x {
                j += 1;
            } else {
                if !f(x, ra[i], rb[j]) {
                    return;
                }
                i += 1;
                j += 1;
            }
        }
    }

    #[inline]
    fn for_common<F: FnMut(u32, &[u32]) -> bool>(&self, verts: &[u32], mut f: F) {
        let k = verts.len();
        let mut lists: [(&[u32], &[u32]); MAX_VERTS] = [(&[], &[]); MAX_VERTS];
        for (slot, &v) in lists.iter_mut().zip(verts) {
            *slot = self.list(v);
        }
        let mut pos = [0usize; MAX_VERTS];
        let mut ranks = [0u32; MAX_VERTS];
        'outer: loop {
            // Candidate: the largest current head.
            let mut target = 0u32;
            for i in 0..k {
                match lists[i].0.get(pos[i]) {
                    Some(&x) => target = target.max(x),
                    None => break 'outer,
                }
            }
            let mut all = true;
            for i in 0..k {
                let nb = lists[i].0;
                while pos[i] < nb.len() && nb[pos[i]] < target {
                    pos[i] += 1;
                }
                match nb.get(pos[i]) {
                    Some(&x) if x == target => ranks[i] = lists[i].1[pos[i]],
                    Some(_) => all = false,
                    None => break 'outer,
                }
            }
            if all {
                if !f(target, &ranks[..k]) {
                    return;
                }
                for p in pos.iter_mut().take(k) {
                    *p += 1;
                }
            }
        }
    }
}

#[test]
fn sparse_neighbour_contracts() {
    let edges = Edges {
        n: 4,
        u: vec![0, 1],
        v: vec![1, 2],
        d: vec![1., 1.],
    };
    let adj = SparseAdj::new(&edges);
    assert_eq!(adj.rank(1, 2), 1);
    assert_eq!(adj.rank(0, 2), NONE);
    assert_eq!(adj.rank(1, 3), NONE);
}

#[test]
fn intersection_contracts() {
    let mut e = Edges {
        n: 9,
        ..Default::default()
    };
    // Only vertices 5 and 7 meet all three lists. Other heads straddle
    // each target, and the last list runs out before the others.
    for (i, js) in [(0, &[3, 5, 7, 8][..]), (1, &[4, 5, 6, 7]), (2, &[3, 5, 7])] {
        for &j in js {
            e.u.push(i);
            e.v.push(j);
            e.d.push(1.);
        }
    }
    fn collect(adj: &impl Adj, vs: &[u32], limit: usize) -> Vec<(u32, Vec<u32>)> {
        let mut result = Vec::new();
        adj.for_common(vs, |v, ranks| {
            result.push((v, ranks.to_vec()));
            result.len() < limit
        });
        result
    }
    let sparse = SparseAdj::new(&e);
    let dense = DenseAdj::new(&e);
    let mut expected = vec![(5, vec![1, 5, 9]), (7, vec![2, 7, 10])];
    for limit in [3, 1] {
        expected.truncate(limit);
        assert_eq!(collect(&sparse, &[0, 1, 2], limit), expected);
        assert_eq!(collect(&dense, &[0, 1, 2], limit), expected);
    }
    for a in 0..9 {
        for b in 0..a {
            for c in 0..b {
                assert_eq!(
                    collect(&sparse, &[a, b, c], 9),
                    collect(&dense, &[a, b, c], 9)
                );
            }
        }
    }
}
