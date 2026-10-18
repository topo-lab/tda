//! Simplex keys.
//!
//! The filtration is refined by edge rank: a simplex enters right after its
//! longest edge (its *max edge*, the edge of largest rank). A `d`-simplex
//! (`d >= 1`) is keyed by
//!
//! ```text
//! key = (rank of max edge) << 32 | colex(S)
//! ```
//!
//! where `S` is the set of its `d - 1` vertices off the max edge and
//! `colex({s_0 < s_1 < ...}) = sum_i C(s_i, i + 1)` is the combinatorial
//! number system. Smaller key = earlier in the filtration. Within one max
//! edge, cofacets `σ ∪ {x}` are ordered by `x`, which is what makes apparent
//! pairs cheap to recognise (see `sweep.rs` and `reduce.rs`).

/// Binomial coefficients `C(v, j)` for `v <= n`, `j <= kmax`, saturating.
pub(crate) struct Binom {
    k1: usize,
    t: Vec<u64>,
}

impl Binom {
    #[cfg(test)]
    pub fn new(n: usize, kmax: usize) -> Self {
        Self::try_new(n, kmax).expect("binomial table allocation")
    }
    pub fn try_new(n: usize, kmax: usize) -> Result<Self, crate::Error> {
        let k1 = kmax + 1;
        let mut t = crate::memory::filled((n + 1) * k1, 0u64)?;
        for v in 0..=n {
            t[v * k1] = 1;
            for j in 1..k1 {
                t[v * k1 + j] = if v == 0 {
                    0
                } else {
                    t[(v - 1) * k1 + j - 1].saturating_add(t[(v - 1) * k1 + j])
                };
            }
        }
        Ok(Binom { k1, t })
    }

    #[inline(always)]
    pub fn c(&self, v: u32, j: usize) -> u64 {
        self.t[v as usize * self.k1 + j]
    }

    /// `sum_i C(s[i], i + 1)` for ascending `s`.
    #[inline]
    pub fn colex(&self, s: &[u32]) -> u64 {
        s.iter().enumerate().map(|(i, &x)| self.c(x, i + 1)).sum()
    }

    /// Inverse of [`colex`](Self::colex) for `k` elements below `n`.
    #[inline]
    pub fn decode(&self, mut code: u64, k: usize, n: usize, out: &mut [u32]) {
        let mut hi = n as u32; // exclusive bound for the current element
        for i in (0..k).rev() {
            if i == 0 {
                out[0] = code as u32;
                break;
            }
            // Largest s in [i, hi) with C(s, i + 1) <= code.
            let (mut lo, mut up) = (i as u32, hi - 1);
            while lo < up {
                let mid = up - (up - lo) / 2;
                if self.c(mid, i + 1) <= code {
                    lo = mid;
                } else {
                    up = mid - 1;
                }
            }
            out[i] = lo;
            code -= self.c(lo, i + 1);
            hi = lo;
        }
    }
}

/// Builds a key.
#[inline(always)]
pub(crate) fn key(rank: u32, sec: u64) -> u64 {
    (u64::from(rank) << 32) | sec
}

/// Rank of the max edge.
#[inline(always)]
pub(crate) fn rank_of(key: u64) -> u32 {
    (key >> 32) as u32
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn colex_roundtrip() {
        let n = 40;
        let b = Binom::new(n, 5);
        for k in 1..=4usize {
            let mut seen = std::collections::HashSet::new();
            let mut s: Vec<u32> = (0..k as u32).collect();
            loop {
                let c = b.colex(&s);
                assert!(seen.insert(c));
                let mut out = vec![0u32; k];
                b.decode(c, k, n, &mut out);
                assert_eq!(out, s);
                // next k-subset in colex order
                let mut i = 0;
                while i < k && s[i] + 1 == if i + 1 < k { s[i + 1] } else { n as u32 } {
                    i += 1;
                }
                if i == k {
                    break;
                }
                s[i] += 1;
                for (j, x) in s.iter_mut().enumerate().take(i) {
                    *x = j as u32;
                }
            }
            assert_eq!(seen.len() as u64, b.c(n as u32, k));
        }
    }
}
