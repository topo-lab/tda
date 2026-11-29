//! Test helpers: a seeded RNG and brute-force persistence by explicit
//! boundary-matrix reduction (the standard column algorithm over Z/p).
//! Index loops mirror the matrix notation on purpose.
#![allow(dead_code, clippy::needless_range_loop)]

use topolab_tda::Pair;

/// splitmix64.
pub struct Rng(pub u64);

impl Rng {
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    pub fn f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
    pub fn below(&mut self, n: u64) -> u64 {
        self.next_u64() % n
    }
    pub fn range(&mut self, lo: usize, hi: usize) -> usize {
        lo + self.below((hi - lo + 1) as u64) as usize
    }
}

/// A filtered cell for the brute-force reduction.
#[derive(Clone, Debug)]
pub struct Cell {
    pub dim: u32,
    pub value: f64,
    /// Boundary as (index of face in the *input* cell list, coefficient sign).
    pub boundary: Vec<(usize, i64)>,
}

/// Persistence pairs of a filtered complex given as cells in any order that
/// lists faces before cofaces. The cells are sorted by (value, dim, input
/// position), which is a valid filtration. Pairs of dimension `> max_dim` and
/// essential classes of dimension `> max_dim` are dropped.
pub fn reduce_cells(cells: &[Cell], p: i64, max_dim: u32) -> Vec<Pair> {
    let n = cells.len();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| {
        cells[a]
            .value
            .total_cmp(&cells[b].value)
            .then(cells[a].dim.cmp(&cells[b].dim))
            .then(a.cmp(&b))
    });
    let mut pos = vec![0usize; n];
    for (i, &c) in order.iter().enumerate() {
        pos[c] = i;
    }
    // Columns as sorted (row, coef) with coef in [1, p).
    let norm = |c: i64| ((c % p) + p) % p;
    let mut cols: Vec<Vec<(usize, i64)>> = order
        .iter()
        .map(|&c| {
            let mut v: Vec<(usize, i64)> = cells[c]
                .boundary
                .iter()
                .map(|&(f, s)| (pos[f], norm(s)))
                .filter(|&(_, s)| s != 0)
                .collect();
            v.sort();
            v
        })
        .collect();
    // a^(p - 2) by square and multiply: every product of two residues is
    // below 2^62 for p <= 2^31 - 1.
    let inv = |a: i64| {
        let (mut b, mut e, mut r) = (a.rem_euclid(p), p - 2, 1i64);
        while e > 0 {
            if e & 1 == 1 {
                r = r * b % p;
            }
            b = b * b % p;
            e >>= 1;
        }
        r
    };
    let mut low_owner: Vec<Option<usize>> = vec![None; n];
    let mut paired = vec![false; n];
    let mut out = Vec::new();
    for j in 0..n {
        while let Some(&(low, c)) = cols[j].last() {
            match low_owner[low] {
                None => {
                    low_owner[low] = Some(j);
                    break;
                }
                Some(k) => {
                    let ck = cols[k].last().unwrap().1;
                    let factor = norm(-c * inv(ck));
                    // col_j += factor * col_k
                    let mut merged: Vec<(usize, i64)> = Vec::new();
                    let (a, b) = (&cols[j], &cols[k]);
                    let (mut x, mut y) = (0, 0);
                    while x < a.len() || y < b.len() {
                        if y == b.len() || (x < a.len() && a[x].0 < b[y].0) {
                            merged.push(a[x]);
                            x += 1;
                        } else if x == a.len() || b[y].0 < a[x].0 {
                            let v = norm(factor * b[y].1);
                            if v != 0 {
                                merged.push((b[y].0, v));
                            }
                            y += 1;
                        } else {
                            let v = norm(a[x].1 + factor * b[y].1);
                            if v != 0 {
                                merged.push((a[x].0, v));
                            }
                            x += 1;
                            y += 1;
                        }
                    }
                    cols[j] = merged;
                }
            }
        }
        if let Some(&(low, _)) = cols[j].last() {
            paired[low] = true;
            paired[j] = true;
            let (b, d) = (cells[order[low]].value, cells[order[j]].value);
            let dim = cells[order[low]].dim;
            if d > b && dim <= max_dim {
                out.push(Pair {
                    dim,
                    birth: b,
                    death: d,
                });
            }
        }
    }
    for j in 0..n {
        if !paired[j] && cols[j].is_empty() {
            let c = &cells[order[j]];
            if c.dim <= max_dim {
                out.push(Pair {
                    dim: c.dim,
                    birth: c.value,
                    death: f64::INFINITY,
                });
            }
        }
    }
    out
}

/// Brute-force Rips persistence from a distance function: all cliques up to
/// `max_dim + 2` vertices with diameter `<= threshold`, explicit reduction.
/// No enclosing-radius cut (so the engine's cut is tested too).
pub fn brute_rips(
    n: usize,
    dist: &dyn Fn(usize, usize) -> f64,
    threshold: f64,
    max_dim: u32,
    p: i64,
) -> Vec<Pair> {
    let mut d = vec![vec![f64::INFINITY; n]; n];
    for i in 0..n {
        for j in 0..n {
            if i != j {
                d[i][j] = dist(i.min(j), i.max(j));
            }
        }
    }
    let mut cells: Vec<Cell> = Vec::new();
    let mut index: std::collections::HashMap<Vec<usize>, usize> = Default::default();
    // Simplices by size, each extending a smaller one by a larger vertex.
    let mut layer: Vec<(Vec<usize>, f64)> = (0..n).map(|v| (vec![v], 0.0)).collect();
    for size in 1..=(max_dim as usize + 2) {
        let mut next = Vec::new();
        for (s, val) in &layer {
            let id = cells.len();
            let mut boundary = Vec::new();
            if s.len() > 1 {
                for i in 0..s.len() {
                    let mut f = s.clone();
                    f.remove(i);
                    boundary.push((index[&f], if i % 2 == 0 { 1 } else { -1 }));
                }
            }
            cells.push(Cell {
                dim: (size - 1) as u32,
                value: *val,
                boundary,
            });
            index.insert(s.clone(), id);
            if size < max_dim as usize + 2 {
                let last = *s.last().unwrap();
                for x in last + 1..n {
                    let mut ok = true;
                    let mut m = *val;
                    for &y in s {
                        let e = d[y][x];
                        if e > threshold || !e.is_finite() {
                            ok = false;
                            break;
                        }
                        m = m.max(e);
                    }
                    if ok {
                        let mut t = s.clone();
                        t.push(x);
                        next.push((t, m));
                    }
                }
            }
        }
        layer = next;
    }
    reduce_cells(&cells, p, max_dim)
}

pub fn euclid(a: &[f64], b: &[f64]) -> f64 {
    let mut s = 0.0f64;
    for (x, y) in a.iter().zip(b) {
        let t = x - y;
        s += t * t;
    }
    s.sqrt()
}

/// Sorted copy for exact comparison: by (dimension, birth, death).
pub fn sorted(mut v: Vec<Pair>) -> Vec<Pair> {
    v.sort_by(|a, b| {
        a.dim
            .cmp(&b.dim)
            .then(a.birth.total_cmp(&b.birth))
            .then(a.death.total_cmp(&b.death))
    });
    v
}

/// Exact (bitwise for finite values) equality of two diagrams as multisets.
pub fn assert_same(got: Vec<Pair>, want: Vec<Pair>, ctx: &str) {
    let (g, w) = (sorted(got), sorted(want));
    let eq = g.len() == w.len()
        && g.iter().zip(&w).all(|(a, b)| {
            a.dim == b.dim
                && a.birth.to_bits() == b.birth.to_bits()
                && (a.death.to_bits() == b.death.to_bits())
        });
    if !eq {
        panic!(
            "{ctx}: diagrams differ\n got  ({}) {:?}\n want ({}) {:?}",
            g.len(),
            g,
            w.len(),
            w
        );
    }
}
