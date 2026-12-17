//! Searching for {0,1} representatives of the non-interval indecomposables of
//! CL(4).
//!
//! [`find_brick`] is a port of the Explorer's deterministic search
//! (`scripts/cl4/modules.mjs`, our own code): maps are filled arrow by arrow
//! in the order `u1, h1,1, h1,2, u2, h2,1, h2,2, u3, h3,1, h3,2, u4`, each
//! map's {0,1} entries counted down from all ones (row-major, most significant
//! bit first), a square pruned as soon as it fails to commute, and the first
//! representation whose endomorphism ring over the given field is
//! one-dimensional is returned. Over GF(32749) it reproduces the 21 bricks of
//! `cl4_courses.json` (a test checks this).
//!
//! Those bricks are not bricks over GF(2) or GF(3): a composite such as
//! `[1 1]·[1;1] = 2` vanishes there and the representation splits. The
//! engine therefore uses [`find_brick_over_every_field`]: the same search order, but
//! a candidate is accepted only if its squares commute over Z and the integer
//! matrix of the End system has every non-zero invariant factor equal to 1
//! (Smith normal form). Then its rank is the same modulo every prime, so
//! `dim End = 1` over every field: the representation is a brick — hence the
//! indecomposable with that dimension vector — in every characteristic.

use crate::ladder::field::Field;
use crate::ladder::linalg::Mat;
use crate::ladder::quiver::Vertex;
use crate::ladder::repr::{end_dim, Module};

const N: u32 = 4;

/// The arrows of CL(4) in search order, as (source, target).
fn search_order() -> Vec<(Vertex, Vertex)> {
    let mut v = vec![(Vertex::new(1, 1), Vertex::new(1, 2))];
    for c in 1..N {
        v.push((Vertex::new(c, 1), Vertex::new(c + 1, 1)));
        v.push((Vertex::new(c, 2), Vertex::new(c + 1, 2)));
        v.push((Vertex::new(c + 1, 1), Vertex::new(c + 1, 2)));
    }
    v
}

/// A candidate representation as integer matrices (entries 0/1).
struct Candidate {
    dims: [usize; 8],
    maps: Vec<Vec<i64>>, // in search order, row-major
}

impl Candidate {
    fn shape(&self, k: usize) -> (usize, usize) {
        let (s, t) = search_order()[k];
        (self.dims[t.index(N)], self.dims[s.index(N)])
    }

    /// The two sides `u_{c+1} h_{c,1}` and `h_{c,2} u_c` of square `c`
    /// (`c = 1..3`), as integer matrices.
    fn square_sides(&self, c: usize) -> (Vec<i64>, Vec<i64>) {
        // Search-order indices: u1 = 0; for column c: h_{c,1} = 3c−2,
        // h_{c,2} = 3c−1, u_{c+1} = 3c; so u_c = 3(c−1).
        let (h1, h2, u_next, u_prev) = (3 * c - 2, 3 * c - 1, 3 * c, 3 * (c - 1));
        let mul = |a: usize, b: usize| -> Vec<i64> {
            let (ar, ac) = self.shape(a);
            let (_, bc) = self.shape(b);
            let mut out = vec![0i64; ar * bc];
            for i in 0..ar {
                for k in 0..ac {
                    let x = self.maps[a][i * ac + k];
                    if x == 0 {
                        continue;
                    }
                    for j in 0..bc {
                        out[i * bc + j] += x * self.maps[b][k * bc + j];
                    }
                }
            }
            out
        };
        (mul(u_next, h1), mul(h2, u_prev))
    }

    /// Square `c` commutes over Z.
    fn square_commutes(&self, c: usize) -> bool {
        let (a, b) = self.square_sides(c);
        a == b
    }

    /// Square `c` commutes modulo `p`.
    fn square_commutes_mod(&self, c: usize, p: i64) -> bool {
        let (a, b) = self.square_sides(c);
        a.iter().zip(&b).all(|(x, y)| (x - y).rem_euclid(p) == 0)
    }

    fn module(&self, field: Field) -> Module {
        let order = search_order();
        let mut horizontal = [vec![Mat::zeros(0, 0); 3], vec![Mat::zeros(0, 0); 3]];
        let mut vertical = vec![Mat::zeros(0, 0); 4];
        for (k, &(s, t)) in order.iter().enumerate() {
            let (r, c) = self.shape(k);
            let m = Mat::from_i64(field, r, c, &self.maps[k]);
            if s.row == t.row {
                horizontal[s.row as usize - 1][s.col as usize - 1] = m;
            } else {
                vertical[s.col as usize - 1] = m;
            }
        }
        Module::new(N, self.dims.to_vec(), horizontal, vertical).expect("shapes follow dims")
    }

    /// The End system `φ_t M_α − M_α φ_s = 0` as an integer matrix.
    fn end_system(&self) -> (Vec<Vec<i64>>, usize) {
        let order = search_order();
        let mut offset = [0usize; 9];
        for v in 0..8 {
            offset[v + 1] = offset[v] + self.dims[v] * self.dims[v];
        }
        let total = offset[8];
        let mut rows = Vec::new();
        for (k, &(s, t)) in order.iter().enumerate() {
            let (si, ti) = (s.index(N), t.index(N));
            let (ds, dt) = (self.dims[si], self.dims[ti]);
            let a = &self.maps[k];
            for i in 0..dt {
                for j in 0..ds {
                    let mut row = vec![0i64; total];
                    for kk in 0..dt {
                        row[offset[ti] + i * dt + kk] += a[kk * ds + j];
                    }
                    for kk in 0..ds {
                        row[offset[si] + kk * ds + j] -= a[i * ds + kk];
                    }
                    rows.push(row);
                }
            }
        }
        (rows, total)
    }
}

/// The non-zero invariant factors of an integer matrix (Smith normal form).
pub fn invariant_factors(m: &[Vec<i64>]) -> Vec<i128> {
    let mut a: Vec<Vec<i128>> = m
        .iter()
        .map(|r| r.iter().map(|&x| x as i128).collect())
        .collect();
    let rows = a.len();
    let cols = if rows == 0 { 0 } else { a[0].len() };
    let mut out = Vec::new();
    let mut t = 0;
    while t < rows.min(cols) {
        // smallest non-zero entry of the trailing block to (t, t)
        let mut best: Option<(usize, usize)> = None;
        for i in t..rows {
            for j in t..cols {
                if a[i][j] != 0 && best.is_none_or(|(bi, bj)| a[i][j].abs() < a[bi][bj].abs()) {
                    best = Some((i, j));
                }
            }
        }
        let Some((pi, pj)) = best else { break };
        a.swap(t, pi);
        for row in a.iter_mut() {
            row.swap(t, pj);
        }
        loop {
            let mut clean = true;
            let pivot_row = a[t].clone();
            for row in a.iter_mut().skip(t + 1) {
                if row[t] != 0 {
                    let q = row[t].div_euclid(pivot_row[t]);
                    for (x, &y) in row[t..].iter_mut().zip(&pivot_row[t..]) {
                        *x -= q * y;
                    }
                    if row[t] != 0 {
                        clean = false;
                    }
                }
            }
            for j in t + 1..cols {
                if a[t][j] != 0 {
                    let q = a[t][j].div_euclid(a[t][t]);
                    for row in a.iter_mut().skip(t) {
                        row[j] -= q * row[t];
                    }
                    if a[t][j] != 0 {
                        clean = false;
                    }
                }
            }
            if clean {
                // The pivot must divide the whole trailing block.
                let bad = (t + 1..rows)
                    .flat_map(|i| (t + 1..cols).map(move |j| (i, j)))
                    .find(|&(i, j)| a[i][j] % a[t][t] != 0);
                match bad {
                    None => break,
                    Some((i, _)) => {
                        let src = a[i].clone();
                        for (x, &y) in a[t][t..].iter_mut().zip(&src[t..]) {
                            *x += y;
                        }
                    }
                }
            }
            // Bring the smallest non-zero entry of row t / column t to (t, t).
            let mut best = (t, t);
            for i in t..rows {
                if a[i][t] != 0
                    && (a[best.0][best.1] == 0 || a[i][t].abs() < a[best.0][best.1].abs())
                {
                    best = (i, t);
                }
            }
            for j in t..cols {
                if a[t][j] != 0
                    && (a[best.0][best.1] == 0 || a[t][j].abs() < a[best.0][best.1].abs())
                {
                    best = (t, j);
                }
            }
            if best.0 != t {
                a.swap(t, best.0);
            }
            if best.1 != t {
                for row in a.iter_mut() {
                    row.swap(t, best.1);
                }
            }
        }
        out.push(a[t][t].abs());
        t += 1;
    }
    out
}

type Commutes<'a> = &'a dyn Fn(&Candidate, usize) -> bool;
type Accept<'a> = &'a mut dyn FnMut(&Candidate) -> bool;

fn search(dims: [usize; 8], commutes: Commutes<'_>, accept: Accept<'_>) -> Option<Candidate> {
    let order_len = search_order().len();
    let mut cand = Candidate {
        dims,
        maps: vec![Vec::new(); order_len],
    };
    fn step(
        k: usize,
        len: usize,
        cand: &mut Candidate,
        commutes: Commutes<'_>,
        accept: Accept<'_>,
    ) -> bool {
        if k == len {
            return accept(cand);
        }
        let (r, c) = cand.shape(k);
        let bits = r * c;
        let mut code: i64 = (1i64 << bits) - 1;
        while code >= 0 {
            cand.maps[k] = (0..bits).map(|b| (code >> (bits - 1 - b)) & 1).collect();
            // u2, u3, u4 (indices 3, 6, 9) close square k / 3.
            let closes = k >= 3 && k % 3 == 0;
            if (!closes || commutes(cand, k / 3)) && step(k + 1, len, cand, commutes, accept) {
                return true;
            }
            code -= 1;
        }
        false
    }
    if step(0, order_len, &mut cand, commutes, accept) {
        Some(cand)
    } else {
        None
    }
}

/// The Explorer's search: the first {0,1} representation with the given
/// dimension vector whose squares commute over GF(p) and whose endomorphism
/// ring over GF(p) is one-dimensional.
pub fn find_brick(field: Field, dims: [usize; 8]) -> Option<Module> {
    let p = field.p() as i64;
    search(dims, &|c, sq| c.square_commutes_mod(sq, p), &mut |c| {
        end_dim(field, &c.module(field)) == 1
    })
    .map(|c| c.module(field))
}

/// The first {0,1} representation (same order) that is a brick over every
/// field: integer-commutative squares and an End system whose non-zero
/// invariant factors are all 1, with rank one less than the number of
/// unknowns. Returns the matrices in search order.
pub fn find_brick_over_every_field(dims: [usize; 8]) -> Option<Vec<Vec<i64>>> {
    search(dims, &|c, sq| c.square_commutes(sq), &mut |c| {
        let (sys, vars) = c.end_system();
        let f = invariant_factors(&sys);
        f.len() + 1 == vars && f.iter().all(|&x| x == 1)
    })
    .map(|c| c.maps)
}

/// Whether integer matrices (search order) form a brick over every field.
pub fn is_brick_over_every_field(dims: [usize; 8], maps: &[Vec<i64>]) -> bool {
    let c = Candidate {
        dims,
        maps: maps.to_vec(),
    };
    if !(1..N as usize).all(|sq| c.square_commutes(sq)) {
        return false;
    }
    let (sys, vars) = c.end_system();
    let f = invariant_factors(&sys);
    f.len() + 1 == vars && f.iter().all(|&x| x == 1)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn smith_normal_form() {
        assert_eq!(invariant_factors(&[vec![2, 4], vec![6, 8]]), vec![2, 4]);
        assert_eq!(invariant_factors(&[vec![1, 1], vec![1, -1]]), vec![1, 2]);
        assert_eq!(
            invariant_factors(&[vec![0, 0], vec![0, 0]]),
            Vec::<i128>::new()
        );
        assert_eq!(
            invariant_factors(&[vec![2, 0, 0], vec![0, 3, 0]]),
            vec![1, 6]
        );
    }

    /// The number of invariant factors not divisible by p is the rank mod p.
    #[test]
    fn invariant_factors_give_ranks_mod_p() {
        let mut rng = crate::ladder::rng::SplitMix64::new(1);
        for _ in 0..400 {
            let (r, c) = (rng.range(1, 6) as usize, rng.range(1, 6) as usize);
            let m: Vec<Vec<i64>> = (0..r)
                .map(|_| (0..c).map(|_| rng.range(0, 6) as i64 - 3).collect())
                .collect();
            let f = invariant_factors(&m);
            for p in [2u32, 3, 5, 7] {
                let field = Field::new(p).unwrap();
                let flat: Vec<i64> = m.iter().flatten().copied().collect();
                let rank = Mat::from_i64(field, r, c, &flat).rank(field);
                let want = f.iter().filter(|&&x| x % p as i128 != 0).count();
                assert_eq!(rank, want, "{m:?} p={p} factors {f:?}");
            }
        }
    }

    /// `cl4_bricks.rs` is what this search finds: for each non-interval
    /// dimension vector of CL(4) ([26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023) Figure 15), the first
    /// {0,1} representation in the Explorer's search order that is a brick
    /// over every field. `TDA_WRITE_BRICKS_OVER_EVERY_FIELD=1` rewrites the file.
    #[test]
    fn bricks_over_every_field_file() {
        use crate::ladder::cl4::{dimension_vector, names, INTERVALS};
        use std::fmt::Write as _;
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/src/ladder/cl4_bricks.rs");
        let mut s = String::new();
        s.push_str(
            "// @generated by the test ladder::brick_search::tests::bricks_over_every_field_file.\n",
        );
        s.push_str("// Do not edit by hand; TDA_WRITE_BRICKS_OVER_EVERY_FIELD=1 rewrites it.\n\n");
        s.push_str("use crate::ladder::cl4_data::BrickData;\n\n");
        s.push_str(
            "/// The engine's representatives of N1 … N21: {0,1} representations that are\n",
        );
        s.push_str("/// bricks over every field (see `brick_search`).\n");
        s.push_str("pub(crate) const BRICKS_OVER_EVERY_FIELD: [BrickData; 21] = [\n");
        let lit = |m: &Vec<i64>| {
            format!(
                "&[{}]",
                m.iter()
                    .map(|x| x.to_string())
                    .collect::<Vec<_>>()
                    .join(", ")
            )
        };
        for k in INTERVALS..76 {
            let dims = dimension_vector(k);
            let maps = find_brick_over_every_field(dims).expect("a brick over every field exists");
            // search order: u1, h11, h12, u2, h21, h22, u3, h31, h32, u4
            let h1 = [&maps[1], &maps[4], &maps[7]].map(lit).join(", ");
            let h2 = [&maps[2], &maps[5], &maps[8]].map(lit).join(", ");
            let v = [&maps[0], &maps[3], &maps[6], &maps[9]].map(lit).join(", ");
            let d = dims
                .iter()
                .map(|x| x.to_string())
                .collect::<Vec<_>>()
                .join(", ");
            writeln!(s, "    BrickData {{").unwrap();
            writeln!(s, "        name: \"{}\",", names()[k]).unwrap();
            writeln!(s, "        dims: [{d}],").unwrap();
            writeln!(s, "        h: [[{h1}], [{h2}]],").unwrap();
            writeln!(s, "        v: [{v}],").unwrap();
            writeln!(s, "    }},").unwrap();
        }
        s.push_str("];\n");
        fn check_or_write(path: &std::path::Path, text: &str, write: bool) {
            if write {
                std::fs::write(path, text).unwrap();
            } else {
                let file = path.display();
                assert_eq!(
                    std::fs::read_to_string(path).unwrap(),
                    text,
                    "{file} is stale"
                );
            }
        }
        check_or_write(
            path.as_ref(),
            &s,
            std::env::var_os("TDA_WRITE_BRICKS_OVER_EVERY_FIELD").is_some(),
        );
        let scratch = std::env::temp_dir().join(format!("cl4-bricks-{}", std::process::id()));
        std::fs::create_dir(&scratch).unwrap();
        let copy = scratch.join("cl4_bricks.rs");
        check_or_write(&copy, &s, true);
        assert_eq!(std::fs::read(&copy).unwrap(), std::fs::read(path).unwrap());
        std::fs::remove_file(copy).unwrap();
        std::fs::remove_dir(scratch).unwrap();
    }
}

#[test]
fn smith_contracts() {
    assert!(invariant_factors(&[]).is_empty());
    assert_eq!(invariant_factors(&[vec![2, 0], vec![0, 3]]), [1, 6]);
    assert!(find_brick_over_every_field([0; 8]).is_none());
    let mut maps = vec![vec![1]; 10];
    maps[1][0] = 0;
    assert!(!is_brick_over_every_field([1; 8], &maps));
}
