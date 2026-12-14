//! The reduction of a presentation matrix along an order of its generators
//! and an order of its relations, kept up to date while two adjacent
//! generators or two adjacent relations trade places: the vineyard updates
//! in [9](https://topolab.ai/tda/docs/references/#cohen-steiner-edelsbrunner-and-morozov-2006), for a matrix whose rows
//! (generators) and columns (relations) are ordered separately.
//!
//! Along a line, a presented module is the one-parameter module of the same
//! matrix with the generators and relations in the order of their pushes.
//! Reducing the columns left to right, each against the earlier ones, gives
//! `R = D V` with `V` upper triangular; the lowest generator (latest in the
//! row order) of each non-zero column of `R` is the generator that relation
//! kills, the elder rule. Generators no column ends at live forever.
//!
//! `R` is stored by generator index, so a transposition of two rows moves no
//! data: only the column whose lowest generator changes is touched, by the
//! case analysis of [`Vine::swap_rows`]. A transposition of two columns
//! follows the four cases of the paper restricted to columns
//! ([`Vine::swap_cols`]).
//!
//! The pairing is summarised by a multiset hash over the pairs of grades
//! (generator grade, relation grade or none) that can give an interval of
//! positive length, updated with every change, so that cells with the same
//! barcode template are recognised without comparing templates.

use super::bit_tree::BitTree;
use super::grid::NONE;
use super::Presentation;

/// Rows and columns of bit vectors, `words` words per row.
struct Bits {
    words: usize,
    data: Vec<u64>,
}

impl Bits {
    fn new(rows: usize, bits: usize) -> Bits {
        let words = bits.div_ceil(64).max(1);
        Bits {
            words,
            data: vec![0; rows * words],
        }
    }

    #[inline]
    fn get(&self, row: u32, i: u32) -> bool {
        let w = self.data[row as usize * self.words + (i >> 6) as usize];
        (w >> (i & 63)) & 1 == 1
    }

    #[inline]
    fn set(&mut self, row: u32, i: u32) {
        self.data[row as usize * self.words + (i >> 6) as usize] |= 1u64 << (i & 63);
    }

    /// row `dst` ^= row `src`.
    fn xor(&mut self, dst: u32, src: u32) {
        let w = self.words;
        let (d, s) = (dst as usize, src as usize);
        debug_assert_ne!(d, s);
        let (to, from) = if d < s {
            let (a, b) = self.data.split_at_mut(s * w);
            (&mut a[d * w..d * w + w], &b[..w])
        } else {
            let (a, b) = self.data.split_at_mut(d * w);
            (&mut b[..w], &a[s * w..s * w + w])
        };
        for (x, y) in to.iter_mut().zip(from) {
            *x ^= *y;
        }
    }

    fn swap(&mut self, a: u32, b: u32) {
        let w = self.words;
        for k in 0..w {
            self.data.swap(a as usize * w + k, b as usize * w + k);
        }
    }

    fn clear(&mut self) {
        self.data.fill(0);
    }
}

/// splitmix64's finaliser.
fn mix(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// The reduced presentation matrix along the current orders.
pub(super) struct Vine<'a> {
    pres: &'a Presentation,
    /// Grade id of each generator and relation (one id space for both).
    gen_grade: &'a [u32],
    rel_grade: &'a [u32],
    /// Generator at each row position, and the position of each generator.
    pub(super) row_at: Vec<u32>,
    pub(super) row_pos: Vec<u32>,
    /// Relation at each column position, and the position of each relation.
    pub(super) col_at: Vec<u32>,
    pub(super) col_pos: Vec<u32>,
    /// Column `c` of `R`, by generator index.
    r: Bits,
    /// Column `c` of `V`, by relation index.
    v: Bits,
    /// Lowest generator of each column of `R` (`NONE`: zero column).
    low: Vec<u32>,
    /// The relation that kills each generator (`NONE`: none does).
    partner: Vec<u32>,
    /// Multiset hash of the pairs of grades.
    hash: [u64; 2],
    /// Transpositions made, for the statistics.
    pub(super) transpositions: u64,
}

impl<'a> Vine<'a> {
    /// The reduction along the given orders (each a permutation).
    pub(super) fn new(
        pres: &'a Presentation,
        gen_grade: &'a [u32],
        rel_grade: &'a [u32],
        row_at: Vec<u32>,
        col_at: Vec<u32>,
    ) -> Vine<'a> {
        let ng = row_at.len();
        let nr = col_at.len();
        let mut vine = Vine {
            pres,
            gen_grade,
            rel_grade,
            row_pos: vec![0; ng],
            col_pos: vec![0; nr],
            row_at,
            col_at,
            r: Bits::new(nr, ng),
            v: Bits::new(nr, nr),
            low: vec![NONE; nr],
            partner: vec![NONE; ng],
            hash: [0, 0],
            transpositions: 0,
        };
        vine.reduce();
        vine
    }

    /// Recomputes the reduction from the matrix along the current orders.
    pub(super) fn reduce(&mut self) {
        let ng = self.row_at.len();
        let nr = self.col_at.len();
        for (k, &g) in self.row_at.iter().enumerate() {
            self.row_pos[g as usize] = k as u32;
        }
        for (k, &c) in self.col_at.iter().enumerate() {
            self.col_pos[c as usize] = k as u32;
        }
        self.r.clear();
        self.v.clear();
        self.low.fill(NONE);
        self.partner.fill(NONE);
        // Reduced columns as lists of row positions, by relation.
        let mut stored: Vec<Vec<u32>> = vec![Vec::new(); nr];
        let mut pivot_at = vec![NONE; ng];
        let mut acc = BitTree::new(ng);
        for k in 0..nr {
            let c = self.col_at[k];
            self.v.set(c, c);
            for &g in self.pres.relation(c as usize) {
                acc.toggle(self.row_pos[g as usize]);
            }
            while let Some(p) = acc.max() {
                let other = pivot_at[p as usize];
                if other != NONE {
                    acc.add(&stored[other as usize]);
                    self.v.xor(c, other);
                    continue;
                }
                pivot_at[p as usize] = c;
                let g = self.row_at[p as usize];
                self.low[c as usize] = g;
                self.partner[g as usize] = c;
                break;
            }
            let mut column = Vec::new();
            acc.drain_into(&mut column);
            stored[c as usize] = column;
        }
        for (c, column) in stored.iter().enumerate() {
            for &p in column {
                self.r.set(c as u32, self.row_at[p as usize]);
            }
        }
        self.hash = [0, 0];
        for g in 0..ng as u32 {
            let h = self.pair_hash(g, self.partner[g as usize]);
            self.hash[0] = self.hash[0].wrapping_add(h[0]);
            self.hash[1] = self.hash[1].wrapping_add(h[1]);
        }
    }

    /// The hash of the pair (grade of `g`, grade of `c` or none); zero when
    /// the two grades are equal (an interval of length zero on every line).
    fn pair_hash(&self, g: u32, c: u32) -> [u64; 2] {
        let gid = self.gen_grade[g as usize];
        let rid = if c == NONE {
            NONE
        } else {
            self.rel_grade[c as usize]
        };
        if gid == rid {
            return [0, 0];
        }
        let key = (u64::from(gid) << 32) | u64::from(rid);
        [
            mix(key ^ 0x9E37_79B9_7F4A_7C15),
            mix(key.rotate_left(17) ^ 0xD1B5_4A32_D192_ED03),
        ]
    }

    /// Makes `c` (or none) the relation that kills `g`.
    fn set_partner(&mut self, g: u32, c: u32) {
        let old = self.pair_hash(g, self.partner[g as usize]);
        let new = self.pair_hash(g, c);
        self.hash[0] = self.hash[0].wrapping_sub(old[0]).wrapping_add(new[0]);
        self.hash[1] = self.hash[1].wrapping_sub(old[1]).wrapping_add(new[1]);
        self.partner[g as usize] = c;
        if c != NONE {
            self.low[c as usize] = g;
        }
    }

    /// Adds column `src` of `R` and of `V` to column `dst`.
    fn add_col(&mut self, dst: u32, src: u32) {
        self.r.xor(dst, src);
        self.v.xor(dst, src);
    }

    /// The multiset hash of the current pairs of grades.
    pub(super) fn hash(&self) -> [u64; 2] {
        self.hash
    }

    /// Exchanges the generators at row positions `i` and `i + 1`.
    pub(super) fn swap_rows(&mut self, i: usize) {
        self.transpositions += 1;
        let g = self.row_at[i];
        let h = self.row_at[i + 1];
        let cg = self.partner[g as usize];
        let ch = self.partner[h as usize];
        // Only a column ending at h that also holds g changes its lowest
        // generator: after the exchange g is below h.
        if ch != NONE && self.r.get(ch, g) {
            if cg == NONE {
                self.set_partner(g, ch);
                self.set_partner(h, NONE);
            } else if self.col_pos[cg as usize] < self.col_pos[ch as usize] {
                // Both would end at g: clear g from the later column, which
                // then ends at h again.
                self.add_col(ch, cg);
            } else {
                // The column ending at g is the later one: adding the column
                // of h to it moves its end to h, and the column of h ends at
                // g.
                self.add_col(cg, ch);
                self.set_partner(g, ch);
                self.set_partner(h, cg);
            }
        }
        self.row_at.swap(i, i + 1);
        self.row_pos[g as usize] = (i + 1) as u32;
        self.row_pos[h as usize] = i as u32;
    }

    /// Exchanges the relations at column positions `j` and `j + 1`.
    pub(super) fn swap_cols(&mut self, j: usize) {
        self.transpositions += 1;
        let c1 = self.col_at[j];
        let c2 = self.col_at[j + 1];
        // V stays upper triangular unless column c2 of V holds c1.
        if self.v.get(c2, c1) {
            let g1 = self.low[c1 as usize];
            let g2 = self.low[c2 as usize];
            if g1 == NONE {
                // R c1 is zero: V c2 += V c1 changes no column of R.
                self.v.xor(c2, c1);
            } else if g2 == NONE {
                // c2 takes R c1 and V c1 + V c2; c1 keeps V c2 and R zero.
                self.r.swap(c1, c2);
                self.v.xor(c1, c2);
                self.v.swap(c1, c2);
                self.low[c1 as usize] = NONE;
                self.set_partner(g1, c2);
            } else {
                self.add_col(c2, c1);
                if self.row_pos[g1 as usize] > self.row_pos[g2 as usize] {
                    // R c2 now ends at g1, as R c1 does: subtract it from
                    // R c1, which comes after it in the new order.
                    self.add_col(c1, c2);
                    self.set_partner(g1, c2);
                    self.set_partner(g2, c1);
                }
            }
        }
        self.col_at.swap(j, j + 1);
        self.col_pos[c1 as usize] = (j + 1) as u32;
        self.col_pos[c2 as usize] = j as u32;
    }

    /// Moves the `n2` generators at row positions `p + n1 ..` in front of the
    /// `n1` at `p ..`, each pair of the two blocks exchanged once.
    pub(super) fn move_rows(&mut self, p: usize, n1: usize, n2: usize) {
        for k in 0..n2 {
            for i in (p + k..p + n1 + k).rev() {
                self.swap_rows(i);
            }
        }
    }

    /// [`Vine::move_rows`] for relations.
    pub(super) fn move_cols(&mut self, p: usize, n1: usize, n2: usize) {
        for k in 0..n2 {
            for j in (p + k..p + n1 + k).rev() {
                self.swap_cols(j);
            }
        }
    }

    /// The same move of generators without updating the reduction: call
    /// [`Vine::reduce`] after the moves.
    pub(super) fn rotate_rows(&mut self, p: usize, n1: usize, n2: usize) {
        self.row_at[p..p + n1 + n2].rotate_right(n2);
    }

    /// The same move of relations without updating the reduction.
    pub(super) fn rotate_cols(&mut self, p: usize, n1: usize, n2: usize) {
        self.col_at[p..p + n1 + n2].rotate_right(n2);
    }

    /// The barcode template: `[birth grade, death grade or NONE,
    /// multiplicity]`, sorted, intervals between equal grades left out.
    pub(super) fn template(&self) -> Vec<[u32; 3]> {
        let mut pairs: Vec<(u32, u32)> = (0..self.partner.len())
            .filter_map(|g| {
                let gid = self.gen_grade[g];
                let c = self.partner[g];
                let rid = if c == NONE {
                    NONE
                } else {
                    self.rel_grade[c as usize]
                };
                (gid != rid).then_some((gid, rid))
            })
            .collect();
        pairs.sort_unstable();
        let mut out: Vec<[u32; 3]> = Vec::new();
        for (b, d) in pairs {
            match out.last_mut() {
                Some(last) if last[0] == b && last[1] == d => last[2] += 1,
                _ => out.push([b, d, 1]),
            }
        }
        out
    }

    /// Checks the invariants against a fresh reduction (tests only).
    #[cfg(test)]
    pub(super) fn check(&self) {
        let fresh = Vine::new(
            self.pres,
            self.gen_grade,
            self.rel_grade,
            self.row_at.clone(),
            self.col_at.clone(),
        );
        assert_eq!(
            fresh.partner, self.partner,
            "pairing differs from a fresh reduction"
        );
        assert_eq!(fresh.hash, self.hash);
        // R = D V and V upper triangular in the current column order.
        let nr = self.col_at.len();
        let ng = self.row_at.len();
        for c in 0..nr as u32 {
            let mut col = vec![false; ng];
            for c2 in 0..nr as u32 {
                if self.v.get(c, c2) {
                    assert!(
                        self.col_pos[c2 as usize] <= self.col_pos[c as usize],
                        "V is not upper triangular"
                    );
                    for &g in self.pres.relation(c2 as usize) {
                        col[g as usize] ^= true;
                    }
                }
            }
            assert!(self.v.get(c, c), "V lost its diagonal");
            for (g, &set) in col.iter().enumerate() {
                assert_eq!(set, self.r.get(c, g as u32), "R is not D V");
            }
            let lowest = (0..ng as u32)
                .filter(|&g| self.r.get(c, g))
                .max_by_key(|&g| self.row_pos[g as usize]);
            assert_eq!(lowest.unwrap_or(NONE), self.low[c as usize]);
        }
    }
}

#[test]
fn rotation_contracts() {
    let p = Presentation::from_parts(
        vec![0., 1., 2.],
        vec![0.],
        vec![(0, 0), (1, 0)],
        vec![(1, 0), (2, 0)],
        vec![0, 1, 2],
        vec![0, 1],
    )
    .unwrap();
    let mut v = Vine::new(&p, &[0, 1], &[1, 2], vec![0, 1], vec![0, 1]);
    let expected = v.template();
    assert_eq!(v.pair_hash(1, 0), [0, 0]);
    v.rotate_rows(0, 1, 1);
    v.rotate_cols(0, 1, 1);
    assert_eq!(v.row_at, [1, 0]);
    assert_eq!(v.col_at, [1, 0]);
    v.reduce();
    assert_eq!(v.template(), expected);
}
