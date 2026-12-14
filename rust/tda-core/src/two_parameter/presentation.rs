//! From a chain complex of free bigraded modules to a minimal presentation
//! of its homology, and what is read off the presentation.

use super::bit_tree::BitTree;
use super::grid::{grid_reduce, grid_reduce_dense, NONE};
use super::{Firep, GradedMatrix};
use crate::Error;

/// A minimal presentation of a bigraded module over Z/2: generators (rows)
/// and relations (columns) with grades on a grid, and the matrix writing each
/// relation in the generators. Rows and columns are in colexicographic order
/// of their grades (by `y`, then `x`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Presentation {
    /// The distinct first coordinates of the generators' and relations'
    /// grades, increasing.
    pub(super) xs: Vec<f64>,
    /// The distinct second coordinates, increasing.
    pub(super) ys: Vec<f64>,
    /// Grid grade `(x index, y index)` of each generator.
    pub(super) row_grades: Vec<(u32, u32)>,
    /// Grid grade of each relation.
    pub(super) col_grades: Vec<(u32, u32)>,
    /// CSR offsets of the relations.
    pub(super) offsets: Vec<u32>,
    /// Generators of each relation, increasing.
    pub(super) rows: Vec<u32>,
}

/// The bigraded Betti numbers of a module, as lists of grades `[x, y]` with
/// multiplicity, each in colexicographic order.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Betti {
    /// Grades of the generators (xi_0).
    pub b0: Vec<[f64; 2]>,
    /// Grades of the relations (xi_1).
    pub b1: Vec<[f64; 2]>,
    /// Grades of the relations among the relations (xi_2).
    pub b2: Vec<[f64; 2]>,
}

/// The dimension of the module at every point of the grid of the grades of
/// its generators and relations: `values[iy *
/// xs.len() + ix]` is the dimension at `(xs[ix], ys[iy])`, which is also the
/// dimension at every `(x, y)` with `xs[ix] <= x < xs[ix + 1]` and `ys[iy] <=
/// y < ys[iy + 1]`. The module is zero below `xs[0]` or `ys[0]`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct HilbertFunction {
    /// Grid coordinates on the first axis, increasing.
    pub xs: Vec<f64>,
    /// Grid coordinates on the second axis, increasing.
    pub ys: Vec<f64>,
    /// Dimensions, row-major by `y`.
    pub values: Vec<u32>,
}

/// The distinct values, increasing (`-0.0` as `0.0`).
fn axis(values: impl Iterator<Item = f64>) -> Vec<f64> {
    let mut v: Vec<f64> = values.map(|a| a + 0.0).collect();
    v.sort_unstable_by(f64::total_cmp);
    v.dedup();
    v
}

fn index(axis: &[f64], v: f64) -> u32 {
    axis.partition_point(|&a| a < v) as u32
}

/// The columns of `m` by colexicographic grade: the grid grades in that
/// order and the permutation `order[position] = column`.
fn colex(m: &GradedMatrix, xs: &[f64], ys: &[f64]) -> (Vec<(u32, u32)>, Vec<u32>) {
    let grades: Vec<(u32, u32)> = m
        .grades
        .iter()
        .map(|g| (index(xs, g[0]), index(ys, g[1])))
        .collect();
    let mut order: Vec<u32> = (0..m.len() as u32).collect();
    order.sort_by_key(|&j| {
        let g = grades[j as usize];
        (g.1, g.0, j)
    });
    let sorted = order.iter().map(|&j| grades[j as usize]).collect();
    (sorted, order)
}

/// The minimal presentation of the homology of `firep` at its middle module.
pub fn minimal_presentation(firep: &Firep) -> Result<Presentation, Error> {
    let high = &firep.high;
    let low = &firep.low;
    let mid = low.len();
    high.check("high matrix", mid)?;
    low.check("low matrix", firep.low_rank)?;
    if mid >= NONE as usize || high.len() >= NONE as usize || firep.low_rank >= NONE as usize {
        return Err(Error::TooLarge(
            "two-parameter persistence: more than 2^32 - 2 generators".into(),
        ));
    }

    let xs = axis(high.grades.iter().chain(&low.grades).map(|g| g[0]));
    let ys = axis(high.grades.iter().chain(&low.grades).map(|g| g[1]));
    let nx = xs.len();
    let (mid_grades, mid_order) = colex(low, &xs, &ys);
    let (high_grades, high_order) = colex(high, &xs, &ys);
    let mut mid_pos = vec![0u32; mid];
    for (p, &j) in mid_order.iter().enumerate() {
        mid_pos[j as usize] = p as u32;
    }

    let sorted_column = |m: &GradedMatrix, j: u32, map: Option<&[u32]>, what: &str| {
        let mut c: Vec<u32> = match map {
            Some(map) => m
                .column(j as usize)
                .iter()
                .map(|&r| map[r as usize])
                .collect(),
            None => m.column(j as usize).to_vec(),
        };
        c.sort_unstable();
        if c.windows(2).any(|w| w[0] == w[1]) {
            return Err(Error::InvalidInput(format!(
                "{what}: column {j} lists a row more than once"
            )));
        }
        Ok(c)
    };
    let mut low_cols = Vec::with_capacity(mid);
    for &j in &mid_order {
        low_cols.push(sorted_column(low, j, None, "low matrix")?);
    }
    let mut high_cols = Vec::with_capacity(high.len());
    for (p, &j) in high_order.iter().enumerate() {
        let c = sorted_column(high, j, Some(&mid_pos), "high matrix")?;
        let g = high_grades[p];
        if c.iter().any(|&r| {
            let h = mid_grades[r as usize];
            h.0 > g.0 || h.1 > g.1
        }) {
            return Err(Error::InvalidInput(format!(
                "high matrix: a row of column {j} has a larger grade than the column"
            )));
        }
        high_cols.push(c);
    }

    // The two maps must compose to zero: everything below relies on it.
    if firep.low_rank > 0 {
        let mut image = BitTree::new(firep.low_rank);
        for (p, c) in high_cols.iter().enumerate() {
            for &r in c {
                image.add(&low_cols[r as usize]);
            }
            if image.max().is_some() {
                return Err(Error::InvalidInput(format!(
                    "two-parameter persistence: the composition of the two maps is not zero \
                     (column {} of the high matrix)",
                    high_order[p]
                )));
            }
        }
    }

    // Cancel the local pairs first: a smaller complex with the same homology.
    let chunked = chunk(mid_grades, low_cols, high_grades, high_cols);
    let mid_grades = chunked.mid_grades;
    let high_grades = chunked.high_grades;
    let mid = mid_grades.len();

    // A basis of the kernel of the low map and the minimal generators of
    // the image of the high map, both in the middle module's coordinates.
    let kernel = grid_reduce(
        chunked.low_cols,
        &mid_grades,
        firep.low_rank,
        nx,
        true,
        false,
    );
    let image_gens = match chunked.high {
        High::Sparse(cols) => grid_reduce(cols, &high_grades, mid, nx, false, true).gens,
        High::Dense(d) => grid_reduce_dense(&high_grades, mid, nx, |j, bits| d.load(j, bits)),
    };

    // Generators: the kernel's basis in colexicographic order of the grades.
    let mut gens: Vec<(u32, u32, u32)> = kernel
        .kernel
        .iter()
        .map(|&(x, j)| (mid_grades[j as usize].1, x, j))
        .collect();
    gens.sort_unstable();
    let mut row_of = vec![NONE; mid];
    for (r, g) in gens.iter().enumerate() {
        row_of[g.2 as usize] = r as u32;
    }
    let row_grades: Vec<(u32, u32)> = gens.iter().map(|g| (g.1, g.0)).collect();

    // Relations: the generators of the image written in the kernel's basis.
    // A basis vector's largest index is its own column, so the coordinates
    // are read off from the top.
    let mut relations = image_gens;
    relations.sort_unstable_by_key(|r| r.0);
    let mut acc = BitTree::new(mid);
    let mut col_grades = Vec::with_capacity(relations.len());
    let columns: Result<Vec<_>, _> = relations
        .into_iter()
        .map(|(c, snapshot)| {
            col_grades.push(high_grades[c as usize]);
            acc.add(&snapshot);
            kernel_coordinates(&mut acc, &row_of, &kernel.vectors)
        })
        .collect();
    drop(kernel);
    columns.map(|cols| minimize(xs, ys, row_grades, col_grades, cols))
}

/// Eliminate the current vector from its highest index down. A missing
/// pivot means it is outside the kernel, even if earlier pivots matched.
fn kernel_coordinates(
    acc: &mut BitTree,
    row_of: &[u32],
    vectors: &[Vec<u32>],
) -> Result<Vec<u32>, Error> {
    let mut out = Vec::new();
    while let Some(j) = acc.max() {
        let r = row_of[j as usize];
        if r == NONE {
            return Err(Error::InvalidInput(
                "two-parameter persistence: the composition of the two maps is not zero".into(),
            ));
        }
        out.push(r);
        acc.add(&vectors[j as usize]);
    }
    out.sort_unstable();
    Ok(out)
}

#[test]
fn kernel_membership_requires_all_pivots() {
    // For the row [1 1] the kernel has one basis vector (1,1).
    let mut acc = BitTree::new(2);
    let rows = [NONE, 0];
    let vectors = [vec![], vec![0, 1]];
    acc.add(&[0, 1]);
    assert_eq!(kernel_coordinates(&mut acc, &rows, &vectors).unwrap(), [0]);
    assert_eq!(acc.max(), None);
    acc.add(&[1]);
    assert_eq!(
        kernel_coordinates(&mut acc, &rows, &vectors),
        Err(Error::InvalidInput(
            "two-parameter persistence: the composition of the two maps is not zero".into(),
        ))
    );
    assert_eq!(acc.max(), Some(0));
}

/// What [`chunk`] leaves: the middle module (grades, and its columns in the
/// low map) and the high map on it.
struct Chunked {
    mid_grades: Vec<(u32, u32)>,
    low_cols: Vec<Vec<u32>>,
    high_grades: Vec<(u32, u32)>,
    high: High,
}

/// The columns of the high map after the chunk reduction.
enum High {
    /// Row lists.
    Sparse(Vec<Vec<u32>>),
    /// Few rows are left: bit vectors, made when asked for.
    Dense(DenseColumns),
}

/// The kept columns in the rows before the reduction, with what turns a
/// column into a bit vector over the kept rows: a kept row is its bit, a
/// cancelled row the bit vector of the local column that cancels it.
struct DenseColumns {
    words: usize,
    cols: Vec<Vec<u32>>,
    /// Row -> its number among the kept rows, or `NONE`.
    renumber: Vec<u32>,
    /// Row -> its line of `table`, or `NONE`.
    line: Vec<u32>,
    table: Vec<u64>,
}

impl DenseColumns {
    fn add_row(&self, q: u32, bits: &mut [u64]) {
        let l = self.line[q as usize];
        if l == NONE {
            let r = self.renumber[q as usize];
            bits[r as usize / 64] ^= 1u64 << (r % 64);
        } else {
            let s = l as usize * self.words;
            for (b, t) in bits.iter_mut().zip(&self.table[s..s + self.words]) {
                *b ^= t;
            }
        }
    }

    fn load(&self, j: usize, bits: &mut [u64]) {
        for &q in &self.cols[j] {
            self.add_row(q, bits);
        }
    }
}

/// Bit vectors are used when the kept rows fit in this many words a column
/// and the table of the local columns in `DENSE_TABLE_WORDS`.
const DENSE_WORDS: usize = 256;
const DENSE_TABLE_WORDS: usize = 1 << 25;

#[cfg(test)]
thread_local! {
    /// Tests set this to take the row-list route on small inputs too.
    pub(super) static ROW_LISTS_ONLY: core::cell::Cell<bool> = const { core::cell::Cell::new(false) };
}

fn row_lists_only() -> bool {
    #[cfg(test)]
    {
        ROW_LISTS_ONLY.with(|c| c.get())
    }
    #[cfg(not(test))]
    {
        false
    }
}

/// The chunk reduction ([21](https://topolab.ai/tda/docs/references/#fugacci-and-kerber-2019), section 3), between the
/// high and the middle module. A column of the high map whose largest row has
/// the column's grade, after the columns of that grade before it are
/// subtracted, is a local pair with that row: the two generators cancel. The
/// local rows are then cleared from the other columns by adding the local
/// columns, and the local generators are removed from both maps. Rows and
/// columns keep their order.
fn chunk(
    mid_grades: Vec<(u32, u32)>,
    low_cols: Vec<Vec<u32>>,
    high_grades: Vec<(u32, u32)>,
    mut high_cols: Vec<Vec<u32>>,
) -> Chunked {
    let mid = mid_grades.len();
    // Row -> the local column it is the largest row of.
    let mut local = vec![NONE; mid];
    let mut is_local = vec![false; high_cols.len()];
    let mut acc = BitTree::new(mid);
    let mut pairs: Vec<(u32, u32)> = Vec::new();
    for c in 0..high_cols.len() {
        let grade = high_grades[c];
        let mut loaded = false;
        loop {
            let pivot = if loaded {
                acc.max()
            } else {
                high_cols[c].last().copied()
            };
            let Some(p) = pivot else { break };
            if mid_grades[p as usize] != grade {
                break;
            }
            let k = local[p as usize];
            if k == NONE {
                local[p as usize] = c as u32;
                is_local[c] = true;
                pairs.push((p, c as u32));
                break;
            }
            if !loaded {
                acc.add(&high_cols[c]);
                loaded = true;
            }
            acc.add(&high_cols[k as usize]);
        }
        if loaded {
            acc.drain_into(&mut high_cols[c]);
        }
    }
    // The rows that stay, renumbered.
    pairs.sort_unstable();
    let mut renumber = vec![NONE; mid];
    let mut kept_mid = Vec::with_capacity(mid - pairs.len());
    let mut kept_low = Vec::with_capacity(mid - pairs.len());
    for (r, col) in low_cols.into_iter().enumerate() {
        if local[r] == NONE {
            renumber[r] = kept_mid.len() as u32;
            kept_mid.push(mid_grades[r]);
            kept_low.push(col);
        }
    }
    let words = kept_mid.len().div_ceil(64).max(1);
    let dense = words <= DENSE_WORDS
        && pairs.len().saturating_mul(words) <= DENSE_TABLE_WORDS
        && !row_lists_only();

    if dense {
        // The local columns as bit vectors over the kept rows, by increasing
        // row: the local rows below a column's own are done before it.
        let mut d = DenseColumns {
            words,
            cols: Vec::new(),
            renumber,
            line: vec![NONE; mid],
            table: vec![0u64; pairs.len() * words],
        };
        let mut bits = vec![0u64; words];
        for (l, &(p, c)) in pairs.iter().enumerate() {
            bits.fill(0);
            for &q in high_cols[c as usize].iter().filter(|&&q| q != p) {
                d.add_row(q, &mut bits);
            }
            d.table[l * words..(l + 1) * words].copy_from_slice(&bits);
            d.line[p as usize] = l as u32;
        }
        let mut kept_grades = Vec::new();
        for (c, col) in high_cols.into_iter().enumerate() {
            if !is_local[c] && !col.is_empty() {
                kept_grades.push(high_grades[c]);
                d.cols.push(col);
            }
        }
        return Chunked {
            mid_grades: kept_mid,
            low_cols: kept_low,
            high_grades: kept_grades,
            high: High::Dense(d),
        };
    }

    // Row lists. A local column is cleared first of the local rows below its
    // own (by increasing row, so that the columns it needs are done): then
    // it holds its row and rows that stay, and clearing a row from another
    // column takes one addition.
    let mut hits: Vec<u32> = Vec::new();
    let mut clear = |col: &mut Vec<u32>, own: u32, done: &[Vec<u32>], local: &[u32]| {
        hits.clear();
        hits.extend(
            col.iter()
                .copied()
                .filter(|&q| q != own && local[q as usize] != NONE),
        );
        if hits.is_empty() {
            return;
        }
        acc.add(col);
        for &q in &hits {
            acc.add(&done[local[q as usize] as usize]);
        }
        acc.drain_into(col);
    };
    for &(p, c) in &pairs {
        let mut col = core::mem::take(&mut high_cols[c as usize]);
        clear(&mut col, p, &high_cols, &local);
        high_cols[c as usize] = col;
    }
    for c in 0..high_cols.len() {
        if !is_local[c] && !high_cols[c].is_empty() {
            let mut col = core::mem::take(&mut high_cols[c]);
            clear(&mut col, NONE, &high_cols, &local);
            high_cols[c] = col;
        }
    }
    let mut kept_grades = Vec::new();
    let mut kept_high = Vec::new();
    for (c, mut col) in high_cols.into_iter().enumerate() {
        if is_local[c] || col.is_empty() {
            continue;
        }
        for r in &mut col {
            *r = renumber[*r as usize];
        }
        kept_grades.push(high_grades[c]);
        kept_high.push(col);
    }
    Chunked {
        mid_grades: kept_mid,
        low_cols: kept_low,
        high_grades: kept_grades,
        high: High::Sparse(kept_high),
    }
}

/// Cancels every relation against a generator of its own grade (the largest
/// row of a column has the column's grade if any row has), then clears the
/// cancelled generators from the relations that stay.
fn minimize(
    xs: Vec<f64>,
    ys: Vec<f64>,
    row_grades: Vec<(u32, u32)>,
    col_grades: Vec<(u32, u32)>,
    cols: Vec<Vec<u32>>,
) -> Presentation {
    let rows = row_grades.len();
    // Row -> the cancelled column whose largest row it is.
    let mut local = vec![NONE; rows];
    let mut cancelled: Vec<Vec<u32>> = Vec::new();
    let mut acc = BitTree::new(rows);
    let mut kept_cols: Vec<Vec<u32>> = Vec::new();
    let mut kept_grades: Vec<(u32, u32)> = Vec::new();
    for (c, col) in cols.into_iter().enumerate() {
        acc.add(&col);
        let mut kept: Vec<u32> = Vec::new();
        let mut is_local = false;
        while let Some(p) = acc.max() {
            let l = local[p as usize];
            if l != NONE {
                acc.add(&cancelled[l as usize]);
            } else if kept.is_empty() && row_grades[p as usize] == col_grades[c] {
                let mut stored = Vec::new();
                acc.drain_into(&mut stored);
                local[p as usize] = cancelled.len() as u32;
                cancelled.push(stored);
                is_local = true;
                break;
            } else {
                acc.toggle(p);
                kept.push(p);
            }
        }
        if !is_local && !kept.is_empty() {
            kept.reverse();
            kept_cols.push(kept);
            kept_grades.push(col_grades[c]);
        }
    }

    let mut renumber = vec![NONE; rows];
    let mut kept_rows: Vec<(u32, u32)> = Vec::new();
    for r in 0..rows {
        if local[r] == NONE {
            renumber[r] = kept_rows.len() as u32;
            kept_rows.push(row_grades[r]);
        }
    }
    let mut offsets = Vec::with_capacity(kept_cols.len() + 1);
    let mut flat = Vec::new();
    offsets.push(0u32);
    for col in &kept_cols {
        flat.extend(col.iter().map(|&r| renumber[r as usize]));
        offsets.push(flat.len() as u32);
    }
    // Keep the coordinates that a generator or a relation has: the others
    // are grades of the input at which nothing of the module changes.
    let compact = |axis: Vec<f64>,
                   coordinate: fn(&mut (u32, u32)) -> &mut u32,
                   rows: &mut [(u32, u32)],
                   cols: &mut [(u32, u32)]| {
        let mut used = vec![false; axis.len()];
        for g in rows.iter_mut().chain(cols.iter_mut()) {
            used[*coordinate(g) as usize] = true;
        }
        let mut new_index = vec![0u32; axis.len()];
        let mut kept = Vec::new();
        for (i, v) in axis.into_iter().enumerate() {
            if used[i] {
                new_index[i] = kept.len() as u32;
                kept.push(v);
            }
        }
        for g in rows.iter_mut().chain(cols.iter_mut()) {
            let c = coordinate(g);
            *c = new_index[*c as usize];
        }
        kept
    };
    let xs = compact(xs, |g| &mut g.0, &mut kept_rows, &mut kept_grades);
    let ys = compact(ys, |g| &mut g.1, &mut kept_rows, &mut kept_grades);
    Presentation {
        xs,
        ys,
        row_grades: kept_rows,
        col_grades: kept_grades,
        offsets,
        rows: flat,
    }
}

impl Presentation {
    /// A presentation from its arrays (what the accessors of the same names
    /// return), checked: axes finite and increasing, grid grades in range,
    /// relations in colexicographic order of their grades, the generators of
    /// each relation increasing, in range and of grade at most the
    /// relation's.
    pub fn from_parts(
        xs: Vec<f64>,
        ys: Vec<f64>,
        generator_grid: Vec<(u32, u32)>,
        relation_grid: Vec<(u32, u32)>,
        offsets: Vec<u32>,
        rows: Vec<u32>,
    ) -> Result<Presentation, Error> {
        let bad = |m: &str| Err(Error::InvalidInput(format!("presentation: {m}")));
        for axis in [&xs, &ys] {
            if axis.iter().any(|v| !v.is_finite()) || axis.windows(2).any(|w| w[0] >= w[1]) {
                return bad("the axes must be finite and strictly increasing");
            }
        }
        let in_grid = |g: &(u32, u32)| (g.0 as usize) < xs.len() && (g.1 as usize) < ys.len();
        if !generator_grid.iter().all(in_grid) || !relation_grid.iter().all(in_grid) {
            return bad("a grade is outside the axes");
        }
        if relation_grid
            .windows(2)
            .any(|w| (w[0].1, w[0].0) > (w[1].1, w[1].0))
        {
            return bad("the relations must be ordered by the second coordinate, then the first");
        }
        let n = relation_grid.len();
        if offsets.len() != n + 1
            || offsets[0] != 0
            || offsets.windows(2).any(|w| w[1] < w[0])
            || offsets[n] as usize != rows.len()
        {
            return bad("offsets must start at 0, not decrease and end at the number of rows");
        }
        for j in 0..n {
            let column = &rows[offsets[j] as usize..offsets[j + 1] as usize];
            if column.windows(2).any(|w| w[0] >= w[1]) {
                return bad("the generators of a relation must be strictly increasing");
            }
            for &r in column {
                let Some(g) = generator_grid.get(r as usize) else {
                    return bad("a relation lists a generator that does not exist");
                };
                if g.0 > relation_grid[j].0 || g.1 > relation_grid[j].1 {
                    return bad("a generator of a relation has a larger grade than the relation");
                }
            }
        }
        Ok(Presentation {
            xs,
            ys,
            row_grades: generator_grid,
            col_grades: relation_grid,
            offsets,
            rows,
        })
    }

    /// The distinct first coordinates of the grades, increasing.
    pub fn xs(&self) -> &[f64] {
        &self.xs
    }

    /// The distinct second coordinates of the grades, increasing.
    pub fn ys(&self) -> &[f64] {
        &self.ys
    }

    /// Grade of each generator as indices `(into xs, into ys)`.
    pub fn generator_grid(&self) -> &[(u32, u32)] {
        &self.row_grades
    }

    /// Grade of each relation as indices `(into xs, into ys)`.
    pub fn relation_grid(&self) -> &[(u32, u32)] {
        &self.col_grades
    }

    /// Grades of the relations among the relations, as indices `(into xs,
    /// into ys)`, in colexicographic order.
    pub fn second_syzygy_grid(&self) -> Vec<(u32, u32)> {
        self.second_syzygies()
    }

    /// Number of generators.
    pub fn num_generators(&self) -> usize {
        self.row_grades.len()
    }

    /// Number of relations.
    pub fn num_relations(&self) -> usize {
        self.col_grades.len()
    }

    /// The generators in relation `j`, increasing.
    pub fn relation(&self, j: usize) -> &[u32] {
        &self.rows[self.offsets[j] as usize..self.offsets[j + 1] as usize]
    }

    /// CSR offsets of the relations.
    pub fn offsets(&self) -> &[u32] {
        &self.offsets
    }

    /// The generators of every relation, end to end.
    pub fn rows(&self) -> &[u32] {
        &self.rows
    }

    fn grade(&self, g: (u32, u32)) -> [f64; 2] {
        [self.xs[g.0 as usize], self.ys[g.1 as usize]]
    }

    /// Grade `[x, y]` of each generator.
    pub fn generator_grades(&self) -> Vec<[f64; 2]> {
        self.row_grades.iter().map(|&g| self.grade(g)).collect()
    }

    /// Grade `[x, y]` of each relation.
    pub fn relation_grades(&self) -> Vec<[f64; 2]> {
        self.col_grades.iter().map(|&g| self.grade(g)).collect()
    }

    /// Grid grades of the second syzygies: a basis of the kernel of the
    /// presentation matrix (free, by Hilbert's syzygy theorem).
    fn second_syzygies(&self) -> Vec<(u32, u32)> {
        let cols: Vec<Vec<u32>> = (0..self.num_relations())
            .map(|j| self.relation(j).to_vec())
            .collect();
        let reduced = grid_reduce(
            cols,
            &self.col_grades,
            self.num_generators(),
            self.xs.len(),
            false,
            false,
        );
        let mut out: Vec<(u32, u32)> = reduced
            .kernel
            .iter()
            .map(|&(x, j)| (x, self.col_grades[j as usize].1))
            .collect();
        out.sort_unstable_by_key(|g| (g.1, g.0));
        out
    }

    /// The bigraded Betti numbers.
    pub fn betti(&self) -> Betti {
        Betti {
            b0: self.generator_grades(),
            b1: self.relation_grades(),
            b2: self
                .second_syzygies()
                .into_iter()
                .map(|g| self.grade(g))
                .collect(),
        }
    }

    /// The Hilbert function on the grid of the presentation's grades: at each
    /// point, the sum of `xi_0 - xi_1 + xi_2` over the grades below it.
    pub fn hilbert_function(&self) -> HilbertFunction {
        let nx = self.xs.len();
        let ny = self.ys.len();
        let mut d = vec![0i64; nx * ny];
        let at = |g: (u32, u32)| g.1 as usize * nx + g.0 as usize;
        for &g in &self.row_grades {
            d[at(g)] += 1;
        }
        for &g in &self.col_grades {
            d[at(g)] -= 1;
        }
        for g in self.second_syzygies() {
            d[at(g)] += 1;
        }
        for iy in 0..ny {
            for ix in 0..nx {
                let mut v = d[iy * nx + ix];
                if ix > 0 {
                    v += d[iy * nx + ix - 1];
                }
                if iy > 0 {
                    v += d[(iy - 1) * nx + ix];
                }
                if ix > 0 && iy > 0 {
                    v -= d[(iy - 1) * nx + ix - 1];
                }
                d[iy * nx + ix] = v;
            }
        }
        HilbertFunction {
            xs: self.xs.clone(),
            ys: self.ys.clone(),
            values: d.into_iter().map(|v| v as u32).collect(),
        }
    }
}

#[cfg(test)]
#[test]
fn grade_contracts() {
    let build =
        |xs, g, r, o, rows| Presentation::from_parts(xs, vec![0.], vec![g], vec![r], o, rows);
    let check = |value: Result<Presentation, Error>, reason: &str| {
        assert_eq!(
            value.unwrap_err(),
            Error::InvalidInput(format!("presentation: {reason}"))
        )
    };
    let a = (0, 0);
    for xs in [vec![0., 0.], vec![1., 0.], vec![f64::INFINITY]] {
        check(
            build(xs, a, a, vec![0, 1], vec![0]),
            "the axes must be finite and strictly increasing",
        );
    }
    for (g, r) in [(a, (1, 0)), ((0, 1), a)] {
        check(
            build(vec![0.], g, r, vec![0, 1], vec![0]),
            "a grade is outside the axes",
        );
    }
    for o in [vec![], vec![1, 1], vec![0, 2]] {
        check(
            build(vec![0.], a, a, o, vec![0]),
            "offsets must start at 0, not decrease and end at the number of rows",
        );
    }
    check(
        build(vec![0.], a, a, vec![0, 1], vec![1]),
        "a relation lists a generator that does not exist",
    );
    let one = |rows| GradedMatrix {
        grades: vec![[0., 0.]],
        offsets: vec![0, 2],
        rows,
    };
    let complex = Firep {
        high: one(vec![0, 0]),
        low: GradedMatrix {
            grades: vec![[0., 0.]],
            offsets: vec![0, 0],
            rows: vec![],
        },
        low_rank: 0,
    };
    assert_eq!(
        minimal_presentation(&complex).unwrap_err(),
        Error::InvalidInput("high matrix: column 0 lists a row more than once".into())
    );
}
