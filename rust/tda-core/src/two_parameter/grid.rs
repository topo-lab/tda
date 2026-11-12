//! The bigraded reduction: kernels and minimal generating sets of a map of
//! free bigraded modules over Z/2.
//!
//! The matrix has one column per generator of the source, each with a grade
//! `(x, y)` on the grid, the columns in colexicographic order of their grades
//! (by `y`, then by `x`). For a grade `z`, the columns of grade `<= z` are
//! the map at `z`; reducing that sub-matrix from left to right, for every
//! `z`, is what Lesnick and Wright's algorithm does ("Computing minimal
//! presentations and bigraded Betti numbers of 2-parameter persistent
//! homology", SIAM J. Appl. Algebra Geom. 6, 2022, the algorithm KerBasis and its
//! variant for minimal generating sets). In
//! colexicographic order the sub-matrix at `(x, y)` is a prefix of rows of
//! `y`, each cut at `x`, so the reduced sub-matrix at `(x, y - 1)` is kept
//! and only the columns of the last `y` are reduced again; a column that
//! becomes zero at `(x, y)` is a generator of the kernel born there, and a
//! column that is not zero the first time it is reduced (at its own grade)
//! is a minimal generator of the image.
//!
//! Columns are visited lazily, as in Kerber and Rolle, "Fast minimal
//! presentations of bi-graded persistence modules", ALENEX 2021, section 4:
//! for each `x` in increasing order, a priority queue of column indices
//! starts with the columns of that `x`; when a column takes the pivot of a
//! later column, the later column enters the queue. A column is reduced
//! again only when its pivot was taken.

use super::bit_tree::BitTree;
use std::cmp::Reverse;
use std::collections::BinaryHeap;

/// No column, no row.
pub(super) const NONE: u32 = u32::MAX;

/// What [`grid_reduce`] reports.
#[derive(Debug, Default)]
pub(super) struct Reduced {
    /// The kernel's basis, in the order found: `(x, column)`. The element is
    /// born at `(x, y of the column)`; `column` is the largest index of its
    /// vector.
    pub(super) kernel: Vec<(u32, u32)>,
    /// With `track`, the kernel vectors, by column (columns increasing);
    /// empty for a column that is not the largest index of a basis element.
    pub(super) vectors: Vec<Vec<u32>>,
    /// With `gens`, the minimal generators of the image, in the order found:
    /// the column and its reduced form at its own grade.
    pub(super) gens: Vec<(u32, Vec<u32>)>,
}

/// Reduces `columns` (row indices increasing; `grades[j] = (x, y)`, sorted by
/// `(y, x)`, `x < nx`) at every grade. `track` keeps the combinations of
/// columns (the kernel vectors); `gens` records the minimal generators.
pub(super) fn grid_reduce(
    mut columns: Vec<Vec<u32>>,
    grades: &[(u32, u32)],
    rows: usize,
    nx: usize,
    track: bool,
    gens: bool,
) -> Reduced {
    let n = columns.len();
    debug_assert_eq!(grades.len(), n);
    debug_assert!(grades
        .windows(2)
        .all(|w| (w[0].1, w[0].0) <= (w[1].1, w[1].0)));
    let mut out = Reduced::default();

    // Columns by x, each list increasing.
    let mut start = vec![0u32; nx + 1];
    for g in grades {
        start[g.0 as usize + 1] += 1;
    }
    for x in 0..nx {
        start[x + 1] += start[x];
    }
    let mut by_x = vec![0u32; n];
    let mut at = start.clone();
    for (j, g) in grades.iter().enumerate() {
        by_x[at[g.0 as usize] as usize] = j as u32;
        at[g.0 as usize] += 1;
    }

    let mut pivots = vec![NONE; rows];
    // The combination of column j: empty stands for {j}.
    let mut combos: Vec<Vec<u32>> = if track {
        vec![Vec::new(); n]
    } else {
        Vec::new()
    };
    let mut acc = BitTree::new(rows);
    let mut combo = BitTree::new(if track { n } else { 1 });
    let mut queue: BinaryHeap<Reverse<u32>> = BinaryHeap::new();

    for x in 0..nx {
        let new = &by_x[start[x] as usize..start[x + 1] as usize];
        queue.extend(new.iter().map(|&j| Reverse(j)));
        while let Some(Reverse(j)) = queue.pop() {
            let ju = j as usize;
            let mut loaded = false;
            loop {
                let pivot = if loaded {
                    acc.max()
                } else {
                    columns[ju].last().copied()
                };
                let Some(p) = pivot else { break };
                let k = pivots[p as usize];
                if k != NONE && k < j {
                    if !loaded {
                        acc.add(&columns[ju]);
                        if track {
                            if combos[ju].is_empty() {
                                combo.toggle(j);
                            } else {
                                combo.add(&combos[ju]);
                            }
                        }
                        loaded = true;
                    }
                    acc.add(&columns[k as usize]);
                    if track {
                        if combos[k as usize].is_empty() {
                            combo.toggle(k);
                        } else {
                            combo.add(&combos[k as usize]);
                        }
                    }
                } else {
                    if k != NONE && k != j {
                        queue.push(Reverse(k));
                    }
                    pivots[p as usize] = j;
                    break;
                }
            }
            if loaded {
                acc.drain_into(&mut columns[ju]);
                if track {
                    combo.drain_into(&mut combos[ju]);
                }
            }
            if columns[ju].is_empty() {
                out.kernel.push((x as u32, j));
            } else if gens && grades[ju].0 as usize == x {
                out.gens.push((j, columns[ju].clone()));
            }
        }
    }

    if track {
        let mut keep = vec![false; n];
        for &(_, j) in &out.kernel {
            keep[j as usize] = true;
        }
        for (j, c) in combos.iter_mut().enumerate() {
            if !keep[j] {
                *c = Vec::new();
            } else if c.is_empty() {
                c.push(j as u32);
            }
        }
        out.vectors = combos;
    }
    out
}
