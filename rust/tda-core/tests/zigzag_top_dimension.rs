//! Independent full boundary reduction over F2, without the production reducer.
use std::collections::{BTreeMap, BTreeSet};
use topolab_tda::zigzag::zigzag_persistence;

#[derive(Clone)]
struct Cell {
    id: usize,
    dim: usize,
    value: f64,
    boundary: BTreeSet<usize>,
}
fn reduce(cells: &[Cell]) -> Vec<(usize, f64, f64)> {
    let mut pivots: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
    let mut creators = BTreeSet::new();
    let mut pairs = Vec::new();
    for (j, cell) in cells.iter().enumerate() {
        let mut col = cell.boundary.clone();
        while let Some(&p) = col.last() {
            if let Some(previous) = pivots.get(&p) {
                col = col.symmetric_difference(previous).copied().collect();
            } else {
                break;
            }
        }
        if let Some(&p) = col.last() {
            creators.remove(&p);
            if cell.value > cells[p].value {
                pairs.push((cells[p].dim, cells[p].value, cell.value));
            }
            pivots.insert(p, col);
        } else {
            creators.insert(j);
        }
    }
    for j in creators {
        pairs.push((cells[j].dim, cells[j].value, f64::INFINITY));
    }
    pairs.sort_by(|a, b| {
        a.0.cmp(&b.0)
            .then(a.1.total_cmp(&b.1))
            .then(a.2.total_cmp(&b.2))
    });
    pairs
}
fn records(cells: &[Cell]) -> Vec<f64> {
    cells
        .iter()
        .flat_map(|c| {
            [
                0.,
                c.id as f64,
                c.dim as f64,
                c.value,
                c.boundary.len() as f64,
            ]
            .into_iter()
            .chain(c.boundary.iter().map(|&x| x as f64))
        })
        .collect()
}
#[test]
fn harvested_4d_exact_reference() {
    let records: Vec<f64> = include_str!("fixtures/zigzag/h3-records.txt")
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect();
    let mut cells = Vec::new();
    let mut at = 0;
    while at < records.len() {
        let n = records[at + 4] as usize;
        cells.push(Cell {
            id: records[at + 1] as usize,
            dim: records[at + 2] as usize,
            value: records[at + 3],
            boundary: records[at + 5..at + 5 + n]
                .iter()
                .map(|&x| x as usize)
                .collect(),
        });
        at += 5 + n;
    }
    let expected = reduce(&cells);
    assert!(expected.contains(&(3, 0.7873687120010922, 0.869177109819223)));
    let output = zigzag_persistence(&records, true).unwrap();
    let mut actual: Vec<_> = output
        .values
        .unwrap()
        .chunks_exact(3)
        .map(|p| (p[0] as usize, p[1], p[2]))
        .collect();
    actual.sort_by(|a, b| {
        a.0.cmp(&b.0)
            .then(a.1.total_cmp(&b.1))
            .then(a.2.total_cmp(&b.2))
    });
    assert_eq!(actual, expected);
}
#[test]
fn top_classes_insertions_and_removals() {
    for d in [2, 3, 4, 5] {
        for filled in [false, true] {
            let full = (1usize << (d + 2)) - 1;
            let mut masks: Vec<_> = (1..=if filled { full } else { full - 1 }).collect();
            masks.sort_by_key(|m| (m.count_ones(), *m));
            let rank: BTreeMap<_, _> = masks.iter().enumerate().map(|(i, &m)| (m, i)).collect();
            let cells: Vec<_> = masks
                .iter()
                .enumerate()
                .map(|(i, &m)| Cell {
                    id: i,
                    dim: m.count_ones() as usize - 1,
                    value: i as f64,
                    boundary: if m.count_ones() == 1 {
                        BTreeSet::new()
                    } else {
                        (0..d + 2)
                            .filter(|b| m & (1 << b) != 0)
                            .map(|b| rank[&(m ^ (1 << b))])
                            .collect()
                    },
                })
                .collect();
            for removals in [false, true] {
                let mut input = records(&cells);
                if removals {
                    for c in cells.iter().rev() {
                        input.extend([1., c.id as f64, 0., 0., 0.]);
                    }
                }
                let out = zigzag_persistence(&input, false).unwrap();
                // Each prefix/suffix is reduced independently. Here H_d has at most
                // one generator, so its support determines its complete barcode.
                let mut expected = Vec::new();
                let mut start = None;
                for t in 0..if removals {
                    2 * cells.len()
                } else {
                    cells.len()
                } {
                    let n = if t < cells.len() {
                        t + 1
                    } else {
                        2 * cells.len() - t - 1
                    };
                    let alive = reduce(&cells[..n])
                        .iter()
                        .any(|p| p.0 == d && p.2.is_infinite());
                    if alive && start.is_none() {
                        start = Some(t);
                    }
                    if !alive {
                        if let Some(b) = start.take() {
                            expected.push((b as f64, t as f64));
                        }
                    }
                }
                if let Some(b) = start {
                    expected.push((b as f64, -1.));
                }
                let actual: Vec<_> = out
                    .indices
                    .chunks_exact(3)
                    .filter(|p| p[0] == d as f64)
                    .map(|p| (p[1], p[2]))
                    .collect();
                assert_eq!(actual, expected, "H{d}, removals={removals}");
            }
        }
    }
}
