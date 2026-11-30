//! Randomised comparisons with definitions computed directly: ranks of
//! boundary matrices for the Hilbert function, and the crate's
//! one-parameter reducer on the pushed filtration for the barcodes on lines.

use super::{
    function_rips_matrix, function_rips_points, function_rips_presentation_matrix,
    function_rips_presentation_points, Bifiltration, Firep, GradedMatrix, Line,
};
use crate::persistence::{persistence_diagram, FlatComplex};
use std::collections::{BTreeSet, HashMap};

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn below(&mut self, n: u64) -> u64 {
        (self.next() >> 11) % n
    }
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// A random simplicial complex on at most 7 vertices with random monotone
/// grades on a `g x g` grid.
fn random_bifiltration(rng: &mut Rng, g: u64) -> Bifiltration {
    let n = 3 + rng.below(5);
    let mut masks: BTreeSet<(u32, u32)> = BTreeSet::new();
    for _ in 0..(2 + rng.below(6)) {
        let mut top = 0u32;
        for _ in 0..(1 + rng.below(4)) {
            top |= 1 << rng.below(n);
        }
        let mut sub = top;
        while sub != 0 {
            masks.insert((sub.count_ones() - 1, sub));
            sub = (sub - 1) & top;
        }
    }
    let cells: Vec<(u32, u32)> = masks.into_iter().collect();
    let position: HashMap<u32, u32> = cells
        .iter()
        .enumerate()
        .map(|(k, c)| (c.1, k as u32))
        .collect();
    let mut dims = Vec::new();
    let mut grades: Vec<[f64; 2]> = Vec::new();
    let mut offsets = vec![0u32];
    let mut facets = Vec::new();
    for &(d, mask) in &cells {
        let mut grade = [rng.below(g) as f64, rng.below(g) as f64];
        if d > 0 {
            for b in 0..7 {
                if mask & (1 << b) != 0 {
                    let f = position[&(mask & !(1 << b))];
                    facets.push(f);
                    grade[0] = grade[0].max(grades[f as usize][0]);
                    grade[1] = grade[1].max(grades[f as usize][1]);
                }
            }
        }
        dims.push(d as u8);
        grades.push(grade);
        offsets.push(facets.len() as u32);
    }
    Bifiltration::new(dims, grades, offsets, facets).unwrap()
}

fn rank(columns: Vec<BTreeSet<u32>>) -> usize {
    let mut pivots: HashMap<u32, BTreeSet<u32>> = HashMap::new();
    let mut rank = 0;
    for mut c in columns {
        while let Some(&p) = c.iter().next_back() {
            match pivots.get(&p) {
                Some(other) => c = c.symmetric_difference(other).copied().collect(),
                None => {
                    pivots.insert(p, c);
                    rank += 1;
                    break;
                }
            }
        }
    }
    rank
}

/// `dim H_k` of the cells of grade `<= at`.
fn betti_at(b: &Bifiltration, k: u32, at: [f64; 2]) -> usize {
    let present = |c: usize| b.grades()[c][0] <= at[0] && b.grades()[c][1] <= at[1];
    let boundary = |d: u32| -> Vec<BTreeSet<u32>> {
        (0..b.len())
            .filter(|&c| u32::from(b.dims()[c]) == d && present(c))
            .map(|c| {
                b.facets()[b.offsets()[c] as usize..b.offsets()[c + 1] as usize]
                    .iter()
                    .copied()
                    .collect()
            })
            .collect()
    };
    let cells = boundary(k).len();
    let down = if k == 0 { 0 } else { rank(boundary(k)) };
    cells - down - rank(boundary(k + 1))
}

/// The barcode of `H_k` along the line, by the one-parameter reducer on the
/// cells in the order of their pushes.
fn slice_directly(b: &Bifiltration, k: u32, line: &Line) -> Vec<[f64; 2]> {
    let push: Vec<f64> = b.grades().iter().map(|&g| line.push(g)).collect();
    let mut order: Vec<usize> = (0..b.len()).filter(|&c| push[c] < f64::INFINITY).collect();
    order.sort_by(|&p, &q| {
        push[p]
            .total_cmp(&push[q])
            .then(b.dims()[p].cmp(&b.dims()[q]))
            .then(p.cmp(&q))
    });
    let mut position = vec![u32::MAX; b.len()];
    for (i, &c) in order.iter().enumerate() {
        position[c] = i as u32;
    }
    let dims: Vec<u8> = order.iter().map(|&c| b.dims()[c]).collect();
    let values: Vec<f64> = order.iter().map(|&c| push[c]).collect();
    let mut offsets = vec![0u32];
    let mut facets = Vec::new();
    for &c in &order {
        for &f in &b.facets()[b.offsets()[c] as usize..b.offsets()[c + 1] as usize] {
            facets.push(position[f as usize]);
        }
        offsets.push(facets.len() as u32);
    }
    let view = FlatComplex::simplicial(&dims, &values, &offsets, &facets).unwrap();
    let diagram = persistence_diagram(&view, 2).unwrap();
    let mut bars: Vec<[f64; 2]> = if (k as usize) < diagram.num_dimensions() {
        diagram
            .dimension(k as usize)
            .iter()
            .map(|p| [p.birth, p.death])
            .collect()
    } else {
        Vec::new()
    };
    bars.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
    bars
}

/// The Hilbert function as a function on the plane.
fn hilbert_at(h: &super::HilbertFunction, x: f64, y: f64) -> u32 {
    let gx = h.xs.partition_point(|&a| a <= x);
    let gy = h.ys.partition_point(|&a| a <= y);
    if gx == 0 || gy == 0 {
        0
    } else {
        h.values[(gy - 1) * h.xs.len() + gx - 1]
    }
}

fn random_line(rng: &mut Rng, g: f64) -> Line {
    let point = [rng.unit() * g - 0.5, rng.unit() * g - 0.5];
    let direction = match rng.below(6) {
        0 => [1.0, 0.0],
        1 => [0.0, 1.0],
        2 => [1.0, 1.0],
        _ => [rng.unit() + 1e-3, rng.unit() + 1e-3],
    };
    // Half of the lines pass through grid points, where pushes tie.
    let point = if rng.below(2) == 0 {
        [point[0].round(), point[1].round()]
    } else {
        point
    };
    Line::new(point, direction).unwrap()
}

fn check(b: &Bifiltration, k: u32, rng: &mut Rng, span: f64, lines: usize) {
    let p = b.minimal_presentation(k).unwrap();
    // Minimal: no relation involves a generator of its own grade, and every
    // generator of a relation is below it.
    let rows = p.generator_grades();
    let cols = p.relation_grades();
    for (j, c) in cols.iter().enumerate() {
        assert!(!p.relation(j).is_empty());
        for &r in p.relation(j) {
            let g = rows[r as usize];
            assert!(g[0] <= c[0] && g[1] <= c[1] && g != *c, "relation {j}");
        }
    }
    let h = p.hilbert_function();
    let mut xs: Vec<f64> = b.grades().iter().map(|g| g[0]).collect();
    let mut ys: Vec<f64> = b.grades().iter().map(|g| g[1]).collect();
    for axis in [&mut xs, &mut ys] {
        axis.sort_by(f64::total_cmp);
        axis.dedup();
    }
    for &y in &ys {
        for &x in &xs {
            assert_eq!(
                hilbert_at(&h, x, y) as usize,
                betti_at(b, k, [x, y]),
                "Hilbert function of H_{k} at ({x}, {y})"
            );
        }
    }
    for _ in 0..lines {
        let line = random_line(rng, span);
        assert_eq!(p.slice(&line), slice_directly(b, k, &line), "{line:?}");
    }
}

#[test]
fn random_complexes_agree_with_the_definitions_by_row_lists() {
    // The same comparison on the route that large inputs take after the
    // chunk reduction (row lists instead of bit vectors).
    super::presentation::ROW_LISTS_ONLY.with(|c| c.set(true));
    let mut rng = Rng(0x0bad_cafe_dead_beef);
    for round in 0..300 {
        let g = 1 + (round % 5) as u64;
        let b = random_bifiltration(&mut rng, g);
        for k in 0..3 {
            check(&b, k, &mut rng, g as f64, 3);
        }
    }
    super::presentation::ROW_LISTS_ONLY.with(|c| c.set(false));
}

#[test]
fn random_complexes_agree_with_the_definitions() {
    let mut rng = Rng(0x2545_f491_4f6c_dd1d);
    for round in 0..600 {
        let g = 1 + (round % 5) as u64;
        let b = random_bifiltration(&mut rng, g);
        for k in 0..3 {
            check(&b, k, &mut rng, g as f64, 6);
        }
    }
}

#[test]
fn function_rips_agrees_with_the_definitions() {
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    for round in 0..40 {
        let n = 5 + round % 8;
        let points: Vec<f64> = (0..2 * n).map(|_| rng.unit()).collect();
        // A few repeated values, so that grades tie.
        let function: Vec<f64> = (0..n).map(|_| (rng.below(4) as f64) / 4.0).collect();
        let b = function_rips_points(&points, 2, &function, f64::INFINITY, 2).unwrap();
        assert_eq!(b.dims().iter().filter(|&&d| d == 0).count(), n);
        // The first coordinate of a vertex is its function value.
        let mut seen: Vec<f64> = (0..b.len())
            .filter(|&c| b.dims()[c] == 0)
            .map(|c| b.grades()[c][0])
            .collect();
        let mut want = function.clone();
        seen.sort_by(f64::total_cmp);
        want.sort_by(f64::total_cmp);
        assert_eq!(seen, want);
        for k in 0..2 {
            check(&b, k, &mut rng, 1.0, 4);
        }
    }
}

#[test]
fn a_square_that_fills_in() {
    // Four vertices and four edges at (0, 0); the diagonal at (1, 0) and the
    // two triangles at (1, 1) and (2, 0): H_1 has one generator at (0, 0),
    // killed at (1, 1) and at (2, 0).
    let dims = vec![0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2];
    let z = [0.0, 0.0];
    let grades = vec![z, z, z, z, z, z, z, z, [1.0, 0.0], [1.0, 1.0], [2.0, 0.0]];
    let offsets = vec![0, 0, 0, 0, 0, 2, 4, 6, 8, 10, 13, 16];
    // Edges 01, 12, 23, 30, 02; triangles 012 and 023.
    let facets = vec![0, 1, 1, 2, 2, 3, 3, 0, 0, 2, 4, 5, 8, 6, 7, 8];
    let b = Bifiltration::new(dims, grades, offsets, facets).unwrap();
    let p = b.minimal_presentation(1).unwrap();
    let betti = p.betti();
    assert_eq!(betti.b0, vec![[0.0, 0.0], [1.0, 0.0]]);
    assert_eq!(betti.b1, vec![[2.0, 0.0], [1.0, 1.0]]);
    assert_eq!(betti.b2, Vec::<[f64; 2]>::new());
    let s = 2f64.sqrt();
    let near = |bars: &[[f64; 2]], want: &[[f64; 2]]| {
        assert_eq!(bars.len(), want.len(), "{bars:?}");
        for (b, w) in bars.iter().zip(want) {
            let close = |a: f64, b: f64| a == b || (a - b).abs() < 1e-12;
            assert!(close(b[0], w[0]) && close(b[1], w[1]), "{bars:?}");
        }
    };
    // Along the diagonal through the origin both triangles are needed: the
    // diagonal edge and the first triangle arrive together at the push of
    // (1, 1), the second triangle at the push of (2, 0).
    let line = Line::from_angle([0.0, 0.0], 45.0).unwrap();
    near(&p.slice(&line), &[[0.0, 2.0 * s]]);
    // Along the first axis the triangle at (1, 1) never arrives. The
    // diagonal makes a second cycle at 1, and the triangle at (2, 0) kills
    // the younger of the two classes: [1, 2), and the elder never dies.
    let line = Line::from_angle([0.0, 0.0], 0.0).unwrap();
    near(&p.slice(&line), &[[0.0, f64::INFINITY], [1.0, 2.0]]);
}

#[test]
fn inputs_are_checked() {
    let m = |grades: Vec<[f64; 2]>, offsets: Vec<u32>, rows: Vec<u32>| GradedMatrix {
        grades,
        offsets,
        rows,
    };
    // A relation below its generator.
    let bad = Firep {
        high: m(vec![[0.0, 0.0]], vec![0, 1], vec![0]),
        low: m(vec![[1.0, 0.0]], vec![0, 0], vec![]),
        low_rank: 0,
    };
    assert!(super::minimal_presentation(&bad).is_err());
    // The composition is not zero: an edge as a relation on vertices that
    // are not cycles.
    let bad = Firep {
        high: m(vec![[0.0, 0.0]], vec![0, 1], vec![0]),
        low: m(vec![[0.0, 0.0]], vec![0, 1], vec![0]),
        low_rank: 1,
    };
    assert!(super::minimal_presentation(&bad).is_err());
    assert!(Line::new([0.0, 0.0], [0.0, 0.0]).is_err());
    assert!(Line::new([0.0, 0.0], [-1.0, 1.0]).is_err());
    assert!(Line::from_angle([0.0, 0.0], 91.0).is_err());
}

#[test]
fn the_pruned_function_rips_presents_the_same_module() {
    let mut rng = Rng(0x0123_4567_89ab_cdef);
    for round in 0..120 {
        let n = 4 + round % 14;
        // Every third round on a small lattice, where lengths and grades tie.
        let lattice = round % 3 == 0;
        let points: Vec<f64> = (0..2 * n)
            .map(|_| {
                if lattice {
                    rng.below(4) as f64
                } else {
                    rng.unit()
                }
            })
            .collect();
        let function: Vec<f64> = (0..n)
            .map(|_| {
                if round % 2 == 0 {
                    rng.below(3) as f64
                } else {
                    rng.unit()
                }
            })
            .collect();
        let threshold = if round % 4 == 0 { 1.5 } else { f64::INFINITY };
        let full = function_rips_points(&points, 2, &function, threshold, 3).unwrap();
        let mut matrix = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..n {
                matrix[i * n + j] = crate::rips::graph::euclidean(
                    &points[2 * j.min(i)..2 * j.min(i) + 2],
                    &points[2 * j.max(i)..2 * j.max(i) + 2],
                );
            }
        }
        let full_matrix = function_rips_matrix(&matrix, n, &function, threshold, 3).unwrap();
        assert_eq!(full.grades().len(), full_matrix.grades().len());
        for k in 0..3 {
            let want = full.minimal_presentation(k).unwrap();
            let fast =
                function_rips_presentation_points(&points, 2, &function, threshold, k).unwrap();
            let fast_matrix =
                function_rips_presentation_matrix(&matrix, n, &function, threshold, k).unwrap();
            for got in [&fast, &fast_matrix] {
                assert_eq!(got.betti(), want.betti(), "round {round} degree {k}");
                let (h, w) = (got.hilbert_function(), want.hilbert_function());
                assert_eq!(h, w);
                for _ in 0..4 {
                    let line = random_line(&mut rng, 3.0);
                    assert_eq!(got.slice(&line), want.slice(&line));
                }
            }
        }
    }
}

/// `dim H_k` of the cells `present` keeps, with the facets `facets` gives.
fn betti_of(
    cells: usize,
    dim: impl Fn(usize) -> u32,
    facets: impl Fn(usize) -> Vec<u32>,
    present: impl Fn(usize) -> bool,
    k: u32,
) -> usize {
    let boundary = |d: u32| -> Vec<BTreeSet<u32>> {
        (0..cells)
            .filter(|&c| dim(c) == d && present(c))
            .map(|c| facets(c).into_iter().collect())
            .collect()
    };
    let count = boundary(k).len();
    let down = if k == 0 { 0 } else { rank(boundary(k)) };
    count - down - rank(boundary(k + 1))
}

#[test]
fn multicritical_complexes_agree_with_the_definitions() {
    use super::MulticriticalBifiltration;
    let mut rng = Rng(0x1357_9bdf_2468_ace0);
    for round in 0..300 {
        let g = 2 + (round % 4) as u64;
        let base = random_bifiltration(&mut rng, g);
        // Up to three grades a cell, each above some grade of every facet.
        let mut grade_offsets = vec![0u32];
        let mut grades: Vec<[f64; 2]> = Vec::new();
        for c in 0..base.len() {
            let fs = &base.facets()[base.offsets()[c] as usize..base.offsets()[c + 1] as usize];
            for _ in 0..(1 + rng.below(3)) {
                let mut grade = [rng.below(g) as f64, rng.below(g) as f64];
                for &f in fs {
                    let (lo, hi) = (
                        grade_offsets[f as usize] as usize,
                        grade_offsets[f as usize + 1] as usize,
                    );
                    let h = grades[lo + rng.below((hi - lo) as u64) as usize];
                    grade = [grade[0].max(h[0]), grade[1].max(h[1])];
                }
                grades.push(grade);
            }
            grade_offsets.push(grades.len() as u32);
        }
        let b = MulticriticalBifiltration::new(
            base.dims().to_vec(),
            grade_offsets,
            grades,
            base.offsets().to_vec(),
            base.facets().to_vec(),
        )
        .unwrap();
        let present = |c: usize, at: [f64; 2]| {
            b.grades_of(c)
                .iter()
                .any(|h| h[0] <= at[0] && h[1] <= at[1])
        };
        for k in 0..3 {
            let p = b.minimal_presentation(k).unwrap();
            let h = p.hilbert_function();
            for y in 0..g {
                for x in 0..g {
                    let at = [x as f64, y as f64];
                    let want = betti_of(
                        b.len(),
                        |c| u32::from(b.dims()[c]),
                        |c| b.facets_of(c).to_vec(),
                        |c| present(c, at),
                        k,
                    );
                    assert_eq!(hilbert_at(&h, at[0], at[1]) as usize, want, "round {round}");
                }
            }
            // Along a line a cell enters at the least push of its grades.
            for _ in 0..4 {
                let line = random_line(&mut rng, g as f64);
                let entry: Vec<[f64; 2]> = (0..b.len())
                    .map(|c| {
                        let t = b
                            .grades_of(c)
                            .iter()
                            .map(|&h| line.push(h))
                            .fold(f64::INFINITY, f64::min);
                        [t, 0.0]
                    })
                    .collect();
                // The same complex as a one-parameter filtration by `t`,
                // sliced along the first axis.
                let flat = Bifiltration::new(
                    b.dims().to_vec(),
                    entry
                        .iter()
                        .map(|e| [if e[0].is_finite() { e[0] } else { 1e300 }, 0.0])
                        .collect(),
                    base.offsets().to_vec(),
                    base.facets().to_vec(),
                )
                .unwrap();
                let axis = Line::new([0.0, 0.0], [1.0, 0.0]).unwrap();
                let want: Vec<[f64; 2]> = slice_directly(&flat, k, &axis)
                    .into_iter()
                    .filter(|bar| bar[0] < 1e300)
                    .map(|bar| {
                        [
                            bar[0],
                            if bar[1] >= 1e300 {
                                f64::INFINITY
                            } else {
                                bar[1]
                            },
                        ]
                    })
                    .collect();
                assert_eq!(p.slice(&line), want, "round {round} {line:?}");
            }
        }
    }
}

#[test]
fn degree_rips_is_the_rips_complex_on_the_vertices_of_high_degree() {
    use crate::complex::Complex;
    let mut rng = Rng(0x0f1e_2d3c_4b5a_6978);
    for round in 0..25 {
        let n = 4 + round % 7;
        let lattice = round % 2 == 0;
        let points: Vec<f64> = (0..2 * n)
            .map(|_| {
                if lattice {
                    rng.below(4) as f64
                } else {
                    rng.unit()
                }
            })
            .collect();
        let dist = |i: usize, j: usize| {
            crate::rips::graph::euclidean(
                &points[2 * i.min(j)..2 * i.min(j) + 2],
                &points[2 * i.max(j)..2 * i.max(j) + 2],
            )
        };
        let mut complex = Complex::flag_from_points(&points, 2, f64::INFINITY, 2).unwrap();
        let b = super::degree_rips(&mut complex).unwrap();
        complex.prepare(true, true).unwrap();
        let cells = complex.len();
        let vertices_of = |c: usize| -> Vec<usize> {
            complex.vertices()[complex.offsets()[c] as usize..complex.offsets()[c + 1] as usize]
                .iter()
                .map(|&v| v as usize)
                .collect()
        };
        // The definition: at (-k, r), the simplices of diameter <= r whose
        // vertices each have at least k other points within r.
        let present = |c: usize, k: usize, r: f64| {
            let vs = vertices_of(c);
            vs.iter().all(|&v| {
                (0..n).filter(|&w| w != v && dist(v, w) <= r).count() >= k
                    && vs.iter().all(|&w| w == v || dist(v, w) <= r)
            })
        };
        let mut scales: Vec<f64> = vec![0.0];
        for i in 0..n {
            for j in 0..i {
                scales.push(dist(i, j));
            }
        }
        scales.sort_by(f64::total_cmp);
        scales.dedup();
        for degree in 0..2 {
            let p = b.minimal_presentation(degree).unwrap();
            let h = p.hilbert_function();
            for k in 0..n {
                for &r in &scales {
                    let want = betti_of(
                        cells,
                        |c| u32::from(complex.dims()[c]),
                        |c| {
                            if complex.dims()[c] == 0 {
                                Vec::new()
                            } else {
                                complex.facets()[complex.offsets()[c] as usize
                                    ..complex.offsets()[c + 1] as usize]
                                    .to_vec()
                            }
                        },
                        |c| present(c, k, r),
                        degree,
                    );
                    assert_eq!(
                        hilbert_at(&h, -(k as f64), r) as usize,
                        want,
                        "round {round} H_{degree} at degree {k}, scale {r}"
                    );
                }
            }
        }
    }
}

#[test]
fn the_degree_2_route_presents_the_same_module_on_spheres() {
    // Points near a 2-sphere (and an octahedron's vertices among them), so
    // that H_2 is not zero.
    let mut rng = Rng(0x7777_1234_abcd_0001);
    let mut nonzero = 0;
    for round in 0..40 {
        let n = 8 + round % 12;
        let mut points: Vec<f64> = vec![
            1.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0,
            -1.0,
        ];
        while points.len() < 3 * n {
            let v = [rng.unit() - 0.5, rng.unit() - 0.5, rng.unit() - 0.5];
            let norm = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            if norm > 0.05 {
                let r = if round % 3 == 0 {
                    1.0
                } else {
                    1.0 + 0.2 * (rng.unit() - 0.5)
                };
                points.extend(v.iter().map(|c| c / norm * r));
            }
        }
        let function: Vec<f64> = (0..n)
            .map(|_| {
                if round % 2 == 0 {
                    rng.below(3) as f64
                } else {
                    rng.unit()
                }
            })
            .collect();
        let full = function_rips_points(&points, 3, &function, f64::INFINITY, 3).unwrap();
        let want = full.minimal_presentation(2).unwrap();
        let got =
            function_rips_presentation_points(&points, 3, &function, f64::INFINITY, 2).unwrap();
        assert_eq!(got.betti(), want.betti(), "round {round}");
        assert_eq!(got.hilbert_function(), want.hilbert_function());
        for _ in 0..4 {
            let line = random_line(&mut rng, 2.0);
            assert_eq!(got.slice(&line), want.slice(&line));
        }
        nonzero += usize::from(want.num_generators() > 0);
    }
    assert!(nonzero >= 30, "{nonzero} of 40 inputs have H_2");
}

/// Barcodes from the augmented arrangement against the reduction along the
/// line, on lines through anchors and grid points (where pushes tie) and on
/// generic ones.
fn check_arrangement(
    p: &super::Presentation,
    rng: &mut Rng,
    span: f64,
    lines: usize,
) -> super::ArrangementStats {
    let a = p.arrangement().unwrap();
    let stats = a.stats();
    assert!(stats.templates <= stats.faces);
    let mut batch = Vec::new();
    for _ in 0..lines {
        let line = random_line(rng, span);
        assert_eq!(a.barcode(&line), p.slice(&line), "{line:?}");
        batch.push(line);
    }
    // Lines through each anchor, at the angles where pushes are computed
    // exactly on an integer grid.
    let xs = p.xs();
    let ys = p.ys();
    for &(ix, iy) in a.anchors().iter().take(40) {
        let point = [xs[ix as usize], ys[iy as usize]];
        for direction in [[1.0, 0.0], [0.0, 1.0], [1.0, 1.0], [1.0, 2.0], [3.0, 1.0]] {
            let line = Line::new(point, direction).unwrap();
            assert_eq!(a.barcode(&line), p.slice(&line), "{line:?}");
            batch.push(line);
        }
    }
    // The sweep through many lines finds the same faces as the scan.
    let one: Vec<usize> = batch.iter().map(|l| a.locate(l)).collect();
    assert_eq!(a.locate_many(&batch), one);
    let each: Vec<Vec<[f64; 2]>> = batch.iter().map(|l| a.barcode(l)).collect();
    assert_eq!(a.barcodes(&batch), each);
    stats
}

#[test]
fn the_arrangement_gives_the_barcodes_of_the_reduction() {
    let mut rng = Rng(0x5851_f42d_4c95_7f2d);
    let mut faces = 0;
    let mut several = 0;
    for round in 0..400 {
        let g = 2 + (round % 6) as u64;
        let b = random_bifiltration(&mut rng, g);
        for k in 0..3 {
            let p = b.minimal_presentation(k).unwrap();
            let s = check_arrangement(&p, &mut rng, g as f64, 12);
            faces += s.faces;
            several += usize::from(s.templates > 1);
        }
    }
    assert!(
        faces > 1500 && several > 150,
        "{faces} faces, {several} with several templates"
    );
}

#[test]
fn the_arrangement_of_function_rips_modules() {
    let mut rng = Rng(0x2b99_2ddf_a232_49d6);
    let (mut faces, mut templates) = (0, 0);
    for round in 0..12 {
        let n = 12 + 6 * round;
        // Points on a small integer grid with integer function values, so
        // that grades repeat and anchors line up; every other round, points
        // in general position (many more anchors).
        let points: Vec<f64> = (0..2 * n)
            .map(|_| {
                if round % 2 == 0 {
                    rng.below(8) as f64
                } else {
                    rng.unit() * 8.0
                }
            })
            .collect();
        let function: Vec<f64> = (0..n).map(|_| rng.below(6) as f64).collect();
        for k in 0..2 {
            let p =
                function_rips_presentation_points(&points, 2, &function, f64::INFINITY, k).unwrap();
            let s = check_arrangement(&p, &mut rng, 8.0, 300);
            faces += s.faces;
            templates += s.templates;
        }
    }
    assert!(
        faces > 25_000 && templates > 1000,
        "{faces} faces, {templates} templates"
    );
}

#[test]
fn vineyard_updates_keep_the_reduction() {
    use super::vine::Vine;
    let mut rng = Rng(0x7a3c_1d2e_9f80_4b15);
    let mut checked = 0;
    for round in 0..60 {
        let n = 6 + round % 10;
        let points: Vec<f64> = (0..2 * n).map(|_| rng.below(5) as f64).collect();
        let function: Vec<f64> = (0..n).map(|_| rng.below(4) as f64).collect();
        let p = function_rips_presentation_points(&points, 2, &function, f64::INFINITY, round % 2)
            .unwrap();
        let (ng, nr) = (p.num_generators(), p.num_relations());
        if ng < 2 || nr < 2 {
            continue;
        }
        let gen_grade: Vec<u32> = (0..ng as u32).collect();
        let rel_grade: Vec<u32> = (0..nr as u32).map(|j| ng as u32 + j).collect();
        let mut vine = Vine::new(
            &p,
            &gen_grade,
            &rel_grade,
            (0..ng as u32).collect(),
            (0..nr as u32).collect(),
        );
        for _ in 0..60 {
            if rng.below(2) == 0 {
                vine.swap_rows(rng.below(ng as u64 - 1) as usize);
            } else {
                vine.swap_cols(rng.below(nr as u64 - 1) as usize);
            }
            vine.check();
            checked += 1;
        }
    }
    assert!(checked > 1000, "{checked}");
}

#[test]
fn the_arrangement_keeps_exact_signs_at_extreme_scales() {
    // The same module with the axes scaled by 2^600 and 2^-400 (exact):
    // anchors and lines scale with it, and the arrangement's signs must not
    // depend on the scale.
    let mut rng = Rng(0x3c6e_f372_fe94_f82b);
    let (fx, fy) = (2f64.powi(600), 2f64.powi(-400));
    for _ in 0..60 {
        let points: Vec<f64> = (0..40).map(|_| rng.below(7) as f64).collect();
        let function: Vec<f64> = (0..20).map(|_| rng.below(5) as f64).collect();
        let p = function_rips_presentation_points(&points, 2, &function, f64::INFINITY, 1).unwrap();
        let q = super::Presentation::from_parts(
            p.xs().iter().map(|x| x * fx).collect(),
            p.ys().iter().map(|y| y * fy).collect(),
            p.generator_grid().to_vec(),
            p.relation_grid().to_vec(),
            p.offsets().to_vec(),
            p.rows().to_vec(),
        )
        .unwrap();
        let (a, b) = (p.arrangement().unwrap(), q.arrangement().unwrap());
        assert_eq!(a.stats(), b.stats());
        for _ in 0..50 {
            let line = random_line(&mut rng, 7.0);
            let (pt, d) = (line.point(), line.direction());
            let scaled = Line::new([pt[0] * fx, pt[1] * fy], [d[0] * fx, d[1] * fy]).unwrap();
            assert_eq!(b.barcode(&scaled), q.slice(&scaled), "{scaled:?}");
            assert_eq!(a.locate(&line), b.locate(&scaled));
        }
    }
}

#[test]
fn lines_outside_the_exact_range_still_get_their_barcodes() {
    let mut rng = Rng(0xa54f_f53a_5f1d_36f1);
    let points: Vec<f64> = (0..60).map(|_| rng.unit()).collect();
    let function: Vec<f64> = (0..30).map(|_| rng.below(6) as f64).collect();
    let p = function_rips_presentation_points(&points, 2, &function, f64::INFINITY, 1).unwrap();
    let a = p.arrangement().unwrap();
    let mut lines = Vec::new();
    for _ in 0..200 {
        // Nearly horizontal or vertical: the direction's tiny coordinate
        // takes the query out of the exact range, and the signs are then
        // computed in double precision.
        let tiny = 1e-300 * (1.0 + rng.unit());
        let direction = if rng.below(2) == 0 {
            [1.0, tiny]
        } else {
            [tiny, 1.0]
        };
        let line = Line::new([rng.unit() * 2.0 - 0.5, rng.unit() * 2.0 - 0.5], direction).unwrap();
        assert_eq!(a.barcode(&line), p.slice(&line), "{line:?}");
        lines.push(line);
        lines.push(random_line(&mut rng, 1.0));
    }
    let one: Vec<usize> = lines.iter().map(|l| a.locate(l)).collect();
    assert_eq!(a.locate_many(&lines), one);
}

#[test]
fn modules_without_anchors_have_one_cell() {
    // One generator and no relation, then a free module on a chain.
    for (gens, rels, offsets, rows) in [
        (vec![(0, 0)], vec![], vec![0], vec![]),
        (vec![(0, 0), (1, 1)], vec![(2, 2)], vec![0, 1], vec![1]),
    ] {
        let p = super::Presentation::from_parts(
            vec![0.0, 1.0, 2.0],
            vec![0.0, 1.0, 2.0],
            gens,
            rels,
            offsets,
            rows,
        )
        .unwrap();
        let a = p.arrangement().unwrap();
        assert_eq!(a.stats().anchors, 0);
        assert_eq!(a.stats().faces, 1);
        for line in [
            Line::new([0.0, 0.0], [1.0, 1.0]).unwrap(),
            Line::new([0.0, 5.0], [1.0, 0.0]).unwrap(),
            Line::new([1.5, 0.0], [0.0, 1.0]).unwrap(),
        ] {
            assert_eq!(a.barcode(&line), p.slice(&line));
        }
    }
}

/// Betti numbers and Hilbert function compared on a common grid.
fn same_module(a: &super::Presentation, b: &super::Presentation) {
    let (ba, bb) = (a.betti(), b.betti());
    assert_eq!(ba, bb, "Betti numbers");
    let (ha, hb) = (a.hilbert_function(), b.hilbert_function());
    assert_eq!(ha, hb, "Hilbert function");
}

#[test]
fn coarsening_a_presentation_is_coarsening_the_bifiltration() {
    let mut rng = Rng(0x6a09_e667_f3bc_c908);
    for round in 0..300 {
        let g = 3 + (round % 5) as u64;
        let b = random_bifiltration(&mut rng, g);
        // A random grid of integers ending at g - 1 on each axis.
        let grid = |rng: &mut Rng| -> Vec<f64> {
            let mut v: Vec<f64> = (0..g - 1)
                .filter(|_| rng.below(2) == 0)
                .map(|x| x as f64)
                .collect();
            v.push((g - 1) as f64);
            v
        };
        let (gx, gy) = (grid(&mut rng), grid(&mut rng));
        let up = |grid: &[f64], v: f64| grid[grid.partition_point(|&w| w < v)];
        let rounded = Bifiltration::new(
            b.dims().to_vec(),
            b.grades()
                .iter()
                .map(|c| [up(&gx, c[0]), up(&gy, c[1])])
                .collect(),
            b.offsets().to_vec(),
            b.facets().to_vec(),
        )
        .unwrap();
        for k in 0..3 {
            let p = b.minimal_presentation(k).unwrap();
            let want = rounded.minimal_presentation(k).unwrap();
            same_module(&p.coarsen(&gx, &gy).unwrap(), &want);
            // An empty grid keeps that axis.
            let only_x = Bifiltration::new(
                b.dims().to_vec(),
                b.grades().iter().map(|c| [up(&gx, c[0]), c[1]]).collect(),
                b.offsets().to_vec(),
                b.facets().to_vec(),
            )
            .unwrap();
            same_module(
                &p.coarsen(&gx, &[]).unwrap(),
                &only_x.minimal_presentation(k).unwrap(),
            );
            // The presentation's own axes as the grid change nothing.
            same_module(&p.coarsen(p.xs(), p.ys()).unwrap(), &p);
        }
    }
}

#[test]
fn coarsening_checks_its_grid() {
    let p = super::Presentation::from_parts(
        vec![0.0, 1.0],
        vec![0.0, 2.0],
        vec![(0, 0)],
        vec![(1, 1)],
        vec![0, 1],
        vec![0],
    )
    .unwrap();
    assert!(
        p.coarsen(&[0.5], &[]).is_err(),
        "grid below the largest grade"
    );
    assert!(p.coarsen(&[1.0, 0.5], &[]).is_err(), "not increasing");
    assert!(p.coarsen(&[f64::NAN, 1.0], &[]).is_err(), "not finite");
    let q = p.coarsen(&[1.0], &[2.0]).unwrap();
    // Both grades rounded to (1, 2): the relation kills its generator there.
    assert_eq!(q.num_generators(), 0);
    assert_eq!(
        super::uniform_grid(0.0, 10.0, 3).unwrap(),
        vec![10.0 / 3.0, 20.0 / 3.0, 10.0]
    );
    assert_eq!(super::uniform_grid(2.0, 2.0, 4).unwrap(), vec![2.0]);
    assert!(super::uniform_grid(1.0, 0.0, 2).is_err());
    assert!(super::uniform_grid(0.0, 1.0, 0).is_err());
    // Bins: an axis with at most that many grades is kept; otherwise RIVET's grid.
    let r = super::Presentation::from_parts(
        vec![0.0, 1.0, 2.0, 3.0],
        vec![0.0, 1.0],
        vec![(0, 0), (1, 0), (2, 0)],
        vec![(3, 1)],
        vec![0, 2],
        vec![0, 2],
    )
    .unwrap();
    assert_eq!(r.coarsen_bins(4, 4, None, None).unwrap().xs(), r.xs());
    let c = r.coarsen_bins(2, 0, None, None).unwrap();
    assert_eq!(c.xs(), &[1.5, 3.0]);
    assert_eq!(
        c.generator_grades(),
        vec![[1.5, 0.0], [1.5, 0.0], [3.0, 0.0]]
    );
    assert!(
        r.coarsen_bins(2, 0, Some([0.0, 2.0]), None).is_err(),
        "range below a grade"
    );
}

#[test]
#[ignore]
fn arrangement_sizes() {
    let mut rng = Rng(0x1111_2222_3333_4444);
    let sizes: Vec<(usize, u64, u32)> = std::env::var("SIZES")
        .unwrap_or("150:12:1,300:16:1,600:20:1,300:16:0".into())
        .split(',')
        .map(|t| {
            let v: Vec<&str> = t.split(':').collect();
            (
                v[0].parse().unwrap(),
                v[1].parse().unwrap(),
                v[2].parse().unwrap(),
            )
        })
        .collect();
    for &(n, levels, k) in &sizes {
        let points: Vec<f64> = (0..2 * n).map(|_| rng.unit()).collect();
        let function: Vec<f64> = (0..n).map(|_| rng.below(levels) as f64).collect();
        let p = function_rips_presentation_points(&points, 2, &function, f64::INFINITY, k).unwrap();
        let t = std::time::Instant::now();
        let a = p.arrangement().unwrap();
        let built = t.elapsed();
        let lines: Vec<Line> = (0..2000).map(|_| random_line(&mut rng, 1.0)).collect();
        let t = std::time::Instant::now();
        let got: Vec<Vec<[f64; 2]>> = lines.iter().map(|l| a.barcode(l)).collect();
        let queried = t.elapsed();
        let t = std::time::Instant::now();
        let want: Vec<Vec<[f64; 2]>> = lines.iter().map(|l| p.slice(l)).collect();
        let sliced = t.elapsed();
        let t = std::time::Instant::now();
        let cells: Vec<usize> = lines.iter().map(|l| a.locate(l)).collect();
        let scanned = t.elapsed();
        let t = std::time::Instant::now();
        assert_eq!(a.locate_many(&lines), cells);
        println!("  2000 locates: scan {scanned:?}, sweep {:?}", t.elapsed());
        assert_eq!(got, want);
        println!(
            "n {n} k {k}: {} gens {} rels, {:?}, built {built:?}, 2000 queries {queried:?}, 2000 slices {sliced:?}",
            p.num_generators(),
            p.num_relations(),
            a.stats()
        );
    }
}
