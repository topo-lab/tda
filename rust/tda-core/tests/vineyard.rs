//! Persistence vineyards, `topolab_tda::vineyard`: the decomposition D = R U
//! over Z/2 under transpositions of adjacent cells, and the vines of a
//! homotopy through frames of values (Cohen-Steiner, Edelsbrunner and
//! Morozov, SoCG 2006).
//!
//! ORACLES
//!  * The crate's from-scratch reducer (`topolab_tda::persistence`, homology
//!    and cohomology) on the complex put in the current order: the pairing
//!    of an order is unique, so the maintained one must be that one, cell
//!    for cell. Compared after EVERY transposition.
//!  * The definition: R reduced with every lowest entry where the
//!    decomposition says it is, U upper triangular with a unit diagonal
//!    within one dimension, and D = R U recomputed column by column from
//!    the stored boundary. Checked after every transposition.
//!  * The paper's case list: a classifier written here from the paper
//!    (Section 3), on the public accessors only, names the case of a
//!    transposition before it is made and says whether the pairing must
//!    switch.
//!  * For the vines, the diagrams of `Complex::from_flat` +
//!    `persistence_diagram_auto` on the same complex valued at a frame or
//!    at an interpolated time between two frames.
//!
//! FAILURE LIST, written before the code. "how" names the test that catches it.
//!  V1  a case of the paper mishandled (a lowest entry not updated, the
//!      wrong column taking the other, the fused form of 2.1.2 or 3.1
//!      leaving the wrong contents) ................ random_transpositions,
//!                                                    hand_cases
//!  V2  a case never exercised by the random tests, so that V1 passes by
//!      luck ........................ random_transpositions (every case of
//!                                    the classifier must occur)
//!  V3  the pairing changes when the paper says it does not, or the
//!      reverse; the essential sub-case of case 1 (a class without a death
//!      exchanges its creator) ........ random_transpositions, hand_cases
//!  V4  the invariants decay without the pairing showing it yet (U not
//!      triangular, D != R U) ................... check_invariants, always
//!  V5  a facet transposed with its cell, a position past the end: refused,
//!      and the decomposition unchanged ................. refused_transpositions
//!  V6  general cell complexes (cubical cells), not only simplices
//!      ........................................... random_cubical_transpositions
//!  V7  the homotopy transposes a wrong set of pairs or stops early: the
//!      order at the end of a frame is not the stable sort by its values
//!      ................................................. homotopy_orders
//!  V8  ties: equal values at a frame, lines that meet at an endpoint,
//!      many lines through one point, identical lines; a facet level with
//!      its cell ................. homotopy_orders, vines_match_diagrams
//!                                (values from small integer sets)
//!  V9  the vines are not the diagrams: at a frame, or at a time inside a
//!      frame, the vines' points are not the diagram of the interpolated
//!      values ........................................ vines_match_diagrams
//!  V10 a vine jumps at a switch (takes the wrong one of the two cells), or
//!      its breakpoints are out of time order, or its dimension changes
//!      ................................................ vines_are_continuous
//!  V11 the vines' order or the min_persistence filter ...... vine_order_and_filter
//!  V12 the simplicial entry point: cells not reported as input indices,
//!      the order at time 0 not the documented one, a bad frame accepted
//!      ................................ simplicial_entry, simplicial_errors
//!  V13 degenerate sizes: no cell, one cell, no frame ............. small_inputs

mod common;

use std::collections::BTreeMap;

use common::Rng;
use topolab_tda::complex::{cubical_cells, Complex};
use topolab_tda::persistence::{
    persistence_diagram, persistence_diagram_auto, persistence_diagram_cohomology, CubicalView,
    FilteredCells, FlatComplex,
};
use topolab_tda::vineyard::{
    simplicial_vineyard, vineyard, vineyard_with, Decomposition, RepresentativesRequest, Role,
    Transposition, Vineyard, VineyardRepresentatives,
};
use topolab_tda::Error;

const NONE: u32 = u32::MAX;

/// Owned arrays of a filtered complex in a filtration order.
#[derive(Clone, Debug)]
struct Cells {
    dims: Vec<u8>,
    values: Vec<f64>,
    offsets: Vec<u32>,
    facets: Vec<u32>,
}

impl Cells {
    fn view(&self) -> FlatComplex<'_> {
        FlatComplex::cellular(&self.dims, &self.values, &self.offsets, &self.facets).unwrap()
    }
    fn len(&self) -> usize {
        self.dims.len()
    }
    fn of<C: FilteredCells + ?Sized>(cx: &C) -> Cells {
        let mut c = Cells {
            dims: Vec::new(),
            values: Vec::new(),
            offsets: vec![0],
            facets: Vec::new(),
        };
        let mut buf = Vec::new();
        for k in 0..cx.num_cells() {
            c.dims.push(cx.dimension(k) as u8);
            c.values.push(cx.value(k));
            if cx.dimension(k) > 0 {
                c.facets.extend_from_slice(cx.facets(k, &mut buf));
            }
            c.offsets.push(c.facets.len() as u32);
        }
        c
    }
}

/// A random closed simplicial complex (up to `max_vertices` vertices,
/// dimension up to 3) as flat input arrays, in a shuffled order.
fn random_simplices(rng: &mut Rng, max_vertices: usize) -> Vec<Vec<i32>> {
    let nv = rng.range(2, max_vertices);
    let top = rng.range(1, 3);
    let mut faces: Vec<Vec<i32>> = (0..nv as i32).map(|v| vec![v]).collect();
    for _ in 0..rng.range(2, 3 * nv) {
        let size = rng.range(2, (top + 1).min(nv));
        let mut s: Vec<i32> = Vec::new();
        while s.len() < size {
            let v = rng.range(0, nv - 1) as i32;
            if !s.contains(&v) {
                s.push(v);
            }
        }
        s.sort_unstable();
        for mask in 1u32..(1 << s.len()) {
            faces.push(
                (0..s.len())
                    .filter(|&i| mask & (1 << i) != 0)
                    .map(|i| s[i])
                    .collect(),
            );
        }
    }
    faces.sort();
    faces.dedup();
    for i in (1..faces.len()).rev() {
        faces.swap(i, rng.range(0, i));
    }
    faces
}

/// Random monotone values on `faces`: each simplex the largest of its
/// vertices' values plus a non-negative bump, all from `draw`.
fn random_values(
    rng: &mut Rng,
    faces: &[Vec<i32>],
    draw: &mut dyn FnMut(&mut Rng) -> f64,
) -> Vec<f64> {
    let by_face: BTreeMap<&[i32], usize> =
        faces.iter().enumerate().map(|(i, f)| (&f[..], i)).collect();
    let mut order: Vec<usize> = (0..faces.len()).collect();
    order.sort_by_key(|&i| faces[i].len());
    let mut values = vec![0.0; faces.len()];
    for i in order {
        let f = &faces[i];
        let mut v = draw(rng);
        for drop in 0..f.len() {
            if f.len() == 1 {
                break;
            }
            let facet: Vec<i32> = f
                .iter()
                .enumerate()
                .filter(|&(j, _)| j != drop)
                .map(|(_, &x)| x)
                .collect();
            v = v.max(values[by_face[&facet[..]]]);
        }
        values[i] = v;
    }
    values
}

fn flat(faces: &[Vec<i32>]) -> (Vec<i32>, Vec<u32>) {
    let (mut vertices, mut offsets) = (Vec::new(), vec![0u32]);
    for f in faces {
        vertices.extend_from_slice(f);
        offsets.push(vertices.len() as u32);
    }
    (vertices, offsets)
}

/// The complex in the documented order of `values`.
fn ordered(faces: &[Vec<i32>], values: &[f64]) -> Cells {
    let (v, o) = flat(faces);
    let mut complex = Complex::from_flat(&v, &o, values).unwrap();
    let view = FlatComplex::from_complex(&mut complex).unwrap();
    Cells::of(&view)
}

/// The pairing of the decomposition as `partner[cell]` (`NONE` for an
/// essential creator), with every cell's role checked against its
/// partner's.
fn pairing(dec: &Decomposition) -> Vec<u32> {
    let n = dec.num_cells();
    let mut partner = vec![NONE; n as usize];
    for c in 0..n {
        match dec.role(c) {
            Role::Creator { death: Some(d) } => {
                assert_eq!(dec.role(d), Role::Destroyer { birth: c }, "cell {c}");
                partner[c as usize] = d;
            }
            Role::Creator { death: None } => {}
            Role::Destroyer { birth } => {
                assert_eq!(
                    dec.role(birth),
                    Role::Creator { death: Some(c) },
                    "cell {c}"
                );
                partner[c as usize] = birth;
            }
        }
    }
    partner
}

/// The pairing of the current order by the from-scratch reducer over `Z/coeff`:
/// the complex rebuilt in that order from `orig`'s stored facets (keeping
/// their alternating-sign order), valued by position so that no pair has
/// length zero.
fn oracle_pairing_with(dec: &Decomposition, orig: &Cells, coeff: i32) -> Vec<u32> {
    let n = dec.num_cells() as usize;
    let mut c = Cells {
        dims: Vec::new(),
        values: Vec::new(),
        offsets: vec![0],
        facets: Vec::new(),
    };
    for p in 0..n as u32 {
        let cell = dec.cell_at(p);
        c.dims.push(dec.dimension(cell) as u8);
        c.values.push(f64::from(p));
        let (a, b) = (
            orig.offsets[cell as usize] as usize,
            orig.offsets[cell as usize + 1] as usize,
        );
        let facets: Vec<u32> = orig.facets[a..b].iter().map(|&f| dec.position(f)).collect();
        if dec.dimension(cell) == 1 && facets.is_empty() {
            // A loop: the reducer wants its vertex twice. Not generated here.
            unreachable!();
        }
        c.facets.extend_from_slice(&facets);
        c.offsets.push(c.facets.len() as u32);
    }
    let view = c.view();
    let h = persistence_diagram(&view, coeff).unwrap();
    let co = persistence_diagram_cohomology(&view, coeff).unwrap();
    let mut partner = vec![NONE; n];
    let mut seen = 0usize;
    for (dg, check) in [(&h, false), (&co, true)] {
        for p in dg.pairs() {
            let b = dec.cell_at(p.birth_cell);
            let d = p.death_cell.map_or(NONE, |d| dec.cell_at(d));
            if check {
                assert_eq!(partner[b as usize], d, "homology and cohomology disagree");
            } else {
                partner[b as usize] = d;
                if d != NONE {
                    partner[d as usize] = b;
                    seen += 1;
                }
                seen += 1;
            }
        }
    }
    assert_eq!(seen, n, "the reducer's pairs do not cover the cells");
    partner
}

/// The pairing of the current order by the from-scratch reducer over Z/2.
fn oracle_pairing(dec: &Decomposition) -> Vec<u32> {
    let n = dec.num_cells() as usize;
    let mut c = Cells {
        dims: Vec::new(),
        values: Vec::new(),
        offsets: vec![0],
        facets: Vec::new(),
    };
    for p in 0..n as u32 {
        let cell = dec.cell_at(p);
        c.dims.push(dec.dimension(cell) as u8);
        c.values.push(f64::from(p));
        let mut facets: Vec<u32> = dec
            .boundary(cell)
            .iter()
            .map(|&f| dec.position(f))
            .collect();
        if dec.dimension(cell) == 1 && facets.is_empty() {
            // A loop: the reducer wants its vertex twice. Not generated here.
            unreachable!();
        }
        facets.sort_unstable();
        c.facets.extend_from_slice(&facets);
        c.offsets.push(c.facets.len() as u32);
    }
    let view = c.view();
    let h = persistence_diagram(&view, 2).unwrap();
    let co = persistence_diagram_cohomology(&view, 2).unwrap();
    let mut partner = vec![NONE; n];
    let mut seen = 0usize;
    for (dg, check) in [(&h, false), (&co, true)] {
        for p in dg.pairs() {
            let b = dec.cell_at(p.birth_cell);
            let d = p.death_cell.map_or(NONE, |d| dec.cell_at(d));
            if check {
                assert_eq!(partner[b as usize], d, "homology and cohomology disagree");
            } else {
                partner[b as usize] = d;
                if d != NONE {
                    partner[d as usize] = b;
                    seen += 1;
                }
                seen += 1;
            }
        }
    }
    assert_eq!(seen, n, "the reducer's pairs do not cover the cells");
    partner
}

fn xor(a: &mut Vec<u32>, b: &[u32]) {
    for &x in b {
        match a.iter().position(|&y| y == x) {
            Some(i) => {
                a.swap_remove(i);
            }
            None => a.push(x),
        }
    }
}

/// R reduced with the lowest entries where the roles say, U invertible upper
/// triangular within a dimension (the row of a cell that creates a class
/// the unit row), D = R U over Z/p, the order a filtration order; and the
/// decomposition's own check of what it keeps beside the matrices.
fn check_invariants(dec: &Decomposition, ctx: &str) {
    dec.validate().unwrap_or_else(|e| panic!("{ctx}: {e}"));
    let n = dec.num_cells();
    let p = u64::from(dec.coeff());
    let mut lowest_of = BTreeMap::new();
    // Column j of R U, as the rows (c, U[c, j]) of U that have j.
    let mut rows_with: Vec<Vec<(u32, u64)>> = vec![Vec::new(); n as usize];
    for c in 0..n {
        assert_eq!(
            dec.cell_at(dec.position(c)),
            c,
            "{ctx}: order and positions disagree"
        );
        for &f in dec.boundary(c) {
            assert!(
                dec.position(f) < dec.position(c),
                "{ctx}: facet {f} after cell {c}"
            );
        }
        let r = dec.r_column(c);
        let u = dec.u_row(c);
        assert!(
            r.windows(2).all(|w| w[0] < w[1]),
            "{ctx}: R column {c} not sorted"
        );
        assert!(
            u.windows(2).all(|w| w[0] < w[1]),
            "{ctx}: U row {c} not sorted"
        );
        assert_eq!(
            r.is_empty(),
            u.is_empty(),
            "{ctx}: cell {c}: a row of U goes with a nonzero column of R"
        );
        if !u.is_empty() {
            assert!(u.contains(&c), "{ctx}: U row {c} lacks its diagonal");
        }
        let uc = dec.u_coefs(c);
        for (idx, &x) in u.iter().enumerate() {
            assert_eq!(
                dec.dimension(x),
                dec.dimension(c),
                "{ctx}: U row {c} mixes dimensions"
            );
            assert!(
                dec.position(x) >= dec.position(c),
                "{ctx}: U is not upper triangular at row {c} (column {x})"
            );
            let coef = uc.map_or(1u64, |v| u64::from(v[idx]));
            assert!(coef > 0 && coef < p, "{ctx}: U[{c}, {x}] = {coef} mod {p}");
            rows_with[x as usize].push((c, coef));
        }
        let low = r.iter().copied().max_by_key(|&x| dec.position(x));
        match (low, dec.role(c)) {
            (None, Role::Creator { .. }) => {}
            (Some(l), Role::Destroyer { birth }) => {
                assert_eq!(l, birth, "{ctx}: the lowest entry of column {c}");
                assert!(
                    lowest_of.insert(l, c).is_none(),
                    "{ctx}: R is not reduced: two columns end at {l}"
                );
            }
            (low, role) => panic!("{ctx}: column {c} ends at {low:?} but its role is {role:?}"),
        }
    }
    if p == 2 {
        for j in 0..n {
            let mut ru: Vec<u32> = Vec::new();
            for &(c, _) in &rows_with[j as usize] {
                xor(&mut ru, dec.r_column(c));
            }
            ru.sort_unstable();
            assert_eq!(ru, dec.boundary(j), "{ctx}: D != R U at column {j}");
        }
    } else {
        for j in 0..n {
            let mut acc: BTreeMap<u32, u64> = BTreeMap::new();
            for &(c, u_cj) in &rows_with[j as usize] {
                let rc = dec.r_coefs(c).unwrap();
                for (&row, &r_rc) in dec.r_column(c).iter().zip(rc) {
                    let e = acc.entry(row).or_insert(0);
                    *e = (*e + u64::from(r_rc) * u_cj) % p;
                }
            }
            let ru: Vec<(u32, u32)> = acc
                .into_iter()
                .filter(|&(_, v)| v != 0)
                .map(|(k, v)| (k, v as u32))
                .collect();
            let want: Vec<(u32, u32)> = dec
                .boundary(j)
                .iter()
                .copied()
                .zip(dec.boundary_coefs(j).unwrap().iter().copied())
                .collect();
            assert_eq!(ru, want, "{ctx}: D != R U at column {j} mod {p}");
        }
    }
}

/// The paper's case of the transposition at position `i`, read off the
/// decomposition before it, and whether the pairing must switch.
fn paper_case(dec: &Decomposition, i: u32) -> (&'static str, bool) {
    let (a, b) = (dec.cell_at(i), dec.cell_at(i + 1));
    if dec.dimension(a) != dec.dimension(b) {
        return ("dimensions differ", false);
    }
    // U[a, b]; the row of a cell that creates a class is the unit row.
    let linked = dec.u_row(a).contains(&b);
    let lowest = |c: u32| match dec.role(c) {
        Role::Destroyer { birth } => Some(dec.position(birth)),
        Role::Creator { .. } => None,
    };
    let killer = |c: u32| match dec.role(c) {
        Role::Creator { death } => death,
        Role::Destroyer { .. } => None,
    };
    match (lowest(a), lowest(b)) {
        (None, None) => match (killer(a), killer(b)) {
            (Some(k), Some(l)) if dec.r_column(l).contains(&a) => {
                if dec.position(k) < dec.position(l) {
                    ("1.1.1", false)
                } else {
                    ("1.1.2", true)
                }
            }
            (None, Some(l)) if dec.r_column(l).contains(&a) => ("1 essential", true),
            _ => ("1.2", false),
        },
        (Some(la), Some(lb)) => match (linked, la < lb) {
            (true, true) => ("2.1.1", false),
            (true, false) => ("2.1.2", true),
            (false, _) => ("2.2", false),
        },
        (Some(_), None) => {
            if linked {
                ("3.1", true)
            } else {
                ("3.2", false)
            }
        }
        // The row of a is the unit row: U[a, b] = 0, as the paper sets it.
        (None, Some(_)) => ("4", false),
    }
}

const CASES: [&str; 11] = [
    "dimensions differ",
    "1.1.1",
    "1.1.2",
    "1 essential",
    "1.2",
    "2.1.1",
    "2.1.2",
    "2.2",
    "3.1",
    "3.2",
    "4",
];

fn valid(dec: &Decomposition, i: u32) -> bool {
    let (a, b) = (dec.cell_at(i), dec.cell_at(i + 1));
    !dec.boundary(b).contains(&a)
}

/// Makes the transposition at `i` and checks everything.
fn step(dec: &mut Decomposition, i: u32, counts: &mut BTreeMap<&'static str, u32>, ctx: &str) {
    let (case, switches) = paper_case(dec, i);
    let before = pairing(dec);
    let outcome = dec.transpose(i).unwrap_or_else(|e| panic!("{ctx}: {e}"));
    *counts.entry(case).or_default() += 1;
    check_invariants(dec, &format!("{ctx}, case {case}"));
    let after = pairing(dec);
    assert_eq!(
        after,
        oracle_pairing(dec),
        "{ctx}, case {case}: not the reducer's pairing"
    );
    assert_eq!(
        outcome == Transposition::Switched,
        switches,
        "{ctx}: case {case} reported {outcome:?}"
    );
    assert_eq!(
        before != after,
        switches,
        "{ctx}: case {case}, pairing change"
    );
    if switches {
        // The two cells exchange roles; nothing else changes.
        let (b, a) = (dec.cell_at(i), dec.cell_at(i + 1));
        let mut expect = before.clone();
        expect.swap(a as usize, b as usize);
        for x in [before[a as usize], before[b as usize]] {
            if x != NONE {
                expect[x as usize] = if expect[x as usize] == a { b } else { a };
            }
        }
        assert_eq!(
            after, expect,
            "{ctx}: case {case} is not an exchange of roles"
        );
    }
}

#[test]
fn random_transpositions() {
    let mut rng = Rng(0x71e5_2026_1113);
    let mut counts = BTreeMap::new();
    for case in 0..300 {
        let faces = random_simplices(&mut rng, 9);
        let values = random_values(&mut rng, &faces, &mut |r| r.f64());
        let cells = ordered(&faces, &values);
        let mut dec = Decomposition::new(&cells.view(), 2).unwrap();
        check_invariants(&dec, &format!("case {case}, initial"));
        assert_eq!(pairing(&dec), oracle_pairing(&dec), "case {case}, initial");
        let n = cells.len() as u32;
        if n < 2 {
            continue;
        }
        let mut made = 0;
        for _ in 0..2000 {
            let i = rng.below(u64::from(n - 1)) as u32;
            if !valid(&dec, i) {
                continue;
            }
            step(
                &mut dec,
                i,
                &mut counts,
                &format!("case {case}, step {made}"),
            );
            made += 1;
            if made == 250 {
                break;
            }
        }
    }
    for case in CASES {
        assert!(
            counts.get(case).copied().unwrap_or(0) >= 20,
            "case {case} occurred {:?} times: {counts:?}",
            counts.get(case)
        );
    }
}

#[test]
fn random_cubical_transpositions() {
    let mut rng = Rng(0x0c0b_1ca1);
    let mut counts = BTreeMap::new();
    for case in 0..40 {
        let shape: Vec<usize> = (0..rng.range(1, 3)).map(|_| rng.range(1, 3)).collect();
        let total: usize = shape.iter().product();
        let values: Vec<f64> = (0..total).map(|_| rng.below(6) as f64).collect();
        let grid = cubical_cells(&shape, &values).unwrap();
        let view = CubicalView::new(&shape, &grid).unwrap();
        let mut dec = Decomposition::new(&view, 2).unwrap();
        check_invariants(&dec, &format!("grid {case}, initial"));
        assert_eq!(pairing(&dec), oracle_pairing(&dec), "grid {case}, initial");
        let n = dec.num_cells();
        let mut made = 0;
        for _ in 0..1500 {
            let i = rng.below(u64::from(n - 1)) as u32;
            if !valid(&dec, i) {
                continue;
            }
            step(
                &mut dec,
                i,
                &mut counts,
                &format!("grid {case}, step {made}"),
            );
            made += 1;
            if made == 200 {
                break;
            }
        }
    }
    assert!(counts.len() >= 8, "few cases on grids: {counts:?}");
}

/// The triangle [0, 1, 2] and its faces, in the given order of names.
fn triangle(order: &[&str]) -> Cells {
    let boundary = |s: &str| -> Vec<&str> {
        match s {
            "01" => vec!["0", "1"],
            "02" => vec!["0", "2"],
            "12" => vec!["1", "2"],
            "012" => vec!["01", "02", "12"],
            _ => vec![],
        }
    };
    let mut c = Cells {
        dims: Vec::new(),
        values: Vec::new(),
        offsets: vec![0],
        facets: Vec::new(),
    };
    for (k, s) in order.iter().enumerate() {
        c.dims.push(s.len() as u8 - 1);
        c.values.push(k as f64);
        for f in boundary(s) {
            c.facets
                .push(order.iter().position(|x| *x == f).expect("closed") as u32);
        }
        c.offsets.push(c.facets.len() as u32);
    }
    c
}

/// Transposes the cells named `a` and `b` (adjacent, `a` first) and returns
/// the outcome with the pairing after, as names.
fn hand(order: &[&str], a: &str, b: &str, case: &str) -> (Transposition, Vec<(String, String)>) {
    let cells = triangle(order);
    let mut dec = Decomposition::new(&cells.view(), 2).unwrap();
    let i = order.iter().position(|x| *x == a).unwrap() as u32;
    assert_eq!(order[i as usize + 1], b);
    let (found, switches) = paper_case(&dec, i);
    assert_eq!(found, case, "{order:?}");
    let mut counts = BTreeMap::new();
    // `step` compares with the reducer and checks the outcome reported.
    step(&mut dec, i, &mut counts, &format!("{order:?} {a}<->{b}"));
    let mut pairs = Vec::new();
    for c in 0..dec.num_cells() {
        if let Role::Creator { death } = dec.role(c) {
            pairs.push((
                order[c as usize].to_string(),
                death.map_or("-".to_string(), |d| order[d as usize].to_string()),
            ));
        }
    }
    pairs.sort();
    let outcome = if switches {
        Transposition::Switched
    } else {
        Transposition::Unchanged
    };
    (outcome, pairs)
}

fn names(pairs: &[(&str, &str)]) -> Vec<(String, String)> {
    let mut v: Vec<(String, String)> = pairs
        .iter()
        .map(|(a, b)| (a.to_string(), b.to_string()))
        .collect();
    v.sort();
    v
}

#[test]
fn hand_cases() {
    use Transposition::{Switched, Unchanged};
    // Case 1, a essential: vertex 0 (essential) and vertex 1 (killed by 01).
    assert_eq!(
        hand(&["0", "1", "01"], "0", "1", "1 essential"),
        (Switched, names(&[("1", "-"), ("0", "01")]))
    );
    // Case 1.1.1: 1 killed by 01, 2 by 12, 01 before 12; 12 has both.
    assert_eq!(
        hand(&["0", "1", "2", "01", "12"], "1", "2", "1.1.1"),
        (Unchanged, names(&[("0", "-"), ("1", "01"), ("2", "12")]))
    );
    // Case 1.1.2: 12 before 01: the edge 12 now kills the younger, 1.
    assert_eq!(
        hand(&["0", "1", "2", "12", "01"], "1", "2", "1.1.2"),
        (Switched, names(&[("0", "-"), ("1", "12"), ("2", "01")]))
    );
    // Case 1.2: 1 killed by 01, 2 by 02: neither edge has both.
    assert_eq!(
        hand(&["0", "1", "2", "01", "02"], "1", "2", "1.2"),
        (Unchanged, names(&[("0", "-"), ("1", "01"), ("2", "02")]))
    );
    // Case 2.2: the edges 01 and 02 both destroy, independent.
    assert_eq!(
        hand(&["0", "1", "2", "01", "02"], "01", "02", "2.2"),
        (Unchanged, names(&[("0", "-"), ("1", "01"), ("2", "02")]))
    );
    // Case 3.1: 01 destroys, 12 closes the cycle through 01 and is killed
    // by the triangle. After: 12 destroys, 01 closes the cycle.
    assert_eq!(
        hand(&["0", "1", "2", "02", "01", "12", "012"], "01", "12", "3.1"),
        (
            Switched,
            names(&[("0", "-"), ("2", "02"), ("1", "12"), ("01", "012")])
        )
    );
    // Case 2.1.1 and 2.1.2 need two destroyers linked in V, case 4 a
    // destroyer after a creator of its dimension: the random tests cover
    // them (random_transpositions requires every case). Cells of different
    // dimensions:
    assert_eq!(
        hand(
            &["0", "1", "01", "2", "02", "12"],
            "01",
            "2",
            "dimensions differ"
        ),
        (
            Unchanged,
            names(&[("0", "-"), ("1", "01"), ("2", "02"), ("12", "-")])
        )
    );
}

#[test]
fn refused_transpositions() {
    let cells = triangle(&["0", "1", "01", "2", "02", "12", "012"]);
    for coeff in [2, 3] {
        let mut dec = Decomposition::new(&cells.view(), coeff).unwrap();
        let before = (dec.order(), pairing(&dec));
        for (i, text) in [
            (1, "the cell at position 1 (cell 1) is a facet of the cell after it (cell 2); they cannot be transposed"),
            (5, "the cell at position 5 (cell 5) is a facet of the cell after it (cell 6); they cannot be transposed"),
            (6, "no transposition at position 6 of 7 cells"),
            (u32::MAX, "no transposition at position 4294967295 of 7 cells"),
        ] {
            assert_eq!(dec.transpose(i), Err(Error::InvalidInput(text.into())));
            assert_eq!((dec.order(), pairing(&dec)), before);
        }
        check_invariants(&dec, "after refusals");
        // A cell and a facet of ANOTHER cell of the next dimension is fine.
        assert_eq!(dec.transpose(2), Ok(Transposition::Unchanged));
    }
    // Also check empty and single-cell complexes with i = 0 and i = u32::MAX.
    for (n, dims, offsets) in [
        (0usize, &[][..], &[0u32][..]),
        (1usize, &[0u8][..], &[0u32, 0][..]),
    ] {
        let values = vec![0.0; n];
        let view = FlatComplex::cellular(dims, &values, offsets, &[]).unwrap();
        let mut dec = Decomposition::new(&view, 2).unwrap();
        for i in [0u32, u32::MAX] {
            assert_eq!(
                dec.transpose(i),
                Err(Error::InvalidInput(format!(
                    "no transposition at position {i} of {n} cells"
                )))
            );
        }
    }
}

#[test]
fn bad_complexes_are_refused() {
    let bad = |dims: &[u8], offsets: &[u32], facets: &[u32]| {
        let values = vec![0.0; dims.len()];
        let view = FlatComplex::cellular(dims, &values, offsets, facets).unwrap();
        match Decomposition::new(&view, 2) {
            Err(Error::InvalidInput(m)) => m,
            other => panic!("accepted: {other:?}"),
        }
    };
    assert_eq!(
        bad(&[0, 1, 0], &[0, 0, 2, 2], &[0, 2]),
        "filtered complex: a facet of cell 1 does not precede it in the filtration order"
    );
    assert_eq!(
        bad(&[0, 0, 2], &[0, 0, 0, 2], &[0, 1]),
        "filtered complex: cell 2 of dimension 2 lists cell 0, of dimension 0, as a facet"
    );
    assert_eq!(
        bad(&[0, 0, 1, 2], &[0, 0, 0, 2, 4], &[0, 1, 2, 2]),
        "filtered complex: cell 3 of dimension 2 lists cell 2 more than once as a facet"
    );
    assert_eq!(
        bad(&[0, 1], &[0, 0, 0], &[]),
        "filtered complex: cell 1 of dimension 1 lists 0 facets"
    );
}

/// Frames of random monotone values on `faces`, in the order of `cells`
/// (the documented order of the first), with ties when `ties`.
fn random_frames(rng: &mut Rng, faces: &[Vec<i32>], count: usize, ties: bool) -> Vec<Vec<f64>> {
    (0..count)
        .map(|_| {
            if ties {
                random_values(rng, faces, &mut |r| r.below(4) as f64)
            } else {
                random_values(rng, faces, &mut |r| r.f64())
            }
        })
        .collect()
}

/// The frames after the first, permuted to the documented order of the
/// first, with that order (`order[k]` the input index of cell `k`).
fn in_order(faces: &[Vec<i32>], frames: &[Vec<f64>]) -> (Cells, Vec<u32>, Vec<Vec<f64>>) {
    let cells = ordered(faces, &frames[0]);
    // Recover the order: the documented order sorts by (value, dimension,
    // vertex list).
    let mut order: Vec<u32> = (0..faces.len() as u32).collect();
    order.sort_by(|&x, &y| {
        let (x, y) = (x as usize, y as usize);
        frames[0][x]
            .partial_cmp(&frames[0][y])
            .unwrap()
            .then(faces[x].len().cmp(&faces[y].len()))
            .then(faces[x].cmp(&faces[y]))
    });
    for (k, &i) in order.iter().enumerate() {
        assert_eq!(cells.values[k], frames[0][i as usize]);
        assert_eq!(usize::from(cells.dims[k]) + 1, faces[i as usize].len());
    }
    let later = frames[1..]
        .iter()
        .map(|f| order.iter().map(|&i| f[i as usize]).collect())
        .collect();
    (cells, order, later)
}

fn slices(v: &[Vec<f64>]) -> Vec<&[f64]> {
    v.iter().map(Vec::as_slice).collect()
}

#[test]
fn homotopy_orders() {
    let mut rng = Rng(0x0bde_2026);
    for case in 0..200 {
        let faces = random_simplices(&mut rng, 8);
        let count = rng.range(2, 4);
        let frames = random_frames(&mut rng, &faces, count, case % 2 == 0);
        let (cells, _, later) = in_order(&faces, &frames);
        let n = cells.len();
        // The expected orders and inversion counts, frame by frame.
        let mut order: Vec<u32> = (0..n as u32).collect();
        let mut inversions = 0u64;
        let mut ends = Vec::new();
        for f in &later {
            let mut next = order.clone();
            next.sort_by(|&x, &y| f[x as usize].partial_cmp(&f[y as usize]).unwrap());
            let mut rank = vec![0; n];
            for (k, &c) in next.iter().enumerate() {
                rank[c as usize] = k;
            }
            for i in 0..n {
                for j in i + 1..n {
                    if rank[order[i] as usize] > rank[order[j] as usize] {
                        inversions += 1;
                    }
                }
            }
            order = next;
            ends.push(order.clone());
        }
        let mut seen = 0u64;
        let mut last_time = 0.0;
        let out = vineyard_with(
            &cells.view(),
            &slices(&later),
            0.0,
            2,
            None,
            |dec, i, time, _| {
                seen += 1;
                assert!(time >= last_time, "case {case}: time went back");
                assert!(time <= later.len() as f64);
                last_time = time;
                assert!(i + 1 < dec.num_cells());
                if seen % 7 == 0 {
                    check_invariants(dec, &format!("case {case}, transposition {seen}"));
                    assert_eq!(
                        pairing(dec),
                        oracle_pairing(dec),
                        "case {case}, transposition {seen}"
                    );
                }
            },
        )
        .unwrap();
        assert_eq!(seen, inversions, "case {case}: transpositions");
        assert_eq!(out.transpositions, inversions, "case {case}");
        assert!(out.switches <= out.transpositions);
        // The order at the end of every frame, and the pairing there.
        for j in 1..=later.len() {
            let mut last: Vec<u32> = (0..n as u32).collect();
            let mut partner = None;
            vineyard_with(
                &cells.view(),
                &slices(&later[..j]),
                0.0,
                2,
                None,
                |dec, _, _, _| {
                    last = dec.order();
                    partner = Some((pairing(dec), oracle_pairing(dec)));
                },
            )
            .unwrap();
            assert_eq!(
                last,
                ends[j - 1],
                "case {case}: the order at the end of frame {j}"
            );
            if let Some((got, want)) = partner {
                check_eq(
                    &got,
                    &want,
                    &format!("case {case}: the pairing at the end of frame {j}"),
                );
            }
        }
    }
}

fn check_eq(got: &[u32], want: &[u32], ctx: &str) {
    assert_eq!(got, want, "{ctx}");
}

/// Points of a diagram as sorted `(dimension, birth, death)` with
/// `death > birth`.
fn points(mut v: Vec<(u32, f64, f64)>) -> Vec<(u32, f64, f64)> {
    v.retain(|p| p.2 > p.1);
    v.sort_by(|a, b| {
        a.0.cmp(&b.0)
            .then(a.1.total_cmp(&b.1))
            .then(a.2.total_cmp(&b.2))
    });
    v
}

fn diagram_points(faces: &[Vec<i32>], values: &[f64]) -> Vec<(u32, f64, f64)> {
    let (v, o) = flat(faces);
    let mut complex = Complex::from_flat(&v, &o, values).unwrap();
    let view = FlatComplex::from_complex(&mut complex).unwrap();
    let dg = persistence_diagram_auto(&view, 2).unwrap();
    points(
        dg.pairs()
            .iter()
            .map(|p| (p.dimension, p.birth, p.death))
            .collect(),
    )
}

/// The vineyard's points at `time`, by linear interpolation between the
/// breakpoints around it (the later segment at a breakpoint).
fn vine_points(out: &Vineyard, time: f64) -> Vec<(u32, f64, f64)> {
    let mut v = Vec::new();
    for vine in 0..out.len() {
        let (a, b) = (out.offsets[vine] as usize, out.offsets[vine + 1] as usize);
        let mut k = a;
        while k + 1 < b && out.times[k + 1] <= time {
            k += 1;
        }
        let (birth, death) = if k + 1 < b && out.times[k + 1] > out.times[k] {
            let s = (time - out.times[k]) / (out.times[k + 1] - out.times[k]);
            let mix = |x: f64, y: f64| if x == y { x } else { (1.0 - s) * x + s * y };
            (
                mix(out.births[k], out.births[k + 1]),
                mix(out.deaths[k], out.deaths[k + 1]),
            )
        } else {
            (out.births[k], out.deaths[k])
        };
        v.push((out.dims[vine], birth, death));
    }
    v
}

fn close(got: &[(u32, f64, f64)], want: &[(u32, f64, f64)], tol: f64, ctx: &str) {
    // Points within `tol` of the diagonal may be present on one side only
    // (a pair of length zero up to rounding).
    let far = |v: &[(u32, f64, f64)]| -> Vec<(u32, f64, f64)> {
        v.iter()
            .copied()
            .filter(|p| p.2 - p.1 > 4.0 * tol)
            .collect()
    };
    let (g, mut w) = (far(got), far(want));
    let mut same = g.len() == w.len();
    for a in &g {
        let hit = w.iter().position(|b| {
            a.0 == b.0 && (a.1 - b.1).abs() <= tol && (a.2 == b.2 || (a.2 - b.2).abs() <= tol)
        });
        match hit {
            Some(i) => {
                w.swap_remove(i);
            }
            None => same = false,
        }
    }
    assert!(same, "{ctx}:\n got  {:?}\n want {:?}", far(got), far(want));
}

#[test]
fn vines_match_diagrams() {
    let mut rng = Rng(0x71e5_d1a6);
    for case in 0..200 {
        let faces = random_simplices(&mut rng, 8);
        let ties = case % 2 == 0;
        let count = rng.range(2, 4);
        let frames = random_frames(&mut rng, &faces, count, ties);
        let (v, o) = flat(&faces);
        let out = simplicial_vineyard(&v, &o, &slices(&frames), -1.0, 2, None).unwrap();
        // Every class is a vine.
        let creators = out.len();
        assert_eq!(out.offsets.len(), creators + 1);
        // At the frames: exactly the diagram (the breakpoints hold the frames'
        // own values).
        for (m, f) in frames.iter().enumerate() {
            let got = points(vine_points(&out, m as f64));
            // At a frame time the later segment starts at the frame's breakpoint.
            let want = diagram_points(&faces, f);
            assert_eq!(got, want, "case {case}, frame {m}");
        }
        // Inside the frames.
        for _ in 0..6 {
            let m = rng.range(0, frames.len() - 2);
            let s = if ties {
                [0.25, 0.5, 0.75, 0.125][rng.range(0, 3)]
            } else {
                rng.f64()
            };
            let values: Vec<f64> = frames[m]
                .iter()
                .zip(&frames[m + 1])
                .map(|(a, b)| (1.0 - s) * a + s * b)
                .collect();
            let got = points(vine_points(&out, m as f64 + s));
            let want = diagram_points(&faces, &values);
            close(&got, &want, 1e-9, &format!("case {case}, time {m} + {s}"));
        }
    }
}

#[test]
fn vines_are_continuous() {
    let mut rng = Rng(0x000c_0471_0005);
    for case in 0..200 {
        let faces = random_simplices(&mut rng, 8);
        let count = rng.range(2, 5);
        let frames = random_frames(&mut rng, &faces, count, case % 2 == 0);
        let (v, o) = flat(&faces);
        let out = simplicial_vineyard(&v, &o, &slices(&frames), -1.0, 2, None).unwrap();
        let value = |cell: u32, time: f64| -> f64 {
            if cell == NONE {
                return f64::INFINITY;
            }
            let m = (time.floor() as usize).min(frames.len() - 2);
            let s = time - m as f64;
            (1.0 - s) * frames[m][cell as usize] + s * frames[m + 1][cell as usize]
        };
        let mut breakpoints_at_switches = 0u64;
        for vine in 0..out.len() {
            let (a, b) = (out.offsets[vine] as usize, out.offsets[vine + 1] as usize);
            assert!(
                b - a >= frames.len(),
                "case {case}: a vine lacks its frame breakpoints"
            );
            assert_eq!(out.times[a], 0.0);
            assert_eq!(out.times[b - 1], (frames.len() - 1) as f64);
            for k in a..b {
                let (bc, dc, t) = (out.birth_cells[k], out.death_cells[k], out.times[k]);
                assert_eq!(faces[bc as usize].len() as u32 - 1, out.dims[vine]);
                if dc != NONE {
                    assert_eq!(faces[dc as usize].len() as u32 - 2, out.dims[vine]);
                }
                assert_eq!(dc == NONE, out.deaths[k] == f64::INFINITY);
                // The breakpoint's values are its cells' values at its time.
                assert!((out.births[k] - value(bc, t)).abs() <= 1e-12, "case {case}");
                if dc != NONE {
                    assert!((out.deaths[k] - value(dc, t)).abs() <= 1e-12, "case {case}");
                }
                if k > a {
                    assert!(
                        out.times[k - 1] <= t,
                        "case {case}: breakpoints out of order"
                    );
                    // Continuity: the cells of the previous breakpoint, at this
                    // breakpoint's time, are where this breakpoint is.
                    let (pb, pd) = (out.birth_cells[k - 1], out.death_cells[k - 1]);
                    assert!(
                        (value(pb, t) - out.births[k]).abs() <= 1e-9,
                        "case {case}: vine {vine} jumps in birth at breakpoint {}",
                        k - a
                    );
                    assert_eq!(pd == NONE, dc == NONE, "case {case}: a vine changes kind");
                    if dc != NONE {
                        assert!(
                            (value(pd, t) - out.deaths[k]).abs() <= 1e-9,
                            "case {case}: vine {vine} jumps in death at breakpoint {}",
                            k - a
                        );
                    }
                    if (pb, pd) != (bc, dc) {
                        breakpoints_at_switches += 1;
                        // Exactly one of the two cells changed.
                        assert!(
                            (pb != bc) != (pd != dc),
                            "case {case}: both cells changed at once"
                        );
                    }
                }
            }
        }
        assert_eq!(
            breakpoints_at_switches,
            2 * out.switches,
            "case {case}: two breakpoints per switch"
        );
    }
}

#[test]
fn vine_order_and_filter() {
    let mut rng = Rng(0x00f1_17e2);
    for case in 0..100 {
        let faces = random_simplices(&mut rng, 8);
        let frames = random_frames(&mut rng, &faces, 3, true);
        let (v, o) = flat(&faces);
        let all = simplicial_vineyard(&v, &o, &slices(&frames), -1.0, 2, None).unwrap();
        // The order: that of the reducer's diagram at time 0.
        let cells = ordered(&faces, &frames[0]);
        let (_, order, _) = in_order(&faces, &frames);
        // Valued by position, the reducer keeps every pair, in its order.
        let by_position: Vec<f64> = (0..cells.len()).map(|k| k as f64).collect();
        let indexed =
            FlatComplex::cellular(&cells.dims, &by_position, &cells.offsets, &cells.facets)
                .unwrap();
        let dg = persistence_diagram(&indexed, 2).unwrap();
        assert_eq!(dg.len(), all.len(), "case {case}");
        for (vine, p) in dg.pairs().iter().enumerate() {
            let k = all.offsets[vine] as usize;
            assert_eq!(all.dims[vine], p.dimension);
            assert_eq!(
                all.birth_cells[k], order[p.birth_cell as usize],
                "case {case}"
            );
            assert_eq!(
                all.death_cells[k],
                p.death_cell.map_or(NONE, |d| order[d as usize]),
                "case {case}"
            );
        }
        // The filter: a vine is kept when some breakpoint is longer than the bound.
        for bound in [0.0, 0.5, 1.0, 2.5] {
            let some = simplicial_vineyard(&v, &o, &slices(&frames), bound, 2, None).unwrap();
            let mut kept = 0;
            for vine in 0..all.len() {
                let (a, b) = (all.offsets[vine] as usize, all.offsets[vine + 1] as usize);
                if (a..b).any(|k| all.deaths[k] - all.births[k] > bound) {
                    let (c, d) = (some.offsets[kept] as usize, some.offsets[kept + 1] as usize);
                    assert_eq!(all.times[a..b], some.times[c..d], "case {case}");
                    assert_eq!(all.births[a..b], some.births[c..d]);
                    assert_eq!(all.deaths[a..b], some.deaths[c..d]);
                    assert_eq!(all.birth_cells[a..b], some.birth_cells[c..d]);
                    assert_eq!(all.death_cells[a..b], some.death_cells[c..d]);
                    assert_eq!(all.dims[vine], some.dims[kept]);
                    kept += 1;
                }
            }
            assert_eq!(kept, some.len(), "case {case}, bound {bound}");
            assert_eq!(
                (some.transpositions, some.switches),
                (all.transpositions, all.switches)
            );
        }
    }
}

#[test]
fn simplicial_entry() {
    // Two points that exchange their order, and the edge between them: the
    // component that dies changes its vertex; one vine each.
    let (v, o) = (vec![7, -3, -3, 7], vec![0, 1, 2, 4]);
    let frames: [&[f64]; 2] = [&[0.0, 1.0, 2.0], &[1.0, 0.0, 2.0]];
    let out = simplicial_vineyard(&v, &o, &frames, 0.0, 2, None).unwrap();
    assert_eq!(out.transpositions, 1);
    assert_eq!(out.switches, 1);
    assert_eq!(out.dims, [0, 0]);
    assert_eq!(out.offsets, [0, 3, 6]);
    // The vine that dies: born with vertex 1 (input index), then vertex 0.
    assert_eq!(out.times[..3], [0.0, 0.5, 1.0]);
    assert_eq!(out.births[..3], [1.0, 0.5, 1.0]);
    assert_eq!(out.deaths[..3], [2.0, 2.0, 2.0]);
    assert_eq!(out.birth_cells[..3], [1, 0, 0]);
    assert_eq!(out.death_cells[..3], [2, 2, 2]);
    // The essential vine.
    assert_eq!(out.times[3..], [0.0, 0.5, 1.0]);
    assert_eq!(out.births[3..], [0.0, 0.5, 0.0]);
    assert_eq!(out.deaths[3..], [f64::INFINITY; 3]);
    assert_eq!(out.birth_cells[3..], [0, 1, 1]);
    assert_eq!(out.death_cells[3..], [NONE; 3]);
    // One frame: the diagram at time 0, one breakpoint per vine.
    let one = simplicial_vineyard(&v, &o, &frames[..1], 0.0, 2, None).unwrap();
    assert_eq!(one.offsets, [0, 1, 2]);
    assert_eq!((one.transpositions, one.switches), (0, 0));
    assert_eq!(one.births, [1.0, 0.0]);
}

#[test]
fn simplicial_errors() {
    let (v, o) = (vec![0, 1, 0, 1], vec![0, 1, 2, 4]);
    let run = |frames: &[&[f64]]| match simplicial_vineyard(&v, &o, frames, 0.0, 2, None) {
        Err(Error::InvalidInput(m)) => m,
        other => panic!("accepted: {other:?}"),
    };
    assert_eq!(run(&[]), "at least one frame of values is required");
    assert_eq!(
        run(&[&[0.0, 0.0, 1.0], &[0.0, 0.0]]),
        "frame 1 has 2 values for 3 simplices"
    );
    assert_eq!(
        run(&[&[0.0, 0.0, f64::INFINITY]]),
        "frame 0: the value of simplex 2 is inf; every value must be finite"
    );
    assert_eq!(
        run(&[&[0.0, 0.0, 1.0], &[0.0, f64::NAN, 1.0]]),
        "frame 1: the value of simplex 1 is NaN; every value must be finite"
    );
    assert_eq!(
        run(&[&[0.0, 0.0, 1.0], &[0.0, 2.0, 1.0]]),
        "frame 1 is not monotone: simplex 2 [0, 1] has the value 1, below the value 2 of its face [1] (simplex 1); a face must enter no later than its cofaces"
    );
    assert_eq!(
        run(&[&[3.0, 0.0, 1.0]]),
        "frame 0 is not monotone: simplex 2 [0, 1] has the value 1, below the value 3 of its face [0] (simplex 0); a face must enter no later than its cofaces"
    );
    // What Complex::from_flat refuses, with its text.
    let open = simplicial_vineyard(&[0, 0, 1], &[0, 1, 3], &[&[0.0, 1.0]], 0.0, 2, None);
    match open {
        Err(Error::InvalidInput(m)) => assert!(m.starts_with("the complex is not closed"), "{m}"),
        other => panic!("accepted: {other:?}"),
    }
}

#[test]
fn core_errors() {
    let cells = triangle(&["0", "1", "01"]);
    let run = |values: &[f64], frames: &[&[f64]]| {
        let view =
            FlatComplex::cellular(&cells.dims, values, &cells.offsets, &cells.facets).unwrap();
        match vineyard(&view, frames, 0.0, 2, None) {
            Err(Error::InvalidInput(m)) => m,
            other => panic!("accepted: {other:?}"),
        }
    };
    assert_eq!(
        run(&[0.0, 2.0, 1.0], &[]),
        "the values decrease along the order: cell 2 has the value 1, below the value 2 of cell 1"
    );
    assert_eq!(
        run(&[0.0, f64::NEG_INFINITY, 1.0], &[]),
        "the value of cell 1 is -inf; every value must be finite"
    );
    assert_eq!(
        run(&[0.0, 1.0, 2.0], &[&[0.0, 1.0]]),
        "frame 1 has 2 values for 3 cells"
    );
    assert_eq!(
        run(&[0.0, 1.0, 2.0], &[&[0.0, 1.0, 2.0], &[0.0, 5.0, 2.0]]),
        "frame 2 is not monotone: cell 2 has the value 2, below the value 5 of its facet 1"
    );
}

#[test]
fn small_inputs() {
    let empty = simplicial_vineyard(&[], &[0], &[&[], &[]], 0.0, 2, None).unwrap();
    assert_eq!(empty.len(), 0);
    assert_eq!(empty.offsets, [0]);
    let one = simplicial_vineyard(&[5], &[0, 1], &[&[1.0], &[-2.0], &[4.0]], 0.0, 2, None).unwrap();
    assert_eq!(one.dims, [0]);
    assert_eq!(one.times, [0.0, 1.0, 2.0]);
    assert_eq!(one.births, [1.0, -2.0, 4.0]);
    assert_eq!(one.deaths, [f64::INFINITY; 3]);
    assert_eq!((one.transpositions, one.switches), (0, 0));
    // Extreme finite values: the crossing time does not overflow.
    let (v, o) = (vec![0, 1, 0, 1], vec![0, 1, 2, 4]);
    let big = f64::MAX;
    let frames: [&[f64]; 2] = [&[-big, big, big], &[big, -big, big]];
    let out = simplicial_vineyard(&v, &o, &frames, 0.0, 2, None).unwrap();
    assert_eq!((out.transpositions, out.switches), (1, 1));
    assert_eq!(out.times, [0.0, 0.5, 1.0, 0.0, 0.5, 1.0]);
    assert_eq!(out.births, [big, 0.0, big, -big, 0.0, -big]);
}

// ---------------------------------------------------------------------------
// The cubical and Rips entry points
// ---------------------------------------------------------------------------
//
//  V14 cubical frames: a later frame valued otherwise than the
//      T-construction of its image, cells not reported as bitmap positions,
//      the order at time 0 not that of `cubical_cells` .......... cubical_entry
//  V15 Rips frames: the complex is not the flag complex of the union of the
//      clouds' graphs, a frame's values are not its longest edges, the vines
//      below the threshold are not the cut Rips diagrams, vines above
//      `max_dim` kept ................................................ rips_entry
//  V16 bad clouds and grids accepted ............ cubical_and_rips_errors

/// The cells of `cells` sorted (stably) by `values`, with the facets
/// renumbered: a filtration order of the same complex valued by `values`.
fn reordered(cells: &Cells, values: &[f64]) -> Cells {
    let mut order: Vec<u32> = (0..cells.len() as u32).collect();
    order.sort_by(|&x, &y| values[x as usize].total_cmp(&values[y as usize]));
    let mut place = vec![0u32; cells.len()];
    for (k, &i) in order.iter().enumerate() {
        place[i as usize] = k as u32;
    }
    let mut out = Cells {
        dims: Vec::new(),
        values: Vec::new(),
        offsets: vec![0],
        facets: Vec::new(),
    };
    for &i in &order {
        let i = i as usize;
        out.dims.push(cells.dims[i]);
        out.values.push(values[i]);
        for &f in &cells.facets[cells.offsets[i] as usize..cells.offsets[i + 1] as usize] {
            out.facets.push(place[f as usize]);
        }
        out.offsets.push(out.facets.len() as u32);
    }
    out
}

fn cells_points(cells: &Cells) -> Vec<(u32, f64, f64)> {
    let dg = persistence_diagram_auto(&cells.view(), 2).unwrap();
    points(
        dg.pairs()
            .iter()
            .map(|p| (p.dimension, p.birth, p.death))
            .collect(),
    )
}

#[test]
fn cubical_entry() {
    use topolab_tda::vineyard::cubical_vineyard;
    let mut rng = Rng(0xc0be_5eed);
    for case in 0..120 {
        let shape: Vec<usize> = (0..rng.range(1, 3)).map(|_| rng.range(1, 4)).collect();
        let pixels: usize = shape.iter().product();
        let ties = case % 2 == 0;
        let frames: Vec<Vec<f64>> = (0..rng.range(1, 4))
            .map(|_| {
                (0..pixels)
                    .map(|_| if ties { rng.below(4) as f64 } else { rng.f64() })
                    .collect()
            })
            .collect();
        let out = cubical_vineyard(&shape, &slices(&frames), -1.0, 2, None).unwrap();
        // The complex of frame 0, and every frame's cell values in its order.
        let grid0 = cubical_cells(&shape, &frames[0]).unwrap();
        let cells = Cells::of(&CubicalView::new(&shape, &grid0).unwrap());
        let at: Vec<Vec<f64>> = frames
            .iter()
            .map(|f| {
                let g = cubical_cells(&shape, f).unwrap();
                let mut by_position = vec![f64::NAN; g.cells.len()];
                for (&p, &v) in g.cells.iter().zip(&g.values) {
                    by_position[p as usize] = v;
                }
                grid0
                    .cells
                    .iter()
                    .map(|&p| by_position[p as usize])
                    .collect()
            })
            .collect();
        // At time 0 the vines are the diagram of frame 0 cell for cell, and
        // the cells are bitmap positions carrying the breakpoints' values.
        let dg = persistence_diagram_auto(&cells.view(), 2).unwrap();
        let mut want: Vec<(u32, u32, u32)> = dg
            .pairs()
            .iter()
            .map(|p| {
                let pos = |k: u32| grid0.cells[k as usize];
                (
                    p.dimension,
                    pos(p.birth_cell),
                    p.death_cell.map_or(NONE, pos),
                )
            })
            .collect();
        // The diagram leaves out the pairs of length zero.
        let mut got: Vec<(u32, u32, u32)> = (0..out.len())
            .filter(|&v| {
                let k = out.offsets[v] as usize;
                out.deaths[k] > out.births[k]
            })
            .map(|v| {
                let k = out.offsets[v] as usize;
                (out.dims[v], out.birth_cells[k], out.death_cells[k])
            })
            .collect();
        want.sort_unstable();
        got.sort_unstable();
        assert_eq!(got, want, "case {case}: pairing at time 0");
        let value0 = |p: u32| {
            let k = grid0.cells.iter().position(|&c| c == p).unwrap();
            grid0.values[k]
        };
        for k in 0..out.times.len() {
            if out.times[k] == 0.0 {
                assert_eq!(out.births[k], value0(out.birth_cells[k]), "case {case}");
            }
        }
        // At every frame, the cubical diagram of that frame's image.
        for (m, f) in frames.iter().enumerate() {
            let g = cubical_cells(&shape, f).unwrap();
            let want = cells_points(&Cells::of(&CubicalView::new(&shape, &g).unwrap()));
            let got = points(vine_points(&out, m as f64));
            assert_eq!(got, want, "case {case}, frame {m}");
        }
        // Between frames, the diagram of the interpolated cell values.
        for _ in 0..4 {
            if frames.len() < 2 {
                break;
            }
            let m = rng.range(0, frames.len() - 2);
            let s = [0.25, 0.5, 0.75, 0.375][rng.range(0, 3)];
            let values: Vec<f64> = at[m]
                .iter()
                .zip(&at[m + 1])
                .map(|(a, b)| (1.0 - s) * a + s * b)
                .collect();
            let want = cells_points(&reordered(&cells, &values));
            let got = points(vine_points(&out, m as f64 + s));
            close(&got, &want, 1e-9, &format!("case {case}, time {m} + {s}"));
        }
    }
}

type Point = (u32, f64, f64);

fn faces_of(vertices: &[i32], offsets: &[u32]) -> Vec<Vec<i32>> {
    (0..offsets.len() - 1)
        .map(|k| vertices[offsets[k] as usize..offsets[k + 1] as usize].to_vec())
        .collect()
}

/// The finite points `(dimension, birth, death)` of the Rips diagram of one
/// cloud cut at `threshold`, dimensions up to `max_dim`, and the births of
/// its classes that persist past the threshold.
fn rips_points(
    cloud: &[f64],
    dim: usize,
    threshold: f64,
    max_dim: usize,
) -> (Vec<Point>, Vec<(u32, f64)>) {
    let mut c = Complex::flag_from_points(cloud, dim, threshold, max_dim + 1).unwrap();
    let view = FlatComplex::from_complex(&mut c).unwrap();
    let dg = persistence_diagram_auto(&view, 2).unwrap();
    let mut short = Vec::new();
    let mut long = Vec::new();
    for p in dg.pairs() {
        if p.dimension as usize > max_dim {
            continue;
        }
        if p.death < threshold {
            short.push((p.dimension, p.birth, p.death));
        } else {
            long.push((p.dimension, p.birth));
        }
    }
    long.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
    (points(short), long)
}

#[test]
fn rips_entry() {
    use topolab_tda::vineyard::rips_vineyard;
    let mut rng = Rng(0x0219_5e7e);
    for case in 0..80 {
        let dim = rng.range(1, 3);
        let n = rng.range(1, 11);
        let max_dim = rng.range(0, 2);
        let threshold = if case % 3 == 0 {
            f64::INFINITY
        } else {
            0.3 + 0.5 * rng.f64()
        };
        let mut clouds: Vec<Vec<f64>> = vec![(0..n * dim).map(|_| rng.f64()).collect()];
        for _ in 0..rng.range(0, 3) {
            let last = clouds.last().unwrap().clone();
            clouds.push(
                last.iter()
                    .map(|x| x + 0.3 * (2.0 * rng.f64() - 1.0))
                    .collect(),
            );
        }
        let out = rips_vineyard(&slices(&clouds), dim, threshold, max_dim, -1.0, 2, None).unwrap();
        let faces = faces_of(&out.vertices, &out.offsets);
        // The complex: every simplex of up to max_dim + 1 dimensions whose
        // edges are each within the threshold in some cloud (the cliques of
        // the union of the clouds' graphs).
        let near = |u: usize, v: usize| {
            clouds.iter().any(|c| {
                let (p, q) = (&c[u * dim..][..dim], &c[v * dim..][..dim]);
                let s: f64 = p.iter().zip(q).map(|(x, y)| (x - y) * (x - y)).sum();
                s.sqrt() <= threshold
            })
        };
        let mut want_faces: Vec<Vec<i32>> = Vec::new();
        for mask in 1u32..(1 << n) {
            let row: Vec<i32> = (0..n as i32).filter(|&i| mask & (1 << i) != 0).collect();
            if row.len() > max_dim + 2 {
                continue;
            }
            let clique = row
                .iter()
                .enumerate()
                .all(|(i, &a)| row[i + 1..].iter().all(|&b| near(a as usize, b as usize)));
            if clique {
                want_faces.push(row);
            }
        }
        want_faces.sort();
        let mut got_faces = faces.clone();
        got_faces.sort();
        assert_eq!(got_faces, want_faces, "case {case}: the complex");
        assert!(
            out.values.windows(2).all(|w| w[0] <= w[1]),
            "case {case}: order"
        );
        assert!(
            out.vines.dims.iter().all(|&d| d as usize <= max_dim),
            "case {case}"
        );
        if threshold == f64::INFINITY {
            // Exactly the Rips complex of the first cloud, in its order.
            let mut cx =
                Complex::flag_from_points(&clouds[0], dim, threshold, max_dim + 1).unwrap();
            cx.prepare(true, false).unwrap();
            assert_eq!(out.vertices, cx.vertices(), "case {case}");
            assert_eq!(out.offsets, cx.offsets(), "case {case}");
            assert_eq!(out.values, cx.values(), "case {case}");
        }
        // At every frame: below the threshold, the cut Rips diagram.
        for (m, c) in clouds.iter().enumerate() {
            let (short, long) = rips_points(c, dim, threshold, max_dim);
            let vines = vine_points(&out.vines, m as f64);
            let got_short = points(vines.iter().copied().filter(|p| p.2 < threshold).collect());
            assert_eq!(got_short, short, "case {case}, frame {m}");
            let mut got_long: Vec<(u32, f64)> = vines
                .iter()
                .filter(|p| p.2 >= threshold && p.1 < threshold)
                .map(|p| (p.0, p.1))
                .collect();
            got_long.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
            let long: Vec<(u32, f64)> = long.into_iter().filter(|p| p.1 < threshold).collect();
            assert_eq!(
                got_long, long,
                "case {case}, frame {m}: classes past the threshold"
            );
        }
        // Between frames: below the threshold, the diagram of the
        // interpolated values on the complex of every simplex.
        if clouds.len() > 1 {
            let mut all_faces: Vec<Vec<i32>> = Vec::new();
            for mask in 1u32..(1 << n) {
                let row: Vec<i32> = (0..n as i32).filter(|&i| mask & (1 << i) != 0).collect();
                if row.len() <= max_dim + 2 {
                    all_faces.push(row);
                }
            }
            let below = |p: &(u32, f64, f64)| threshold == f64::INFINITY || p.2 < threshold;
            let value = |c: &[f64], row: &[i32]| {
                let mut w = 0.0f64;
                for (i, &a) in row.iter().enumerate() {
                    for &b in &row[i + 1..] {
                        let (p, q) = (&c[a as usize * dim..][..dim], &c[b as usize * dim..][..dim]);
                        let s: f64 = p.iter().zip(q).map(|(x, y)| (x - y) * (x - y)).sum();
                        w = w.max(s.sqrt());
                    }
                }
                w
            };
            for _ in 0..3 {
                let m = rng.range(0, clouds.len() - 2);
                let s = rng.f64();
                let values: Vec<f64> = all_faces
                    .iter()
                    .map(|r| (1.0 - s) * value(&clouds[m], r) + s * value(&clouds[m + 1], r))
                    .collect();
                let want: Vec<(u32, f64, f64)> = diagram_points(&all_faces, &values)
                    .into_iter()
                    .filter(|p| p.0 as usize <= max_dim && below(p))
                    .collect();
                let got = points(
                    vine_points(&out.vines, m as f64 + s)
                        .into_iter()
                        .filter(below)
                        .collect(),
                );
                close(&got, &want, 1e-9, &format!("case {case}, time {m} + {s}"));
            }
        }
    }
}

#[test]
fn cubical_and_rips_errors() {
    use topolab_tda::vineyard::{cubical_vineyard, rips_vineyard};
    let refused = |r: Result<Vineyard, Error>, needle: &str| match r {
        Err(Error::InvalidInput(m)) => assert!(m.contains(needle), "{m}"),
        other => panic!("expected a refusal with {needle:?}, got {other:?}"),
    };
    refused(
        cubical_vineyard(&[2], &[], 0.0, 2, None),
        "at least one frame",
    );
    refused(
        cubical_vineyard(&[2], &[&[0.0, 1.0], &[0.0]], 0.0, 2, None),
        "frame 1 has 1 values",
    );
    refused(
        cubical_vineyard(&[2], &[&[0.0, 1.0], &[0.0, f64::INFINITY]], 0.0, 2, None),
        "frame 1: the value of pixel 1",
    );
    refused(
        cubical_vineyard(&[3], &[&[0.0, 1.0]], 0.0, 2, None),
        "2 values for a grid of 3",
    );
    let rips = |c: &[&[f64]], dim: usize, t: f64| {
        rips_vineyard(c, dim, t, 1, 0.0, 2, None).map(|r| r.vines)
    };
    refused(rips(&[], 2, 1.0), "at least one point cloud");
    refused(rips(&[&[0.0, 0.0]], 0, 1.0), "dimension must be positive");
    refused(rips(&[&[0.0, 0.0]], 2, -1.0), "threshold");
    refused(rips(&[&[0.0, 0.0]], 2, f64::NAN), "threshold");
    refused(rips(&[&[0.0, 0.0, 1.0]], 2, 1.0), "not a positive multiple");
    refused(
        rips(&[&[0.0, 0.0], &[0.0]], 2, 1.0),
        "cloud 1 has 1 coordinates",
    );
    refused(
        rips(&[&[0.0, 0.0], &[0.0, f64::NAN]], 2, 1.0),
        "cloud 1: coordinate 1",
    );
    refused(
        rips_vineyard(&[&[0.0, 0.0]], 2, 1.0, usize::MAX, 0.0, 2, None).map(|r| r.vines),
        "max_dim",
    );
    // Too large: refused before anything is built.
    let too_large = |r: Result<Vineyard, Error>| match r {
        Err(Error::TooLarge(_)) => {}
        other => panic!("expected TooLarge, got {other:?}"),
    };
    too_large(cubical_vineyard(&[1 << 30], &[&[0.0, 1.0]], 0.0, 2, None));
    too_large(cubical_vineyard(&[usize::MAX], &[&[0.0]], 0.0, 2, None));
    // 65537 points: n (n - 1) passes 2^32.
    let line: Vec<f64> = (0..65537).map(f64::from).collect();
    too_large(rips(&[&line], 1, f64::INFINITY));
    // One point, one frame: one essential H0 vine with one breakpoint.
    let one = rips_vineyard(&[&[0.5, 0.5]], 2, f64::INFINITY, 1, 0.0, 2, None).unwrap();
    assert_eq!(one.vines.dims, vec![0]);
    assert_eq!(one.vines.offsets, vec![0, 1]);
    assert_eq!(one.values, vec![0.0]);
}

/// 64 points or more in at most 3 dimensions with a finite threshold: the
/// edges come from the spatial grid of `grid_pairs`, not from every pair.
#[test]
fn rips_entry_grid() {
    use topolab_tda::vineyard::rips_vineyard;
    let mut rng = Rng(0x0219_9a1d);
    for case in 0..6 {
        let dim = 1 + case % 3;
        let n = 64 + 20 * case;
        let threshold = [0.12, 0.25, 0.35][case % 3];
        let mut clouds: Vec<Vec<f64>> = vec![(0..n * dim).map(|_| rng.f64()).collect()];
        for _ in 0..2 {
            let last = clouds.last().unwrap().clone();
            clouds.push(
                last.iter()
                    .map(|x| x + 0.05 * (2.0 * rng.f64() - 1.0))
                    .collect(),
            );
        }
        let out = rips_vineyard(&slices(&clouds), dim, threshold, 1, -1.0, 2, None).unwrap();
        let faces = faces_of(&out.vertices, &out.offsets);
        // The edges: every pair within the threshold in some cloud.
        let mut want_edges: Vec<Vec<i32>> = Vec::new();
        for u in 0..n {
            for v in u + 1..n {
                let near = clouds.iter().any(|c| {
                    let (p, q) = (&c[u * dim..][..dim], &c[v * dim..][..dim]);
                    let s: f64 = p.iter().zip(q).map(|(x, y)| (x - y) * (x - y)).sum();
                    s.sqrt() <= threshold
                });
                if near {
                    want_edges.push(vec![u as i32, v as i32]);
                }
            }
        }
        let mut got_edges: Vec<Vec<i32>> = faces.iter().filter(|r| r.len() == 2).cloned().collect();
        got_edges.sort();
        assert_eq!(got_edges, want_edges, "case {case}: the edges");
        assert!(want_edges.len() > n, "case {case}: too few edges to test");
        for (m, c) in clouds.iter().enumerate() {
            let (short, _) = rips_points(c, dim, threshold, 1);
            let vines = vine_points(&out.vines, m as f64);
            let got_short = points(vines.iter().copied().filter(|p| p.2 < threshold).collect());
            assert_eq!(got_short, short, "case {case}, frame {m}");
        }
    }
}

// ---------------------------------------------------------------------------
// Prime fields Z/p (Phase 1)
// ---------------------------------------------------------------------------

/// Makes the transposition at `i` over `Z/coeff` and checks invariants,
/// the from-scratch reducer oracle (preserving facet signs from `orig`),
/// and the paper's case classifier.
fn step_zp(
    dec: &mut Decomposition,
    orig: &Cells,
    coeff: i32,
    i: u32,
    counts: &mut BTreeMap<&'static str, u32>,
    ctx: &str,
) {
    let (case, switches) = paper_case(dec, i);
    let before = pairing(dec);
    let outcome = dec.transpose(i).unwrap_or_else(|e| panic!("{ctx}: {e}"));
    *counts.entry(case).or_default() += 1;
    check_invariants(dec, &format!("{ctx}, Z/{coeff}, case {case}"));
    let after = pairing(dec);
    assert_eq!(
        after,
        oracle_pairing_with(dec, orig, coeff),
        "{ctx}, Z/{coeff}, case {case}: not the reducer's pairing"
    );
    assert_eq!(
        outcome == Transposition::Switched,
        switches,
        "{ctx}, Z/{coeff}: case {case} reported {outcome:?}"
    );
    assert_eq!(
        before != after,
        switches,
        "{ctx}, Z/{coeff}: case {case}, pairing change"
    );
    if switches {
        let (b, a) = (dec.cell_at(i), dec.cell_at(i + 1));
        let mut expect = before.clone();
        expect.swap(a as usize, b as usize);
        for x in [before[a as usize], before[b as usize]] {
            if x != NONE {
                expect[x as usize] = if expect[x as usize] == a { b } else { a };
            }
        }
        assert_eq!(
            after, expect,
            "{ctx}, Z/{coeff}: case {case} is not an exchange of roles"
        );
    }
}

fn diagram_points_zp(faces: &[Vec<i32>], values: &[f64], coeff: i32) -> Vec<(u32, f64, f64)> {
    let (v, o) = flat(faces);
    let mut complex = Complex::from_flat(&v, &o, values).unwrap();
    let view = FlatComplex::from_complex(&mut complex).unwrap();
    let dg = persistence_diagram_auto(&view, coeff).unwrap();
    points(
        dg.pairs()
            .iter()
            .map(|p| (p.dimension, p.birth, p.death))
            .collect(),
    )
}

#[test]
fn zp_random_transpositions() {
    for coeff in [3, 5, 2_147_483_647] {
        let mut rng = Rng(0x71e5_0000_0000 ^ (coeff as u64));
        let mut counts = BTreeMap::new();
        for case in 0..120 {
            let faces = random_simplices(&mut rng, 9);
            let values = random_values(&mut rng, &faces, &mut |r| r.f64());
            let cells = ordered(&faces, &values);
            let mut dec = Decomposition::new(&cells.view(), coeff).unwrap();
            assert_eq!(dec.coeff(), coeff as u32);
            check_invariants(&dec, &format!("Z/{coeff} case {case}, initial"));
            assert_eq!(
                pairing(&dec),
                oracle_pairing_with(&dec, &cells, coeff),
                "Z/{coeff} case {case}, initial"
            );
            let n = cells.len() as u32;
            if n < 2 {
                continue;
            }
            let mut made = 0;
            for _ in 0..1500 {
                let i = rng.below(u64::from(n - 1)) as u32;
                if !valid(&dec, i) {
                    continue;
                }
                step_zp(
                    &mut dec,
                    &cells,
                    coeff,
                    i,
                    &mut counts,
                    &format!("case {case}, step {made}"),
                );
                made += 1;
                if made == 180 {
                    break;
                }
            }
        }
        for case in CASES {
            assert!(
                counts.get(case).copied().unwrap_or(0) >= 10,
                "Z/{coeff}: case {case} occurred {:?} times: {counts:?}",
                counts.get(case)
            );
        }
    }
}

#[test]
fn zp_random_cubical_transpositions() {
    for coeff in [3, 5, 2_147_483_647] {
        let mut rng = Rng(0x0c0b_0000_0000 ^ (coeff as u64));
        let mut counts = BTreeMap::new();
        for case in 0..25 {
            let shape: Vec<usize> = (0..rng.range(1, 3)).map(|_| rng.range(1, 3)).collect();
            let total: usize = shape.iter().product();
            let values: Vec<f64> = (0..total).map(|_| rng.below(6) as f64).collect();
            let grid = cubical_cells(&shape, &values).unwrap();
            let view = CubicalView::new(&shape, &grid).unwrap();
            let cells = Cells::of(&view);
            let mut dec = Decomposition::new(&view, coeff).unwrap();
            check_invariants(&dec, &format!("Z/{coeff} grid {case}, initial"));
            assert_eq!(
                pairing(&dec),
                oracle_pairing_with(&dec, &cells, coeff),
                "Z/{coeff} grid {case}, initial"
            );
            let n = dec.num_cells();
            let mut made = 0;
            for _ in 0..1200 {
                let i = rng.below(u64::from(n - 1)) as u32;
                if !valid(&dec, i) {
                    continue;
                }
                step_zp(
                    &mut dec,
                    &cells,
                    coeff,
                    i,
                    &mut counts,
                    &format!("grid {case}, step {made}"),
                );
                made += 1;
                if made == 140 {
                    break;
                }
            }
        }
        assert!(
            counts.len() >= 8,
            "Z/{coeff}: few cases on grids: {counts:?}"
        );
    }
}

#[test]
fn zp_moving_rips_transpositions() {
    use topolab_tda::vineyard::rips_vineyard;
    for coeff in [3, 5, 2_147_483_647] {
        let mut rng = Rng(0x0219_0000_0000 ^ (coeff as u64));
        for case in 0..8 {
            let dim = 2 + (case % 2);
            let n = 6 + (case % 4);
            let max_dim = 1 + (case % 2);
            let mut clouds: Vec<Vec<f64>> = vec![(0..n * dim).map(|_| rng.f64()).collect()];
            for _ in 0..2 {
                let last = clouds.last().unwrap().clone();
                clouds.push(
                    last.iter()
                        .map(|x| x + 0.25 * (2.0 * rng.f64() - 1.0))
                        .collect(),
                );
            }
            let out = rips_vineyard(
                &slices(&clouds),
                dim,
                f64::INFINITY,
                max_dim,
                -1.0,
                coeff,
                None,
            )
            .unwrap();
            let faces = faces_of(&out.vertices, &out.offsets);
            // Build per-frame Rips values on the shared complex and verify every transposition.
            let rips_vals = |c: &[f64]| -> Vec<f64> {
                faces
                    .iter()
                    .map(|row| {
                        let mut w = 0.0f64;
                        for (i, &a) in row.iter().enumerate() {
                            for &b in &row[i + 1..] {
                                let (p, q) =
                                    (&c[a as usize * dim..][..dim], &c[b as usize * dim..][..dim]);
                                let s: f64 = p.iter().zip(q).map(|(x, y)| (x - y) * (x - y)).sum();
                                w = w.max(s.sqrt());
                            }
                        }
                        w
                    })
                    .collect()
            };
            let frames: Vec<Vec<f64>> = clouds.iter().map(|c| rips_vals(c)).collect();
            let (cells, _, later) = in_order(&faces, &frames);
            let mut step_idx = 0u64;
            vineyard_with(
                &cells.view(),
                &slices(&later),
                0.0,
                coeff,
                None,
                |dec, _, _, _| {
                    step_idx += 1;
                    let ctx = format!("Z/{coeff} rips case {case}, swap {step_idx}");
                    check_invariants(dec, &ctx);
                    assert_eq!(
                        pairing(dec),
                        oracle_pairing_with(dec, &cells, coeff),
                        "{ctx}"
                    );
                },
            )
            .unwrap();
            // Compare rips_vineyard against per-frame and interpolated diagrams.
            for (m, f) in frames.iter().enumerate() {
                let want: Vec<_> = diagram_points_zp(&faces, f, coeff)
                    .into_iter()
                    .filter(|p| p.0 as usize <= max_dim)
                    .collect();
                let got = points(vine_points(&out.vines, m as f64));
                assert_eq!(got, want, "Z/{coeff} rips case {case}, frame {m}");
            }
            for s in [0.3, 0.7] {
                let mid: Vec<f64> = frames[0]
                    .iter()
                    .zip(&frames[1])
                    .map(|(a, b)| (1.0 - s) * a + s * b)
                    .collect();
                let want: Vec<_> = diagram_points_zp(&faces, &mid, coeff)
                    .into_iter()
                    .filter(|p| p.0 as usize <= max_dim)
                    .collect();
                let got = points(vine_points(&out.vines, s));
                close(
                    &got,
                    &want,
                    1e-9,
                    &format!("Z/{coeff} rips case {case}, t={s}"),
                );
            }
        }
    }
}

/// The minimal 6-vertex triangulation of RP^2 (6 vertices, 15 edges, 10 triangles).
fn rp2_faces() -> Vec<Vec<i32>> {
    let triangles = [
        [0, 1, 2],
        [0, 1, 3],
        [0, 2, 4],
        [0, 3, 5],
        [0, 4, 5],
        [1, 2, 5],
        [1, 3, 4],
        [1, 4, 5],
        [2, 3, 4],
        [2, 3, 5],
    ];
    let mut faces: Vec<Vec<i32>> = Vec::new();
    for t in triangles {
        for mask in 1u32..8 {
            faces.push(
                (0..3)
                    .filter(|&i| mask & (1 << i) != 0)
                    .map(|i| t[i])
                    .collect(),
            );
        }
    }
    faces.sort();
    faces.dedup();
    assert_eq!(faces.len(), 31);
    faces
}

/// Draws a monotone filtration on a 2-complex where vertices, edges and
/// triangles freely interleave in value (while every face <= its cofaces).
fn interleaved_frame(rng: &mut Rng, faces: &[Vec<i32>]) -> Vec<f64> {
    let mut by_face = BTreeMap::new();
    for (i, f) in faces.iter().enumerate() {
        by_face.insert(&f[..], i);
    }
    let mut vals = vec![0.0; faces.len()];
    for dim in 1..=3 {
        for (i, f) in faces.iter().enumerate() {
            if f.len() != dim {
                continue;
            }
            if dim == 1 {
                vals[i] = 10.0 * rng.f64();
            } else {
                let mut base = f64::NEG_INFINITY;
                for drop_i in 0..dim {
                    let facet: Vec<i32> = f
                        .iter()
                        .enumerate()
                        .filter(|&(j, _)| j != drop_i)
                        .map(|(_, &x)| x)
                        .collect();
                    base = base.max(vals[by_face[&facet[..]]]);
                }
                vals[i] = base + 0.05 + 0.45 * rng.f64();
            }
        }
    }
    vals
}

/// Triangulated Moore space M(Z/3, 1), the mod-3 "pseudo-projective plane":
/// a disk whose 9-edge boundary wraps three times around a 3-cycle {0, 1, 2},
/// subdivided with an inner 9-cycle {3..=11} and center vertex 12 (13 vertices,
/// 39 edges, 27 triangles, 79 simplices total).
///
/// Over Z/3: H0 = Z/3, H1 = Z/3, H2 = Z/3.
/// Over Z/p (p != 3): H0 = Z/p, H1 = 0, H2 = 0.
fn moore_z3_faces() -> Vec<Vec<i32>> {
    let center = 12i32;
    let mut triangles = Vec::with_capacity(27);
    for k in 0..9i32 {
        let ak = 3 + k;
        let ak1 = 3 + (k + 1) % 9;
        let bk = k % 3;
        let bk1 = (k + 1) % 3;
        for mut t in [[center, ak, ak1], [ak, bk, bk1], [ak, ak1, bk1]] {
            t.sort_unstable();
            triangles.push(t);
        }
    }
    let mut faces: Vec<Vec<i32>> = Vec::new();
    for t in triangles {
        for mask in 1u32..8 {
            faces.push(
                (0..3)
                    .filter(|&i| mask & (1 << i) != 0)
                    .map(|i| t[i])
                    .collect(),
            );
        }
    }
    faces.sort();
    faces.dedup();
    assert_eq!(faces.len(), 79);
    faces
}

#[test]
fn zp_rp2_torsion_homotopy() {
    let faces = rp2_faces();
    let (v, o) = flat(&faces);
    let mut rng = Rng(0x0029_2702_510a);
    // Three monotone frames on RP^2 where vertices, edges and triangles all
    // interleave and cross one another during the homotopy.
    let frames = vec![
        interleaved_frame(&mut rng, &faces),
        interleaved_frame(&mut rng, &faces),
        interleaved_frame(&mut rng, &faces),
    ];
    let v2 = simplicial_vineyard(&v, &o, &slices(&frames), 0.0, 2, None).unwrap();
    let v3 = simplicial_vineyard(&v, &o, &slices(&frames), 0.0, 3, None).unwrap();
    let v5 = simplicial_vineyard(&v, &o, &slices(&frames), 0.0, 5, None).unwrap();
    let v_big = simplicial_vineyard(&v, &o, &slices(&frames), 0.0, 2_147_483_647, None).unwrap();

    // Essential classes of RP^2: Z/2 has H0, H1, H2; odd primes have H0 only.
    let essential_dims = |vy: &Vineyard| -> Vec<u32> {
        let mut d: Vec<u32> = (0..vy.len())
            .filter(|&i| vy.deaths[vy.offsets[i] as usize] == f64::INFINITY)
            .map(|i| vy.dims[i])
            .collect();
        d.sort_unstable();
        d
    };
    assert_eq!(essential_dims(&v2), vec![0, 1, 2]);
    assert_eq!(essential_dims(&v3), vec![0]);
    assert_eq!(essential_dims(&v5), vec![0]);
    assert_eq!(essential_dims(&v_big), vec![0]);
    assert_ne!(v2, v3, "RP^2 vineyards must differ between Z/2 and Z/3");

    // Check every transposition of the homotopy over every prime, verify all
    // dimension pairs cross, verify Case 3.1 with a triangle occurs over Z/2,
    // and verify non-unit coefficients (outside {1, p - 1}) occur for p >= 5.
    let (cells, _, later) = in_order(&faces, &frames);
    for (coeff, vy) in [(2, &v2), (3, &v3), (5, &v5), (2_147_483_647, &v_big)] {
        let mut saw_non_unit = false;
        let mut swaps = 0u64;
        let mut dim_pairs: BTreeMap<(u32, u32), u64> = BTreeMap::new();
        let mut tri_case3_1 = 0u64;
        vineyard_with(
            &cells.view(),
            &slices(&later),
            0.0,
            coeff,
            None,
            |dec, i, _, outcome| {
                swaps += 1;
                let (c0, c1) = (dec.cell_at(i), dec.cell_at(i + 1));
                let (d0, d1) = (dec.dimension(c0), dec.dimension(c1));
                *dim_pairs.entry((d0.min(d1), d0.max(d1))).or_insert(0) += 1;
                if d0 == 2
                    && d1 == 2
                    && outcome == Transposition::Switched
                    && matches!(dec.role(c0), Role::Destroyer { .. })
                    && matches!(dec.role(c1), Role::Creator { .. })
                {
                    tri_case3_1 += 1;
                }
                let ctx = format!("RP2 Z/{coeff} swap {swaps}");
                check_invariants(dec, &ctx);
                assert_eq!(
                    pairing(dec),
                    oracle_pairing_with(dec, &cells, coeff),
                    "{ctx}"
                );
                if coeff >= 5 {
                    let p = coeff as u32;
                    for c in 0..dec.num_cells() {
                        if let Some(rc) = dec.r_coefs(c) {
                            if rc.iter().any(|&x| x != 1 && x != p - 1) {
                                saw_non_unit = true;
                            }
                        }
                        if let Some(uc) = dec.u_coefs(c) {
                            if uc.iter().any(|&x| x != 1 && x != p - 1) {
                                saw_non_unit = true;
                            }
                        }
                    }
                }
            },
        )
        .unwrap();
        assert!(swaps > 20, "RP2 homotopy made too few swaps ({swaps})");
        for pair in [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)] {
            assert!(
                dim_pairs.get(&pair).copied().unwrap_or(0) > 0,
                "RP2 Z/{coeff}: no transposition of dimension pair {pair:?} (counts: {dim_pairs:?})"
            );
        }
        if coeff == 2 {
            assert!(
                tri_case3_1 > 0,
                "RP2 Z/2: expected at least one Case 3.1 transposition with a triangle"
            );
        }
        if coeff >= 5 {
            assert!(
                saw_non_unit,
                "RP2 over Z/{coeff} never produced a non-{{1, p-1}} coefficient"
            );
        }
        // Match persistence_diagram_auto at every frame and at interior times.
        for (m, f) in frames.iter().enumerate() {
            let got = points(vine_points(vy, m as f64));
            let want = diagram_points_zp(&faces, f, coeff);
            assert_eq!(got, want, "RP2 Z/{coeff} frame {m}");
        }
        for time in [0.25f64, 0.5, 0.75, 1.3, 1.7] {
            let m = time.floor() as usize;
            let s = time - m as f64;
            let mid: Vec<f64> = frames[m]
                .iter()
                .zip(&frames[m + 1])
                .map(|(a, b)| (1.0 - s) * a + s * b)
                .collect();
            let got = points(vine_points(vy, time));
            let want = diagram_points_zp(&faces, &mid, coeff);
            close(&got, &want, 1e-9, &format!("RP2 Z/{coeff} t={time}"));
        }
        // Confirm Z/2 and Z/3 diagrams actually differ at every frame and interior time.
        if coeff == 3 {
            for time in [0.0, 0.5, 1.0, 1.5, 2.0] {
                assert_ne!(
                    points(vine_points(&v2, time)),
                    points(vine_points(&v3, time)),
                    "RP2 diagrams should differ at t={time}"
                );
            }
        }
    }
}

#[test]
fn zp_moore_z3_torsion_homotopy() {
    let faces = moore_z3_faces();
    // First verify the triangulation's homology over Z/2, Z/3 and Z/5:
    // M(Z/3, 1) has H0, H1, H2 over Z/3 and only H0 over Z/2 and Z/5.
    let constant = vec![0.0; faces.len()];
    let ess_of_diagram = |coeff: i32| -> Vec<u32> {
        let mut d: Vec<u32> = diagram_points_zp(&faces, &constant, coeff)
            .into_iter()
            .filter(|&(_, _, death)| death == f64::INFINITY)
            .map(|(dim, _, _)| dim)
            .collect();
        d.sort_unstable();
        d
    };
    assert_eq!(ess_of_diagram(2), vec![0], "M(Z/3, 1) over Z/2");
    assert_eq!(ess_of_diagram(3), vec![0, 1, 2], "M(Z/3, 1) over Z/3");
    assert_eq!(ess_of_diagram(5), vec![0], "M(Z/3, 1) over Z/5");

    let (v, o) = flat(&faces);
    let mut rng = Rng(0x0003_7025_100a);
    let frames = vec![
        interleaved_frame(&mut rng, &faces),
        interleaved_frame(&mut rng, &faces),
        interleaved_frame(&mut rng, &faces),
    ];
    let v2 = simplicial_vineyard(&v, &o, &slices(&frames), 0.0, 2, None).unwrap();
    let v3 = simplicial_vineyard(&v, &o, &slices(&frames), 0.0, 3, None).unwrap();
    let v5 = simplicial_vineyard(&v, &o, &slices(&frames), 0.0, 5, None).unwrap();
    let v_big = simplicial_vineyard(&v, &o, &slices(&frames), 0.0, 2_147_483_647, None).unwrap();

    let essential_dims = |vy: &Vineyard| -> Vec<u32> {
        let mut d: Vec<u32> = (0..vy.len())
            .filter(|&i| vy.deaths[vy.offsets[i] as usize] == f64::INFINITY)
            .map(|i| vy.dims[i])
            .collect();
        d.sort_unstable();
        d
    };
    assert_eq!(essential_dims(&v2), vec![0]);
    assert_eq!(essential_dims(&v3), vec![0, 1, 2]);
    assert_eq!(essential_dims(&v5), vec![0]);
    assert_eq!(essential_dims(&v_big), vec![0]);
    assert_ne!(
        v3, v2,
        "M(Z/3, 1) vineyards must differ between Z/3 and Z/2"
    );
    assert_ne!(
        v3, v5,
        "M(Z/3, 1) vineyards must differ between Z/3 and Z/5"
    );

    let (cells, _, later) = in_order(&faces, &frames);
    for (coeff, vy) in [(2, &v2), (3, &v3), (5, &v5), (2_147_483_647, &v_big)] {
        let mut saw_non_unit = false;
        let mut swaps = 0u64;
        let mut dim_pairs: BTreeMap<(u32, u32), u64> = BTreeMap::new();
        let mut tri_case3_1 = 0u64;
        vineyard_with(
            &cells.view(),
            &slices(&later),
            0.0,
            coeff,
            None,
            |dec, i, _, outcome| {
                swaps += 1;
                let (c0, c1) = (dec.cell_at(i), dec.cell_at(i + 1));
                let (d0, d1) = (dec.dimension(c0), dec.dimension(c1));
                *dim_pairs.entry((d0.min(d1), d0.max(d1))).or_insert(0) += 1;
                if d0 == 2
                    && d1 == 2
                    && outcome == Transposition::Switched
                    && matches!(dec.role(c0), Role::Destroyer { .. })
                    && matches!(dec.role(c1), Role::Creator { .. })
                {
                    tri_case3_1 += 1;
                }
                let ctx = format!("Moore(Z/3) Z/{coeff} swap {swaps}");
                check_invariants(dec, &ctx);
                assert_eq!(
                    pairing(dec),
                    oracle_pairing_with(dec, &cells, coeff),
                    "{ctx}"
                );
                if coeff >= 5 {
                    let p = coeff as u32;
                    for c in 0..dec.num_cells() {
                        if let Some(rc) = dec.r_coefs(c) {
                            if rc.iter().any(|&x| x != 1 && x != p - 1) {
                                saw_non_unit = true;
                            }
                        }
                        if let Some(uc) = dec.u_coefs(c) {
                            if uc.iter().any(|&x| x != 1 && x != p - 1) {
                                saw_non_unit = true;
                            }
                        }
                    }
                }
            },
        )
        .unwrap();
        assert!(
            swaps > 50,
            "Moore(Z/3) homotopy made too few swaps ({swaps})"
        );
        for pair in [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)] {
            assert!(
                dim_pairs.get(&pair).copied().unwrap_or(0) > 0,
                "Moore(Z/3) Z/{coeff}: no transposition of dimension pair {pair:?} (counts: {dim_pairs:?})"
            );
        }
        if coeff == 3 {
            assert!(
                tri_case3_1 > 0,
                "Moore(Z/3) Z/3: expected at least one Case 3.1 transposition with a triangle"
            );
        }
        if coeff >= 5 {
            assert!(
                saw_non_unit,
                "Moore(Z/3) over Z/{coeff} never produced a non-{{1, p-1}} coefficient"
            );
        }
        for (m, f) in frames.iter().enumerate() {
            let got = points(vine_points(vy, m as f64));
            let want = diagram_points_zp(&faces, f, coeff);
            assert_eq!(got, want, "Moore(Z/3) Z/{coeff} frame {m}");
        }
        for time in [0.25f64, 0.5, 0.75, 1.3, 1.7] {
            let m = time.floor() as usize;
            let s = time - m as f64;
            let mid: Vec<f64> = frames[m]
                .iter()
                .zip(&frames[m + 1])
                .map(|(a, b)| (1.0 - s) * a + s * b)
                .collect();
            let got = points(vine_points(vy, time));
            let want = diagram_points_zp(&faces, &mid, coeff);
            close(&got, &want, 1e-9, &format!("Moore(Z/3) Z/{coeff} t={time}"));
        }
    }
    for time in [0.0, 0.25, 0.5, 1.0, 1.5, 2.0] {
        assert_ne!(
            points(vine_points(&v3, time)),
            points(vine_points(&v5, time)),
            "Moore(Z/3) diagrams must differ between Z/3 and Z/5 at t={time}"
        );
        assert_ne!(
            points(vine_points(&v3, time)),
            points(vine_points(&v2, time)),
            "Moore(Z/3) diagrams must differ between Z/3 and Z/2 at t={time}"
        );
    }
}

#[test]
fn near_max_values_stay_finite() {
    let faces = vec![
        vec![0],
        vec![1],
        vec![2],
        vec![0, 1],
        vec![1, 2],
        vec![0, 2],
        vec![0, 1, 2],
    ];
    let (v, o) = flat(&faces);
    let m = f64::MAX;
    // All values near f64::MAX with crossings in vertices and edges so switches
    // happen at interior times and interpolate near f64::MAX.
    let frames = vec![
        vec![m * 0.6, m * 0.8, m * 0.7, m * 0.9, m * 0.95, m * 0.85, m],
        vec![
            m * 0.85,
            m * 0.65,
            m * 0.75,
            m * 0.92,
            m * 0.88,
            m * 0.98,
            m,
        ],
    ];
    for coeff in [2, 3] {
        let rep_times = [0.0, 0.25, 0.5, 0.75, 1.0];
        let vy = simplicial_vineyard(
            &v,
            &o,
            &slices(&frames),
            0.0,
            coeff,
            Some(RepresentativesRequest {
                times: &rep_times,
                dims: None,
            }),
        )
        .unwrap();
        assert!(vy.switches > 0, "expected switches near f64::MAX");
        let mut essential = 0usize;
        let mut is_vine_ess = vec![false; vy.len()];
        for (vi, ess_slot) in is_vine_ess.iter_mut().enumerate() {
            let (a, b) = (vy.offsets[vi] as usize, vy.offsets[vi + 1] as usize);
            let is_ess = vy.death_cells[a] == u32::MAX;
            *ess_slot = is_ess;
            if is_ess {
                essential += 1;
            }
            for k in a..b {
                assert!(
                    vy.births[k].is_finite(),
                    "Z/{coeff} vine {vi} breakpoint {k}: non-finite birth {}",
                    vy.births[k]
                );
                if is_ess {
                    assert_eq!(vy.death_cells[k], u32::MAX);
                    assert_eq!(vy.deaths[k], f64::INFINITY);
                } else {
                    assert_ne!(vy.death_cells[k], u32::MAX);
                    assert!(
                        vy.deaths[k].is_finite(),
                        "Z/{coeff} vine {vi} breakpoint {k} at t={}: finite death turned {}",
                        vy.times[k],
                        vy.deaths[k]
                    );
                }
            }
        }
        assert_eq!(
            essential, 1,
            "filled triangle has exactly one essential H0 class"
        );
        let reps = vy.representatives.as_ref().unwrap();
        assert!(!reps.is_empty());
        for r in 0..reps.len() {
            assert!(reps.births[r].is_finite());
            if is_vine_ess[reps.vines[r] as usize] {
                assert_eq!(reps.deaths[r], f64::INFINITY);
            } else {
                assert!(
                    reps.deaths[r].is_finite(),
                    "Z/{coeff} rep {r} at t={}: finite death turned {}",
                    reps.times[r],
                    reps.deaths[r]
                );
            }
        }
    }
}

#[test]
fn zp_bad_coeff_errors() {
    use topolab_tda::vineyard::{cubical_vineyard, rips_vineyard};
    let cells = triangle(&["0", "1", "01"]);
    let view = cells.view();
    for bad in [-2, 0, 1, 4, 9, 15, 2_147_483_645] {
        let want = persistence_diagram(&view, bad).unwrap_err();
        assert_eq!(Decomposition::new(&view, bad).unwrap_err(), want);
        assert_eq!(vineyard(&view, &[], 0.0, bad, None).unwrap_err(), want);
        assert_eq!(
            vineyard_with(&view, &[], 0.0, bad, None, |_, _, _, _| {}).unwrap_err(),
            want
        );
        assert_eq!(
            simplicial_vineyard(&[], &[0], &[&[]], 0.0, bad, None).unwrap_err(),
            want
        );
        assert_eq!(
            cubical_vineyard(&[2], &[&[0.0, 1.0]], 0.0, bad, None).unwrap_err(),
            want
        );
        assert_eq!(
            rips_vineyard(&[&[0.0, 0.0]], 2, 1.0, 1, 0.0, bad, None).unwrap_err(),
            want
        );
    }
}

// ---------------------------------------------------------------------------
// Representative cycles at chosen times (Phase 2)
// ---------------------------------------------------------------------------

fn mod_norm(x: i64, p: u64) -> u64 {
    x.rem_euclid(p as i64) as u64
}

fn mod_inv(a: u64, p: u64) -> u64 {
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (p as i128, a as i128);
    while new_r != 0 {
        let q = r / new_r;
        (t, new_t) = (new_t, t - q * new_t);
        (r, new_r) = (new_r, r - q * new_r);
    }
    assert_eq!(r, 1, "{a} is not invertible mod {p}");
    if t < 0 {
        t += p as i128;
    }
    t as u64
}

type SparseVec = BTreeMap<u32, u64>;

/// Sparse column-echelon basis over Z/p for cycle, bounding-chain, and
/// homology-independence rank checks.
struct BasisZp {
    p: u64,
    pivots: BTreeMap<u32, SparseVec>,
}

impl BasisZp {
    fn new(p: u64) -> Self {
        Self {
            p,
            pivots: BTreeMap::new(),
        }
    }

    fn reduce(&self, mut col: BTreeMap<u32, u64>) -> BTreeMap<u32, u64> {
        let p = self.p;
        while let Some((&low, &val)) = col.iter().next_back() {
            let Some(piv) = self.pivots.get(&low) else {
                break;
            };
            // Pivot is normalized so piv[low] == 1; subtract val * piv.
            let factor = (p - val) % p;
            for (&r, &pv) in piv {
                let cur = col.get(&r).copied().unwrap_or(0);
                let next = (cur + factor * pv) % p;
                if next == 0 {
                    col.remove(&r);
                } else {
                    col.insert(r, next);
                }
            }
        }
        col
    }

    fn in_span(&self, col: BTreeMap<u32, u64>) -> bool {
        self.reduce(col).is_empty()
    }

    fn insert(&mut self, col: BTreeMap<u32, u64>) -> bool {
        let mut r = self.reduce(col);
        let Some((&low, &val)) = r.iter().next_back() else {
            return false;
        };
        let inv = mod_inv(val, self.p);
        for v in r.values_mut() {
            *v = (*v * inv) % self.p;
        }
        self.pivots.insert(low, r);
        true
    }

    fn rank(&self) -> usize {
        self.pivots.len()
    }
}

/// Cellular complex description keyed by external cell IDs (simplex indices or
/// cubical bitmap positions), with exact signed boundaries and per-frame values.
struct RepComplex {
    dims: BTreeMap<u32, u32>,
    boundaries: BTreeMap<u32, Vec<(u32, i32)>>,
    frames: Vec<BTreeMap<u32, f64>>,
}

impl RepComplex {
    fn from_simplicial(faces: &[Vec<i32>], frames: &[Vec<f64>]) -> Self {
        let mut by_face: BTreeMap<Vec<i32>, u32> = BTreeMap::new();
        let mut sorted_faces: Vec<Vec<i32>> = Vec::with_capacity(faces.len());
        for (i, f) in faces.iter().enumerate() {
            let mut s = f.clone();
            s.sort_unstable();
            by_face.insert(s.clone(), i as u32);
            sorted_faces.push(s);
        }
        let mut dims = BTreeMap::new();
        let mut boundaries = BTreeMap::new();
        for (i, f) in sorted_faces.iter().enumerate() {
            let d = f.len() as u32 - 1;
            dims.insert(i as u32, d);
            let mut bd = Vec::new();
            if d > 0 {
                for drop_j in 0..f.len() {
                    let facet: Vec<i32> = f
                        .iter()
                        .enumerate()
                        .filter(|&(j, _)| j != drop_j)
                        .map(|(_, &x)| x)
                        .collect();
                    let fid = by_face[&facet];
                    let sign = if drop_j % 2 == 0 { 1 } else { -1 };
                    bd.push((fid, sign));
                }
            }
            boundaries.insert(i as u32, bd);
        }
        let frames = frames
            .iter()
            .map(|f| f.iter().enumerate().map(|(i, &v)| (i as u32, v)).collect())
            .collect();
        Self {
            dims,
            boundaries,
            frames,
        }
    }

    fn from_cubical(shape: &[usize], frames: &[Vec<f64>]) -> Self {
        let grid0 = cubical_cells(shape, &frames[0]).unwrap();
        let view0 = CubicalView::new(shape, &grid0).unwrap();
        let mut dims = BTreeMap::new();
        let mut boundaries = BTreeMap::new();
        let mut buf = Vec::new();
        for k in 0..view0.num_cells() {
            let pos = grid0.cells[k as usize];
            let d = view0.dimension(k);
            dims.insert(pos, d);
            let mut bd = Vec::new();
            if d > 0 {
                for (j, &fk) in view0.facets(k, &mut buf).iter().enumerate() {
                    let sign = if j % 2 == 0 { 1 } else { -1 };
                    bd.push((grid0.cells[fk as usize], sign));
                }
            }
            boundaries.insert(pos, bd);
        }
        let frame_maps = frames
            .iter()
            .map(|f| {
                let g = cubical_cells(shape, f).unwrap();
                g.cells
                    .iter()
                    .copied()
                    .zip(g.values.iter().copied())
                    .collect()
            })
            .collect();
        Self {
            dims,
            boundaries,
            frames: frame_maps,
        }
    }

    fn value_at(&self, cell: u32, time: f64) -> f64 {
        if self.frames.len() == 1 {
            return self.frames[0][&cell];
        }
        let last = self.frames.len() - 1;
        let m = (time.floor() as usize).min(last - 1);
        let s = time - m as f64;
        if s == 0.0 {
            self.frames[m][&cell]
        } else if s == 1.0 {
            self.frames[m + 1][&cell]
        } else {
            let a = self.frames[m][&cell];
            let b = self.frames[m + 1][&cell];
            (1.0 - s) * a + s * b
        }
    }

    fn boundary_col(&self, cell: u32, p: u64) -> BTreeMap<u32, u64> {
        let mut col = BTreeMap::new();
        for &(f, s) in &self.boundaries[&cell] {
            let c = mod_norm(i64::from(s), p);
            let e = col.entry(f).or_insert(0);
            *e = (*e + c) % p;
            if *e == 0 {
                col.remove(&f);
            }
        }
        col
    }
}

/// Checks every required property of `reps` on `cx` over `Z/coeff`:
/// 1. Structural invariants, ordering by requested time then vine, completeness,
///    and coefficient range `(-p/2, p/2]` (all 1 over Z/2).
/// 2. Cycle property: `partial(rep) == 0 mod p`.
/// 3. Birth filtration bound: every cell has value `<= birth` at `t` (exact at
///    frames, `<= birth + tol` at interior/switch times), and contains the
///    vine's active creator cell at `t`.
/// 4. Finite death bound: for finite classes, `rep` lies in the image of the
///    boundary of `(dim + 1)`-cells with value `<= death` at `t`.
/// 5. Homology independence: for each requested time `t`, dimension `d`, and
///    each birth level `w`, the representatives of classes with
///    `birth <= w < death` are linearly independent modulo boundaries of
///    `(d + 1)`-cells with value `<= w` over `Z/p`.
#[allow(clippy::too_many_arguments)]
fn check_representatives(
    cx: &RepComplex,
    vy: &Vineyard,
    reps: &VineyardRepresentatives,
    req_times: &[f64],
    req_dims: Option<&[u32]>,
    coeff: i32,
    full_basis: bool,
    ctx: &str,
) {
    let p = u64::from(coeff as u32);
    let count = reps.len();
    assert_eq!(reps.times.len(), count, "{ctx}: times len");
    assert_eq!(reps.vines.len(), count, "{ctx}: vines len");
    assert_eq!(reps.dims.len(), count, "{ctx}: dims len");
    assert_eq!(reps.births.len(), count, "{ctx}: births len");
    assert_eq!(reps.deaths.len(), count, "{ctx}: deaths len");
    assert_eq!(reps.offsets.len(), count + 1, "{ctx}: offsets len");
    assert_eq!(reps.offsets[0], 0, "{ctx}: offsets[0]");
    assert_eq!(
        reps.offsets[count] as usize,
        reps.cells.len(),
        "{ctx}: offsets end"
    );
    assert_eq!(
        reps.cells.len(),
        reps.coefficients.len(),
        "{ctx}: cells/coefs len"
    );

    let dim_ok = |d: u32| req_dims.is_none_or(|ds| ds.contains(&d));
    let active_breakpoint = |v: usize, t: f64| -> usize {
        let (a, b) = (vy.offsets[v] as usize, vy.offsets[v + 1] as usize);
        let mut k = a;
        while k + 1 < b && vy.times[k + 1] <= t {
            k += 1;
        }
        k
    };

    // Walk through requested times in exact order and partition `reps`.
    let mut cursor = 0usize;
    for (ti, &orig_t) in req_times.iter().enumerate() {
        let t = orig_t + 0.0;
        let is_frame = t.fract() == 0.0;
        let tol_for = |val: f64| {
            if is_frame {
                0.0
            } else {
                1e-12 * (1.0 + val.abs())
            }
        };

        // Expected alive vines at `t` in requested dimensions, in vine order.
        let mut expected_vines: Vec<(u32, u32, u32, u32, f64, f64)> = Vec::new();
        for v in 0..vy.len() {
            let dim = vy.dims[v];
            if !dim_ok(dim) {
                continue;
            }
            let k = active_breakpoint(v, t);
            let bc = vy.birth_cells[k];
            let dc = vy.death_cells[k];
            let birth = cx.value_at(bc, t);
            let death = if dc == NONE {
                f64::INFINITY
            } else {
                cx.value_at(dc, t)
            };
            if death > birth {
                expected_vines.push((v as u32, dim, bc, dc, birth, death));
            }
        }

        let block_start = cursor;
        let block_end = block_start + expected_vines.len();
        assert!(
            block_end <= count,
            "{ctx}, time[{ti}]={t}: expected {} reps, only {} left",
            expected_vines.len(),
            count - block_start
        );

        let mut by_dim: BTreeMap<u32, Vec<(f64, f64, SparseVec)>> = BTreeMap::new();

        for (offset, &(ev, edim, ebc, edc, ebirth, edeath)) in expected_vines.iter().enumerate() {
            let r = block_start + offset;
            assert_eq!(reps.times[r], t, "{ctx}, rep {r}: time");
            assert_eq!(reps.vines[r], ev, "{ctx}, rep {r}: vine");
            assert_eq!(reps.dims[r], edim, "{ctx}, rep {r}: dim");
            let btol = tol_for(ebirth);
            assert!(
                (reps.births[r] - ebirth).abs() <= btol,
                "{ctx}, rep {r}: birth {} vs {ebirth}",
                reps.births[r]
            );
            if edc == NONE {
                assert_eq!(reps.deaths[r], f64::INFINITY, "{ctx}, rep {r}: essential");
            } else {
                let dtol = tol_for(edeath);
                assert!(
                    (reps.deaths[r] - edeath).abs() <= dtol,
                    "{ctx}, rep {r}: death {} vs {edeath}",
                    reps.deaths[r]
                );
            }

            let (s, e) = (reps.offsets[r] as usize, reps.offsets[r + 1] as usize);
            let cells = &reps.cells[s..e];
            let coefs = &reps.coefficients[s..e];
            assert!(!cells.is_empty(), "{ctx}, rep {r}: empty cycle");
            assert!(
                cells.windows(2).all(|w| w[0] < w[1]),
                "{ctx}, rep {r}: cells not strictly sorted"
            );

            // Check coefficient range, cell dimension, filtration bound, creator membership,
            // and build sparse cycle vector + boundary sum mod p.
            let mut cycle: BTreeMap<u32, u64> = BTreeMap::new();
            let mut boundary: BTreeMap<u32, u64> = BTreeMap::new();
            let mut has_creator = false;
            let birth_bound = reps.births[r] + tol_for(reps.births[r]);
            for (&cell, &coef) in cells.iter().zip(coefs) {
                if p == 2 {
                    assert_eq!(coef, 1, "{ctx}, rep {r}: Z/2 coef must be 1");
                } else {
                    let half = (p / 2) as i32;
                    assert!(
                        coef != 0 && coef >= -half && coef <= half,
                        "{ctx}, rep {r}: coef {coef} outside (-{p}/2, {p}/2]"
                    );
                }
                assert_eq!(
                    cx.dims[&cell], edim,
                    "{ctx}, rep {r}: cell {cell} wrong dim"
                );
                let cval = cx.value_at(cell, t);
                assert!(
                    cval <= birth_bound,
                    "{ctx}, rep {r}: cell {cell} value {cval} > birth {} (+tol) at t={t}",
                    reps.births[r]
                );
                if cell == ebc {
                    has_creator = true;
                }
                let cm = mod_norm(i64::from(coef), p);
                cycle.insert(cell, cm);
                for &(f, sgn) in &cx.boundaries[&cell] {
                    let term = (cm * mod_norm(i64::from(sgn), p)) % p;
                    let entry = boundary.entry(f).or_insert(0);
                    *entry = (*entry + term) % p;
                    if *entry == 0 {
                        boundary.remove(&f);
                    }
                }
            }
            assert!(
                has_creator,
                "{ctx}, rep {r}: cycle {cells:?} lacks creator {ebc} at t={t}"
            );
            assert!(
                boundary.is_empty(),
                "{ctx}, rep {r}: non-zero boundary {boundary:?} mod {p} at t={t}"
            );

            // Finite class: must be the boundary of a chain whose cells all have value <= death.
            if edc != NONE {
                let death_bound = reps.deaths[r] + tol_for(reps.deaths[r]);
                let mut bd_basis = BasisZp::new(p);
                for (&cell, &d) in &cx.dims {
                    if d == edim + 1 && cx.value_at(cell, t) <= death_bound {
                        bd_basis.insert(cx.boundary_col(cell, p));
                    }
                }
                assert!(
                    bd_basis.in_span(cycle.clone()),
                    "{ctx}, rep {r} (vine {ev}, dim {edim}, t={t}): finite rep not a boundary at death {}",
                    reps.deaths[r]
                );
            }

            by_dim
                .entry(edim)
                .or_default()
                .push((reps.births[r], reps.deaths[r], cycle));
        }

        // Homology independence in each dimension at each birth value w:
        // build B(w) with the same tolerance as the cycle bound, assert every
        // alive representative is linearly independent modulo B(w), and at
        // frame times verify the count matches (or when min_persistence > 0,
        // does not exceed) the exact sublevel Betti number beta_d(K_w).
        for (dim, list) in &by_dim {
            let mut levels: Vec<f64> = list.iter().map(|&(b, _, _)| b).collect();
            levels.sort_by(f64::total_cmp);
            levels.dedup();
            for w in levels {
                let wtol = tol_for(w);
                let mut basis = BasisZp::new(p);
                for (&cell, &d) in &cx.dims {
                    if d == dim + 1 && cx.value_at(cell, t) <= w + wtol {
                        basis.insert(cx.boundary_col(cell, p));
                    }
                }
                let base_rank = basis.rank();
                let mut alive_count = 0usize;
                for (b, d, cyc) in list {
                    if *b <= w && *d > w + wtol {
                        alive_count += 1;
                        assert!(
                            basis.insert(cyc.clone()),
                            "{ctx}, t={t}, dim={dim}, w={w}: representative is dependent in homology mod {p}"
                        );
                    }
                }
                if is_frame {
                    let mut count_d = 0usize;
                    let mut d_basis = BasisZp::new(p);
                    for (&cell, &d) in &cx.dims {
                        if d == *dim && cx.value_at(cell, t) <= w {
                            count_d += 1;
                            if *dim > 0 {
                                d_basis.insert(cx.boundary_col(cell, p));
                            }
                        }
                    }
                    let betti_w = count_d - d_basis.rank() - base_rank;
                    if full_basis {
                        assert_eq!(
                            alive_count, betti_w,
                            "{ctx}, t={t}, dim={dim}, w={w}: alive representatives do not span H_{dim}(K_w)"
                        );
                    } else {
                        assert!(
                            alive_count <= betti_w,
                            "{ctx}, t={t}, dim={dim}, w={w}: alive_count {alive_count} > betti {betti_w}"
                        );
                    }
                }
            }
        }

        cursor = block_end;
    }
    assert_eq!(cursor, count, "{ctx}: trailing extra representatives");
}

#[test]
fn representatives_simplicial_zp() {
    for coeff in [2, 3, 5, 2_147_483_647] {
        let mut rng = Rng(0x5e95_0000_0000 ^ (coeff as u64));
        for case in 0..35 {
            let faces = random_simplices(&mut rng, 8);
            let ties = case % 2 == 0;
            let frame_count = rng.range(2, 4);
            let frames = random_frames(&mut rng, &faces, frame_count, ties);
            let (v, o) = flat(&faces);
            let base = simplicial_vineyard(&v, &o, &slices(&frames), 0.0, coeff, None).unwrap();
            assert!(base.representatives.is_none());

            // Collect frames, interior times, and exact switch times.
            let mut times: Vec<f64> = (0..frame_count).map(|m| m as f64).collect();
            times.push(0.25);
            times.push(0.5);
            if frame_count >= 3 {
                times.push(1.375);
            }
            let mut switches: Vec<f64> = base
                .times
                .iter()
                .copied()
                .filter(|t| t.fract() != 0.0)
                .collect();
            switches.sort_by(f64::total_cmp);
            switches.dedup();
            // Sample up to 6 exact switch times (first, middle, last, etc.).
            if !switches.is_empty() {
                for idx in 0..switches.len().min(6) {
                    times.push(switches[idx * switches.len() / switches.len().min(6)]);
                }
            }

            let req = RepresentativesRequest {
                times: &times,
                dims: None,
            };
            let out = simplicial_vineyard(&v, &o, &slices(&frames), 0.0, coeff, Some(req)).unwrap();
            let reps = out
                .representatives
                .as_ref()
                .expect("representatives present");
            // Vines themselves are identical with or without representatives.
            assert_eq!(out.dims, base.dims);
            assert_eq!(out.offsets, base.offsets);
            assert_eq!(out.times, base.times);
            assert_eq!(out.births, base.births);
            assert_eq!(out.deaths, base.deaths);
            assert_eq!(out.birth_cells, base.birth_cells);
            assert_eq!(out.death_cells, base.death_cells);

            let cx = RepComplex::from_simplicial(&faces, &frames);
            check_representatives(
                &cx,
                &out,
                reps,
                &times,
                None,
                coeff,
                true,
                &format!("simplicial Z/{coeff} case {case}"),
            );
        }
    }
}

#[test]
fn representatives_essential_and_torsion() {
    // 1. RP^2 homotopy: essential H0/H1/H2 over Z/2; essential H0 and finite
    //    torsion H1 over Z/3, Z/5, Z/2147483647.
    let faces = rp2_faces();
    let (v, o) = flat(&faces);
    let mut rng = Rng(0x292_5e95);
    let frames = random_frames(&mut rng, &faces, 3, false);
    let cx = RepComplex::from_simplicial(&faces, &frames);

    for coeff in [2, 3, 5, 2_147_483_647] {
        let base = simplicial_vineyard(&v, &o, &slices(&frames), 0.0, coeff, None).unwrap();
        let mut times = vec![0.0, 0.3, 0.5, 1.0, 1.4, 2.0];
        let mut sw: Vec<f64> = base
            .times
            .iter()
            .copied()
            .filter(|t| t.fract() != 0.0)
            .collect();
        sw.sort_by(f64::total_cmp);
        sw.dedup();
        times.extend(sw.iter().copied().take(8));

        let req = RepresentativesRequest {
            times: &times,
            dims: None,
        };
        let out = simplicial_vineyard(&v, &o, &slices(&frames), 0.0, coeff, Some(req)).unwrap();
        let reps = out.representatives.as_ref().unwrap();
        check_representatives(
            &cx,
            &out,
            reps,
            &times,
            None,
            coeff,
            true,
            &format!("RP2 Z/{coeff}"),
        );
        // Verify essential dims present in representatives at t = 0.5.
        let mut ess_dims: Vec<u32> = (0..reps.len())
            .filter(|&r| reps.times[r] == 0.5 && reps.deaths[r] == f64::INFINITY)
            .map(|r| reps.dims[r])
            .collect();
        ess_dims.sort_unstable();
        if coeff == 2 {
            assert_eq!(ess_dims, vec![0, 1, 2]);
        } else {
            assert_eq!(ess_dims, vec![0]);
        }
    }

    // 2. Moore space M(Z/3, 1): essential H0/H1/H2 over Z/3; essential H0 only
    //    over Z/2, Z/5, Z/2147483647.
    let mfaces = moore_z3_faces();
    let (mv, mo) = flat(&mfaces);
    let mframes = vec![
        interleaved_frame(&mut rng, &mfaces),
        interleaved_frame(&mut rng, &mfaces),
        interleaved_frame(&mut rng, &mfaces),
    ];
    let mcx = RepComplex::from_simplicial(&mfaces, &mframes);
    for coeff in [2, 3, 5, 2_147_483_647] {
        let base = simplicial_vineyard(&mv, &mo, &slices(&mframes), 0.0, coeff, None).unwrap();
        let mut times = vec![0.0, 0.35, 0.5, 1.0, 1.6, 2.0];
        let mut sw: Vec<f64> = base
            .times
            .iter()
            .copied()
            .filter(|t| t.fract() != 0.0)
            .collect();
        sw.sort_by(f64::total_cmp);
        sw.dedup();
        times.extend(sw.iter().copied().take(6));

        let req = RepresentativesRequest {
            times: &times,
            dims: None,
        };
        let out = simplicial_vineyard(&mv, &mo, &slices(&mframes), 0.0, coeff, Some(req)).unwrap();
        let reps = out.representatives.as_ref().unwrap();
        check_representatives(
            &mcx,
            &out,
            reps,
            &times,
            None,
            coeff,
            true,
            &format!("Moore(Z/3) Z/{coeff}"),
        );
        let mut ess_dims: Vec<u32> = (0..reps.len())
            .filter(|&r| reps.times[r] == 0.5 && reps.deaths[r] == f64::INFINITY)
            .map(|r| reps.dims[r])
            .collect();
        ess_dims.sort_unstable();
        if coeff == 3 {
            assert_eq!(ess_dims, vec![0, 1, 2]);
        } else {
            assert_eq!(ess_dims, vec![0]);
        }
    }

    // 3. Hollow 2-sphere (boundary of a tetrahedron) + two disjoint loops
    //    (essential H0, two essential H1, and essential H2) over Z/2, Z/3,
    //    and Z/2147483647 — exercises essential dim >= 1 back-substitution
    //    with multiple simultaneous essential classes and odd-prime signs.
    let sphere_and_loops: Vec<Vec<i32>> = vec![
        // Hollow tetrahedron on vertices 0..4
        vec![0],
        vec![1],
        vec![2],
        vec![3],
        vec![0, 1],
        vec![0, 2],
        vec![0, 3],
        vec![1, 2],
        vec![1, 3],
        vec![2, 3],
        vec![0, 1, 2],
        vec![0, 1, 3],
        vec![0, 2, 3],
        vec![1, 2, 3],
        // Two triangles sharing vertex 0 as a wedge of two circles (hollow)
        vec![4],
        vec![5],
        vec![0, 4],
        vec![0, 5],
        vec![4, 5],
        vec![6],
        vec![7],
        vec![0, 6],
        vec![0, 7],
        vec![6, 7],
    ];
    let (sv, so) = flat(&sphere_and_loops);
    let sframes = random_frames(&mut rng, &sphere_and_loops, 3, false);
    let scx = RepComplex::from_simplicial(&sphere_and_loops, &sframes);

    for coeff in [2, 3, 2_147_483_647] {
        let base = simplicial_vineyard(&sv, &so, &slices(&sframes), 0.0, coeff, None).unwrap();
        let mut times = vec![0.0, 0.5, 1.0, 1.5, 2.0];
        let mut sw: Vec<f64> = base
            .times
            .iter()
            .copied()
            .filter(|t| t.fract() != 0.0)
            .collect();
        sw.sort_by(f64::total_cmp);
        sw.dedup();
        times.extend(sw.iter().copied().take(8));

        let req = RepresentativesRequest {
            times: &times,
            dims: None,
        };
        let out = simplicial_vineyard(&sv, &so, &slices(&sframes), 0.0, coeff, Some(req)).unwrap();
        let reps = out.representatives.as_ref().unwrap();
        check_representatives(
            &scx,
            &out,
            reps,
            &times,
            None,
            coeff,
            true,
            &format!("sphere+loops Z/{coeff}"),
        );
        // Must have essential H0 (1), essential H1 (2), essential H2 (1) at every time.
        let mut ess_at_mid: Vec<u32> = (0..reps.len())
            .filter(|&r| reps.times[r] == 0.5 && reps.deaths[r] == f64::INFINITY)
            .map(|r| reps.dims[r])
            .collect();
        ess_at_mid.sort_unstable();
        assert_eq!(ess_at_mid, vec![0, 1, 1, 2], "Z/{coeff}");
    }
}

#[test]
fn representatives_cubical_zp() {
    use topolab_tda::vineyard::cubical_vineyard;
    for coeff in [2, 3, 5] {
        let mut rng = Rng(0xc0b3_5e95 ^ (coeff as u64));
        for case in 0..16 {
            let shape: Vec<usize> = if case == 0 {
                vec![5, 5]
            } else if case % 4 == 3 {
                vec![2, 3, 2]
            } else {
                vec![rng.range(2, 4), rng.range(2, 4)]
            };
            let pixels: usize = shape.iter().product();
            let ties = case % 2 == 0;
            let frames: Vec<Vec<f64>> = if case == 0 {
                // Two 5x5 rings with shifting hole peak values.
                vec![
                    vec![
                        10.0, 10.0, 10.0, 10.0, 10.0, 10.0, 0.0, 0.0, 0.0, 10.0, 10.0, 0.0, 8.0,
                        0.0, 10.0, 10.0, 0.0, 0.0, 0.0, 10.0, 10.0, 10.0, 10.0, 10.0, 10.0,
                    ],
                    vec![
                        5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 1.0, 1.0, 1.0, 5.0, 5.0, 1.0, 12.0, 1.0, 5.0,
                        5.0, 1.0, 1.0, 1.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0,
                    ],
                ]
            } else {
                (0..3)
                    .map(|_| {
                        (0..pixels)
                            .map(|_| if ties { rng.below(4) as f64 } else { rng.f64() })
                            .collect()
                    })
                    .collect()
            };
            let base = cubical_vineyard(&shape, &slices(&frames), 0.0, coeff, None).unwrap();
            let mut times: Vec<f64> = (0..frames.len()).map(|m| m as f64).collect();
            times.push(0.5);
            if frames.len() >= 3 {
                times.push(1.25);
            }
            let mut sw: Vec<f64> = base
                .times
                .iter()
                .copied()
                .filter(|t| t.fract() != 0.0)
                .collect();
            sw.sort_by(f64::total_cmp);
            sw.dedup();
            times.extend(sw.iter().copied().take(4));

            let req = RepresentativesRequest {
                times: &times,
                dims: None,
            };
            let out = cubical_vineyard(&shape, &slices(&frames), 0.0, coeff, Some(req)).unwrap();
            let reps = out.representatives.as_ref().unwrap();
            let cx = RepComplex::from_cubical(&shape, &frames);
            check_representatives(
                &cx,
                &out,
                reps,
                &times,
                None,
                coeff,
                true,
                &format!("cubical Z/{coeff} case {case}"),
            );
        }
    }
}

#[test]
fn representatives_rips_zp() {
    use topolab_tda::vineyard::rips_vineyard;
    for coeff in [2, 3, 2_147_483_647] {
        let mut rng = Rng(0x2195_5e95 ^ (coeff as u64));
        for case in 0..8 {
            let dim = 2 + (case % 2);
            let n = 6 + (case % 3);
            let max_dim = 1 + (case % 2);
            let threshold = if case % 2 == 0 { f64::INFINITY } else { 0.55 };
            let mut clouds: Vec<Vec<f64>> = vec![(0..n * dim).map(|_| rng.f64()).collect()];
            for _ in 0..2 {
                let last = clouds.last().unwrap().clone();
                clouds.push(
                    last.iter()
                        .map(|x| x + 0.2 * (2.0 * rng.f64() - 1.0))
                        .collect(),
                );
            }
            let base =
                rips_vineyard(&slices(&clouds), dim, threshold, max_dim, 0.0, coeff, None).unwrap();
            let mut times = vec![0.0, 0.5, 1.0, 1.5, 2.0];
            let mut sw: Vec<f64> = base
                .vines
                .times
                .iter()
                .copied()
                .filter(|t| t.fract() != 0.0)
                .collect();
            sw.sort_by(f64::total_cmp);
            sw.dedup();
            times.extend(sw.iter().copied().take(5));

            let req = RepresentativesRequest {
                times: &times,
                dims: None,
            };
            let out = rips_vineyard(
                &slices(&clouds),
                dim,
                threshold,
                max_dim,
                0.0,
                coeff,
                Some(req),
            )
            .unwrap();
            let reps = out.vines.representatives.as_ref().unwrap();
            let faces = faces_of(&out.vertices, &out.offsets);
            let frames: Vec<Vec<f64>> = clouds
                .iter()
                .map(|c| {
                    faces
                        .iter()
                        .map(|row| {
                            let mut w = 0.0f64;
                            for (i, &a) in row.iter().enumerate() {
                                for &b in &row[i + 1..] {
                                    let (p, q) = (
                                        &c[a as usize * dim..][..dim],
                                        &c[b as usize * dim..][..dim],
                                    );
                                    let s: f64 =
                                        p.iter().zip(q).map(|(x, y)| (x - y) * (x - y)).sum();
                                    w = w.max(s.sqrt());
                                }
                            }
                            w
                        })
                        .collect()
                })
                .collect();
            let cx = RepComplex::from_simplicial(&faces, &frames);
            check_representatives(
                &cx,
                &out.vines,
                reps,
                &times,
                None,
                coeff,
                true,
                &format!("rips Z/{coeff} case {case} thr={threshold}"),
            );
        }
    }
}

#[test]
fn representatives_options_and_errors() {
    use topolab_tda::vineyard::{cubical_vineyard, rips_vineyard};

    // Triangle with 2 frames: one H1 vine [2..3] -> [1..4] and H0 vines.
    let faces = vec![
        vec![0],
        vec![1],
        vec![2],
        vec![0, 1],
        vec![1, 2],
        vec![0, 2],
        vec![0, 1, 2],
    ];
    let (v, o) = flat(&faces);
    let frames = vec![
        vec![0.0, 0.5, 1.0, 1.0, 1.5, 2.0, 3.0],
        vec![1.0, 0.0, 0.5, 1.0, 1.0, 1.5, 4.0],
    ];
    let cx = RepComplex::from_simplicial(&faces, &frames);

    // Ordering: unsorted and duplicate times are preserved in exact request order.
    let times = [1.0, 0.0, 0.5, 1.0];
    let out = simplicial_vineyard(
        &v,
        &o,
        &slices(&frames),
        0.0,
        3,
        Some(RepresentativesRequest {
            times: &times,
            dims: None,
        }),
    )
    .unwrap();
    let reps = out.representatives.as_ref().unwrap();
    check_representatives(&cx, &out, reps, &times, None, 3, true, "unsorted+dup");

    // dims filter: only dim 1.
    let out_d1 = simplicial_vineyard(
        &v,
        &o,
        &slices(&frames),
        0.0,
        3,
        Some(RepresentativesRequest {
            times: &times,
            dims: Some(&[1]),
        }),
    )
    .unwrap();
    let reps_d1 = out_d1.representatives.as_ref().unwrap();
    assert!(!reps_d1.is_empty());
    assert!(reps_d1.dims.iter().all(|&d| d == 1));
    check_representatives(
        &cx,
        &out_d1,
        reps_d1,
        &times,
        Some(&[1]),
        3,
        true,
        "dims=[1]",
    );

    // dims: Some(&[]) returns empty representatives; times: &[] returns empty too.
    let out_empty_dims = simplicial_vineyard(
        &v,
        &o,
        &slices(&frames),
        0.0,
        2,
        Some(RepresentativesRequest {
            times: &[0.0, 1.0],
            dims: Some(&[]),
        }),
    )
    .unwrap();
    let r_ed = out_empty_dims.representatives.as_ref().unwrap();
    assert!(r_ed.is_empty() && r_ed.offsets == [0]);

    let out_empty_times = simplicial_vineyard(
        &v,
        &o,
        &slices(&frames),
        0.0,
        2,
        Some(RepresentativesRequest {
            times: &[],
            dims: None,
        }),
    )
    .unwrap();
    let r_et = out_empty_times.representatives.as_ref().unwrap();
    assert!(r_et.is_empty() && r_et.offsets == [0]);

    // min_persistence filter drops short vines from both Vineyard and representatives.
    let out_filt = simplicial_vineyard(
        &v,
        &o,
        &slices(&frames),
        1.5,
        3,
        Some(RepresentativesRequest {
            times: &[0.0, 0.5, 1.0],
            dims: None,
        }),
    )
    .unwrap();
    let r_filt = out_filt.representatives.as_ref().unwrap();
    assert!(out_filt.len() < out.len());
    check_representatives(
        &cx,
        &out_filt,
        r_filt,
        &[0.0, 0.5, 1.0],
        None,
        3,
        false,
        "min_persistence=1.5",
    );

    // Single frame and empty complex.
    let one = simplicial_vineyard(
        &v,
        &o,
        &slices(&frames[..1]),
        0.0,
        2,
        Some(RepresentativesRequest {
            times: &[0.0],
            dims: None,
        }),
    )
    .unwrap();
    let cx1 = RepComplex::from_simplicial(&faces, &frames[..1]);
    check_representatives(
        &cx1,
        &one,
        one.representatives.as_ref().unwrap(),
        &[0.0],
        None,
        2,
        true,
        "single frame",
    );

    let empty = simplicial_vineyard(
        &[],
        &[0],
        &[&[]],
        0.0,
        2,
        Some(RepresentativesRequest {
            times: &[0.0],
            dims: None,
        }),
    )
    .unwrap();
    assert_eq!(empty.representatives.as_ref().unwrap().offsets, [0]);

    // Out-of-range / non-finite times refused everywhere.
    let cells = triangle(&["0", "1", "01"]);
    let view = cells.view();
    for bad_t in [-0.1, 1.1, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let bad_req = Some(RepresentativesRequest {
            times: &[bad_t],
            dims: None,
        });
        assert!(matches!(
            vineyard(&view, &[&[0.0, 1.0, 2.0]], 0.0, 2, bad_req),
            Err(Error::InvalidInput(_))
        ));
        assert!(matches!(
            vineyard_with(&view, &[&[0.0, 1.0, 2.0]], 0.0, 2, bad_req, |_, _, _, _| {}),
            Err(Error::InvalidInput(_))
        ));
        assert!(matches!(
            simplicial_vineyard(&v, &o, &slices(&frames), 0.0, 2, bad_req),
            Err(Error::InvalidInput(_))
        ));
        assert!(matches!(
            cubical_vineyard(&[2], &[&[0.0, 1.0], &[1.0, 0.0]], 0.0, 2, bad_req),
            Err(Error::InvalidInput(_))
        ));
        assert!(matches!(
            rips_vineyard(&[&[0.0, 0.0], &[1.0, 0.0]], 2, 2.0, 1, 0.0, 2, bad_req),
            Err(Error::InvalidInput(_))
        ));
    }
    // Single frame refuses t > 0.
    assert!(matches!(
        simplicial_vineyard(
            &v,
            &o,
            &slices(&frames[..1]),
            0.0,
            2,
            Some(RepresentativesRequest {
                times: &[0.001],
                dims: None,
            })
        ),
        Err(Error::InvalidInput(_))
    ));
}
