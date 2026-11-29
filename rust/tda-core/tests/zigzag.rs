//! Tests of `topolab_tda::zigzag`: the FastZigzag conversion (Dey and Hou,
//! ESA 2022), flat records, value checks and bars on operation indices and
//! values, reducing the cone filtration with `topolab_tda::persistence`.
//!
//! `tests/fixtures/zigzag/cases.txt` holds recorded API results and, for
//! records the API never writes, raw module results; `generate.mjs` there
//! records them.
//!
//! Checks and the tests that cover them:
//!
//!   Z1  a bar wrong, missing or extra on a recorded case: sliding-window and
//!       oscillating Rips zigzags, insert-only filtrations, random zigzags of
//!       simplicial and of general cell complexes with cells coming back,
//!       ids anywhere in the 32-bit range, boundaries in any order, GUDHI's
//!       documented examples ...................................... fixtures_reproduced
//!   Z2  the bars in another order than the recording (the order of the pairs
//!       of the cohomology reduction, read back one by one) ........ fixtures_reproduced
//!   Z3  one of the four interval types of the read-back rule wrong
//!       (closed-open, closed-closed, open-closed, open-open), or the
//!       dimension of the two types that drop one ............... interval_types
//!   Z4  the apex's class reported, or a pair among cells never removed
//!       (both values +infinity) kept; an essential bar not marked -1 ... interval_types,
//!                                                                  fixtures_reproduced
//!   Z5  a bar that does not match the homology of the complex after each
//!       operation (an oracle that runs no persistence code: Z/2 ranks of
//!       the boundary matrices) .................................... betti_oracle
//!   Z6  the bars depend on the order of the ids inside a boundary .. boundary_order
//!   Z7  a cell that comes back (removed and inserted again under its id)
//!       read as the same cell: it must be a new copy ................ repetitive,
//!                                                                  betti_oracle
//!   Z8  an input that is not a zigzag of cell complexes accepted, or
//!       refused with another text or naming another operation, cell or
//!       face than the recording: a face not in the complex, a cell inserted
//!       twice, removed while absent or while a coface is in, a vertex with
//!       faces, an edge without two faces ("1 face" / "3 faces"), a cell of
//!       dimension >= 2 with no face, a face of the wrong dimension, a face
//!       listed twice (named by its id), faces that do not form a cycle
//!       (named by a cell that is a face of an odd number of them), a
//!       negative dimension; the checks in
//!       the documented order; the coface a refused removal names, the latest one
//!       inserted that is in the complex, handling
//!       negative ids ............................... refusals, fixtures_reproduced
//!   Z9  malformed flat records: a record cut
//!       short, a field that is not a 32-bit integer (its value printed as
//!       std::to_string prints a double), an op_type other than 0 or 1, a
//!       boundary_size out of range; a removal's dimension and boundary
//!       ignored .............................. flat_records, fixtures_reproduced
//!   Z10 values: a NaN or a change of direction accepted, or refused with
//!       another text (std::to_string's "%f" spelling of both values: ties,
//!       signed zeros, infinities, large and tiny values); -0 and +0 not
//!       equal steps ................................ values, fixtures_reproduced
//!   Z11 the bars on values: an endpoint not the operation's value copied
//!       through, the two not swapped on non-increasing values, a bar of
//!       length zero kept, +infinity missing on an essential bar; values
//!       present without values asked for .......... values, fixtures_reproduced
//!   Z12 the empty input: no records, no bars (and no values unless asked
//!       for) ................................................... empty_input
//!   Z13 cells of any dimension: a chain
//!       of cells up to dimension 300 (a cone up to 301) works ...... high_dimensions,
//!                                                                  fixtures_reproduced
//!   Z14 zigzag_bars and zigzag_persistence disagree ............... bars_and_flat_agree

use topolab_tda::zigzag::{zigzag_bars, zigzag_persistence, ZigzagBar, ZigzagOps, ZigzagOutput};
use topolab_tda::Error;

// ---- building records --------------------------------------------------------

/// One operation as the API writes it: an insertion (cell, boundary, dim)
/// or a removal (cell), with a value.
#[derive(Clone, Debug)]
enum Op {
    Ins(i32, Vec<i32>, i32, f64),
    Rem(i32, f64),
}

fn ins(cell: i32, boundary: &[i32], dim: i32) -> Op {
    Op::Ins(cell, boundary.to_vec(), dim, 0.0)
}

fn rem(cell: i32) -> Op {
    Op::Rem(cell, 0.0)
}

/// The same operation with a value.
fn at(op: Op, value: f64) -> Op {
    match op {
        Op::Ins(c, b, d, _) => Op::Ins(c, b, d, value),
        Op::Rem(c, _) => Op::Rem(c, value),
    }
}

/// The flat records [op_type, cell_id, dimension, value, boundary_size,
/// boundary...] zigzagPersistence writes (a removal: dimension 0, no
/// boundary).
fn records(ops: &[Op]) -> Vec<f64> {
    let mut out = Vec::new();
    for op in ops {
        match op {
            Op::Ins(cell, boundary, dim, value) => {
                out.extend_from_slice(&[0.0, f64::from(*cell), f64::from(*dim), *value]);
                out.push(boundary.len() as f64);
                out.extend(boundary.iter().map(|&b| f64::from(b)));
            }
            Op::Rem(cell, value) => {
                out.extend_from_slice(&[1.0, f64::from(*cell), 0.0, *value, 0.0]);
            }
        }
    }
    out
}

fn message(e: Error) -> String {
    match e {
        Error::InvalidInput(m) => m,
        other => panic!("expected InvalidInput, got {other:?}"),
    }
}

/// The text a call refuses `ops` with ("" if accepted).
fn refusal(ops: &[Op], with_values: bool) -> String {
    match zigzag_persistence(&records(ops), with_values) {
        Ok(_) => String::new(),
        Err(e) => message(e),
    }
}

/// Bars as (dimension, birth, death or -1), sorted.
fn canon(bars: &[ZigzagBar]) -> Vec<(u32, u32, i64)> {
    let mut out: Vec<_> = bars
        .iter()
        .map(|b| (b.dimension, b.birth, b.death.map_or(-1, i64::from)))
        .collect();
    out.sort_unstable_by_key(|&(d, b, x)| (d, b, if x < 0 { i64::MAX } else { x }));
    out
}

fn bars_of(ops: &[Op]) -> Vec<ZigzagBar> {
    let parsed = ZigzagOps::from_records(&records(ops)).unwrap();
    zigzag_bars(&parsed).unwrap()
}

// ---- a seeded generator (SplitMix64) -----------------------------------------------

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
    fn chance(&mut self, p: f64) -> bool {
        ((self.next() >> 11) as f64 / (1u64 << 53) as f64) < p
    }
}

// ---- fixtures ----------------------------------------------------------------

/// A recorded call: the records, whether values were asked for, and what the
/// engine returned.
struct Case {
    name: String,
    records: Vec<f64>,
    with_values: bool,
    outcome: Outcome,
    /// The API's per-dimension arrays (`api index d ...`, `api values d ...`).
    api_index: Vec<Vec<f64>>,
    api_values: Vec<Vec<f64>>,
}

enum Outcome {
    Bars {
        indices: Vec<f64>,
        values: Option<Vec<f64>>,
    },
    Refused {
        class: String,
        message: String,
    },
}

fn number(s: &str) -> f64 {
    match s {
        "inf" => f64::INFINITY,
        "-inf" => f64::NEG_INFINITY,
        "-0" => -0.0,
        "nan" => f64::NAN,
        _ => s.parse().unwrap_or_else(|_| panic!("not a number: {s}")),
    }
}

fn numbers(rest: &str) -> Vec<f64> {
    rest.split_whitespace().map(number).collect()
}

fn fixtures() -> Vec<Case> {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/zigzag/cases.txt"
    );
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let mut lines = text.lines();
    assert_eq!(lines.next(), Some("tda-wasm zigzag fixtures, format 1"));
    let mut cases = Vec::new();
    let mut current: Option<Case> = None;
    let mut indices: Option<Vec<f64>> = None;
    let mut values: Option<Vec<f64>> = None;
    for line in lines {
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        let (key, rest) = line.split_once(' ').unwrap_or((line, ""));
        match key {
            "case" => {
                assert!(current.is_none(), "case {rest} inside another");
                current = Some(Case {
                    name: rest.to_string(),
                    records: Vec::new(),
                    with_values: false,
                    outcome: Outcome::Refused {
                        class: String::new(),
                        message: String::new(),
                    },
                    api_index: Vec::new(),
                    api_values: Vec::new(),
                });
            }
            "how" => {}
            "records" => current.as_mut().unwrap().records = numbers(rest),
            "call" => {
                current.as_mut().unwrap().with_values = match rest {
                    "index" => false,
                    "values" => true,
                    other => panic!("call {other}"),
                }
            }
            "indices" => indices = Some(numbers(rest)),
            "values" => values = Some(numbers(rest)),
            "error" => {
                let (class, message) = rest.split_once(' ').unwrap();
                current.as_mut().unwrap().outcome = Outcome::Refused {
                    class: class.to_string(),
                    message: message.to_string(),
                };
            }
            "api" => {
                let (which, rest) = rest.split_once(' ').unwrap();
                let (d, pairs) = rest.split_once(' ').unwrap_or((rest, ""));
                let c = current.as_mut().unwrap();
                let list = if which == "index" {
                    &mut c.api_index
                } else {
                    &mut c.api_values
                };
                assert_eq!(d.parse::<usize>().unwrap(), list.len(), "{}", c.name);
                list.push(numbers(pairs));
            }
            "end" => {
                let mut c = current.take().unwrap();
                if let Some(i) = indices.take() {
                    c.outcome = Outcome::Bars {
                        indices: i,
                        values: values.take(),
                    };
                }
                cases.push(c);
            }
            other => panic!("unknown fixture line {other}"),
        }
    }
    assert!(current.is_none());
    cases
}

/// Bit-for-bit equality of two lists of doubles (NaN never occurs in an
/// output).
fn same_bits(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
}

/// The flat [dimension, birth, death] list split by dimension, as the API's
/// diagramOf splits it (`top` the API's top dimension: the largest
/// dimension among the inserted cells), with -1 read as +infinity for the
/// index form.
fn split(flat: &[f64], top: usize, index_form: bool) -> Vec<Vec<f64>> {
    let mut out: Vec<Vec<f64>> = vec![Vec::new(); top + 1];
    for t in flat.chunks(3) {
        let d = t[0] as usize;
        while out.len() <= d {
            out.push(Vec::new());
        }
        out[d].push(t[1]);
        out[d].push(if index_form && t[2] == -1.0 {
            f64::INFINITY
        } else {
            t[2]
        });
    }
    out
}

/// The API's top dimension for these records: the largest dimension of an
/// insertion (the TypeScript computes it before calling the module).
fn api_top(records: &[f64]) -> usize {
    let mut top = 0usize;
    let mut i = 0;
    while i + 5 <= records.len() {
        if records[i] == 0.0 {
            top = top.max(records[i + 2] as usize);
        }
        i += 5 + records[i + 4] as usize;
    }
    top
}

#[test]
fn fixtures_reproduced() {
    let cases = fixtures();
    assert!(cases.len() >= 100, "{} cases", cases.len());
    let mut refused = 0;
    for c in &cases {
        let got = zigzag_persistence(&c.records, c.with_values);
        match (&c.outcome, got) {
            (
                Outcome::Bars { indices, values },
                Ok(ZigzagOutput {
                    indices: gi,
                    values: gv,
                }),
            ) => {
                assert!(
                    same_bits(indices, &gi),
                    "{}: indices\n want {indices:?}\n got  {gi:?}",
                    c.name
                );
                match (values, gv) {
                    (None, None) => assert!(!c.with_values, "{}", c.name),
                    (Some(v), Some(g)) => assert!(
                        same_bits(v, &g),
                        "{}: values\n want {v:?}\n got  {g:?}",
                        c.name
                    ),
                    (v, g) => panic!("{}: values {v:?} against {g:?}", c.name),
                }
            }
            (
                Outcome::Refused {
                    class,
                    message: want,
                },
                Err(e),
            ) => {
                assert_eq!(class, "RangeError", "{}", c.name);
                assert_eq!(&message(e), want, "{}", c.name);
                refused += 1;
            }
            (Outcome::Bars { .. }, Err(e)) => panic!("{}: refused: {e}", c.name),
            (Outcome::Refused { message, .. }, Ok(_)) => {
                panic!("{}: accepted, the C++ refused: {message}", c.name)
            }
        }
    }
    assert!(refused >= 40, "{refused} refusals");
}

#[test]
fn api_split() {
    // The API splits the flat output by dimension (diagramOf, -1 read as
    // +infinity): the recorded per-dimension arrays are that split of the
    // recorded flat lists, so reproducing the flat lists reproduces the API.
    for c in fixtures() {
        let Outcome::Bars { indices, values } = &c.outcome else {
            continue;
        };
        // A raw case went to the module's export, not through the API.
        if c.name.starts_with("raw_") {
            assert!(c.api_index.is_empty(), "{}", c.name);
            continue;
        }
        assert!(!c.api_index.is_empty(), "{}: no API result", c.name);
        let top = api_top(&c.records);
        assert_eq!(split(indices, top, true), c.api_index, "{}", c.name);
        if let Some(v) = values {
            assert_eq!(split(v, top, false), c.api_values, "{}", c.name);
        }
    }
}

// ---- Z3, Z4: the read-back rule ---------------------------------------------------

#[test]
fn interval_types() {
    let inf = -1i64;
    // GUDHI's documented example (gudhi/zigzag_persistence.h).
    let ops = [
        ins(0, &[], 0),
        ins(1, &[], 0),
        ins(2, &[0, 1], 1),
        ins(3, &[], 0),
        ins(4, &[0, 3], 1),
        ins(5, &[1, 3], 1),
        rem(4),
        rem(2),
    ];
    assert_eq!(
        canon(&bars_of(&ops)),
        vec![(0, 0, inf), (0, 1, 2), (0, 3, 4), (0, 7, inf), (1, 5, 6)]
    );
    // Closed-open: two vertices, then the edge that merges them.
    let ops = [ins(0, &[], 0), ins(1, &[], 0), ins(2, &[0, 1], 1)];
    assert_eq!(canon(&bars_of(&ops)), vec![(0, 0, inf), (0, 1, 2)]);
    // Closed-closed: a vertex inserted and removed.
    let ops = [ins(0, &[], 0), rem(0), ins(1, &[], 0)];
    assert_eq!(canon(&bars_of(&ops)), vec![(0, 0, 1), (0, 2, inf)]);
    // Open-closed: the edge goes (splitting), then a vertex goes.
    let ops = [
        ins(0, &[], 0),
        ins(1, &[], 0),
        ins(2, &[0, 1], 1),
        rem(2),
        rem(1),
    ];
    assert_eq!(
        canon(&bars_of(&ops)),
        vec![(0, 0, inf), (0, 1, 2), (0, 3, 4)]
    );
    // Open-open: the edge goes and comes back under its id.
    let ops = [
        ins(0, &[], 0),
        ins(1, &[], 0),
        ins(2, &[0, 1], 1),
        rem(2),
        ins(2, &[0, 1], 1),
    ];
    assert_eq!(
        canon(&bars_of(&ops)),
        vec![(0, 0, inf), (0, 1, 2), (0, 3, 4)]
    );
    // H1: a triangle's boundary closes with the last edge and opens with
    // its removal.
    let ops = [
        ins(0, &[], 0),
        ins(1, &[], 0),
        ins(2, &[], 0),
        ins(3, &[0, 1], 1),
        ins(4, &[0, 2], 1),
        ins(5, &[1, 2], 1),
        rem(5),
    ];
    let h1: Vec<_> = canon(&bars_of(&ops))
        .into_iter()
        .filter(|b| b.0 == 1)
        .collect();
    assert_eq!(h1, vec![(1, 5, 6)]);
    // A filled triangle that stays: no class of dimension 1 or 2 at all,
    // and the pairs among cells never removed are not bars.
    let ops = [
        ins(0, &[], 0),
        ins(1, &[], 0),
        ins(2, &[], 0),
        ins(3, &[0, 1], 1),
        ins(4, &[0, 2], 1),
        ins(5, &[1, 2], 1),
        ins(6, &[3, 4, 5], 2),
    ];
    assert_eq!(
        canon(&bars_of(&ops)),
        vec![(0, 0, inf), (0, 1, 3), (0, 2, 4), (1, 5, 6)]
    );
}

// ---- Z5, Z7: the homology after every operation ---------------------------------------

/// Rank over Z/2 of a set of columns (sorted row ids).
fn rank_z2(columns: &[Vec<i64>]) -> usize {
    let mut pivots: std::collections::HashMap<i64, Vec<i64>> = Default::default();
    let mut rank = 0;
    for raw in columns {
        let mut col = raw.clone();
        col.sort_unstable();
        while let Some(&low) = col.last() {
            let Some(other) = pivots.get(&low) else { break };
            let mut merged = Vec::new();
            let (mut i, mut j) = (0, 0);
            while i < col.len() || j < other.len() {
                if j == other.len() || (i < col.len() && col[i] < other[j]) {
                    merged.push(col[i]);
                    i += 1;
                } else if i == col.len() || other[j] < col[i] {
                    merged.push(other[j]);
                    j += 1;
                } else {
                    i += 1;
                    j += 1;
                }
            }
            col = merged;
        }
        if let Some(&low) = col.last() {
            pivots.insert(low, col);
            rank += 1;
        }
    }
    rank
}

/// Betti numbers over Z/2, dimensions 0..=top, of the cells present after
/// operation `t`.
fn betti_after(ops: &[Op], t: usize, top: usize) -> Vec<usize> {
    let mut present: std::collections::BTreeMap<i32, (i32, Vec<i32>)> = Default::default();
    for op in &ops[..=t] {
        match op {
            Op::Ins(c, b, d, _) => {
                present.insert(*c, (*d, b.clone()));
            }
            Op::Rem(c, _) => {
                present.remove(c);
            }
        }
    }
    let mut columns: Vec<Vec<Vec<i64>>> = vec![Vec::new(); top + 2];
    let mut count = vec![0usize; top + 2];
    for (d, b) in present.values() {
        let d = *d as usize;
        if d <= top + 1 {
            columns[d].push(b.iter().map(|&x| i64::from(x)).collect());
            count[d] += 1;
        }
    }
    let ranks: Vec<usize> = (0..top + 2)
        .map(|d| if d == 0 { 0 } else { rank_z2(&columns[d]) })
        .collect();
    (0..=top)
        .map(|d| count[d] - ranks[d] - ranks[d + 1])
        .collect()
}

/// Bars alive after operation `t`, per dimension 0..=top.
fn alive_after(bars: &[ZigzagBar], t: u32, top: usize) -> Vec<usize> {
    let mut counts = vec![0; top + 1];
    for b in bars {
        let dead = b.death.is_some_and(|d| d <= t);
        if b.birth <= t && !dead && (b.dimension as usize) <= top {
            counts[b.dimension as usize] += 1;
        }
    }
    counts
}

/// A cell of a random complex: its id, dimension, faces (as cell indices).
struct Cell {
    id: i32,
    dim: i32,
    faces: Vec<usize>,
}

/// The flag complex (up to triangles) of a random graph on `n` vertices,
/// with ids spread over the 32-bit range, and, when `squares`, squares
/// glued on some 4-cycles of edges (a general cell complex: a 2-cell with
/// four faces).
fn random_complex(rng: &mut Rng, n: usize, squares: bool) -> Vec<Cell> {
    let mut cells: Vec<Cell> = Vec::new();
    let mut used = std::collections::HashSet::new();
    let mut fresh = |rng: &mut Rng| loop {
        let id = rng.next() as u32 as i32;
        if used.insert(id) {
            return id;
        }
    };
    for _ in 0..n {
        let id = fresh(rng);
        cells.push(Cell {
            id,
            dim: 0,
            faces: vec![],
        });
    }
    let mut edge = std::collections::HashMap::new();
    for a in 0..n {
        for b in a + 1..n {
            if rng.chance(0.55) {
                edge.insert((a, b), cells.len());
                let id = fresh(rng);
                cells.push(Cell {
                    id,
                    dim: 1,
                    faces: vec![a, b],
                });
            }
        }
    }
    for a in 0..n {
        for b in a + 1..n {
            for c in b + 1..n {
                if let (Some(&ab), Some(&ac), Some(&bc)) =
                    (edge.get(&(a, b)), edge.get(&(a, c)), edge.get(&(b, c)))
                {
                    let id = fresh(rng);
                    cells.push(Cell {
                        id,
                        dim: 2,
                        faces: vec![ab, ac, bc],
                    });
                }
            }
        }
    }
    if squares {
        for a in 0..n {
            for b in a + 1..n {
                for c in b + 1..n {
                    for d in c + 1..n {
                        // the 4-cycle a-b-c-d-a
                        let e = [(a, b), (b, c), (c, d), (a, d)];
                        let f: Vec<usize> = e.iter().filter_map(|k| edge.get(k).copied()).collect();
                        if f.len() == 4 && rng.chance(0.3) {
                            let id = fresh(rng);
                            cells.push(Cell {
                                id,
                                dim: 2,
                                faces: f,
                            });
                        }
                    }
                }
            }
        }
    }
    cells
}

/// A random valid zigzag on `cells`: a cell goes in when its faces are in,
/// out when no coface is in; cells come back under their ids.
fn random_zigzag(rng: &mut Rng, cells: &[Cell], steps: usize) -> Vec<Op> {
    let mut cofaces = vec![Vec::new(); cells.len()];
    for (i, c) in cells.iter().enumerate() {
        for &f in &c.faces {
            cofaces[f].push(i);
        }
    }
    let mut live = vec![false; cells.len()];
    let mut ops = Vec::new();
    for _ in 0..steps {
        let i = rng.below(cells.len() as u64) as usize;
        if !live[i] {
            if cells[i].faces.iter().all(|&f| live[f]) {
                live[i] = true;
                let mut boundary: Vec<i32> = cells[i].faces.iter().map(|&f| cells[f].id).collect();
                if rng.chance(0.5) {
                    boundary.reverse();
                }
                ops.push(Op::Ins(cells[i].id, boundary, cells[i].dim, 0.0));
            }
        } else if cofaces[i].iter().all(|&c| !live[c]) {
            live[i] = false;
            ops.push(Op::Rem(cells[i].id, 0.0));
        }
    }
    ops
}

#[test]
fn betti_oracle() {
    let mut rng = Rng(20261011);
    let mut checked = 0;
    for trial in 0..60 {
        let n = 4 + rng.below(4) as usize;
        let cells = random_complex(&mut rng, n, trial % 2 == 1);
        let ops = random_zigzag(&mut rng, &cells, 120);
        if ops.len() < 20 || !ops.iter().any(|o| matches!(o, Op::Rem(..))) {
            continue;
        }
        let bars = bars_of(&ops);
        for t in 0..ops.len() {
            let want = betti_after(&ops, t, 2);
            let got = alive_after(&bars, t as u32, 2);
            assert_eq!(got, want, "trial {trial} after operation {t}");
        }
        checked += 1;
    }
    assert!(checked >= 40, "{checked} zigzags");
}

// ---- Z6, Z7 ----------------------------------------------------------------------------

#[test]
fn boundary_order() {
    let mut rng = Rng(7);
    for _ in 0..20 {
        let cells = random_complex(&mut rng, 6, true);
        let ops = random_zigzag(&mut rng, &cells, 100);
        let reversed: Vec<Op> = ops
            .iter()
            .map(|o| match o {
                Op::Ins(c, b, d, v) => Op::Ins(*c, b.iter().rev().copied().collect(), *d, *v),
                other => other.clone(),
            })
            .collect();
        assert_eq!(canon(&bars_of(&ops)), canon(&bars_of(&reversed)));
    }
}

#[test]
fn repetitive() {
    // The same edge id cycles in and out four times: four copies.
    let mut ops = vec![ins(0, &[], 0), ins(1, &[], 0)];
    for _ in 0..4 {
        ops.push(ins(2, &[0, 1], 1));
        ops.push(rem(2));
    }
    let bars = bars_of(&ops);
    for t in 0..ops.len() {
        assert_eq!(
            alive_after(&bars, t as u32, 1),
            betti_after(&ops, t, 1),
            "after {t}"
        );
    }
    // v0 for good, v1 until the edge, then one class per removal of the
    // edge, the last one alive at the end.
    assert_eq!(bars.iter().filter(|b| b.dimension == 0).count(), 6);
}

// ---- Z8: the input contract ----

#[test]
fn refusals() {
    let cases: Vec<(Vec<Op>, &str)> = vec![
        (
            vec![ins(0, &[], 0), ins(1, &[], 0), ins(2, &[0, 5], 1)],
            "zigzag: operation 2 inserts cell 2 with the face 5, which is not in the complex",
        ),
        (
            vec![ins(0, &[], 0), ins(1, &[], 0), rem(1), ins(2, &[0, 1], 1)],
            "zigzag: operation 3 inserts cell 2 with the face 1, which is not in the complex",
        ),
        (
            vec![ins(0, &[], 0), ins(0, &[], 0)],
            "zigzag: operation 1 inserts cell 0, which is already in the complex",
        ),
        (
            vec![ins(0, &[], 0), ins(1, &[], 0), ins(2, &[0, 1], 1), rem(0)],
            "zigzag: operation 3 removes cell 0 while its coface 2 is still in the complex",
        ),
        (
            vec![ins(0, &[], 0), rem(3)],
            "zigzag: operation 1 removes cell 3, which is not in the complex",
        ),
        (
            vec![ins(0, &[], 0), rem(0), rem(0)],
            "zigzag: operation 2 removes cell 0, which is not in the complex",
        ),
        (
            vec![ins(0, &[], 0), ins(1, &[0], 0)],
            "zigzag: operation 1 inserts the vertex 1 with faces",
        ),
        (
            vec![ins(0, &[], 0), ins(1, &[0], 1)],
            "zigzag: operation 1 inserts the edge 1 with 1 face; an edge has two vertices",
        ),
        (
            vec![ins(0, &[], 0), ins(1, &[], 0), ins(2, &[], 0), ins(3, &[0, 1, 2], 1)],
            "zigzag: operation 3 inserts the edge 3 with 3 faces; an edge has two vertices",
        ),
        (
            vec![ins(0, &[], 0), ins(1, &[], 1)],
            "zigzag: operation 1 inserts the edge 1 with 0 faces; an edge has two vertices",
        ),
        (
            vec![ins(0, &[], 0), ins(1, &[0, 0], 1)],
            "zigzag: operation 1 inserts cell 1, which lists the face 0 twice",
        ),
        (
            vec![ins(0, &[], 0), ins(1, &[], 0), ins(2, &[0, 1], 2)],
            "zigzag: operation 2 inserts cell 2 of dimension 2 with the face 0 of dimension 0",
        ),
        (
            vec![ins(0, &[], 0), ins(1, &[], 2)],
            "zigzag: operation 1 inserts cell 1 of dimension 2 with no face",
        ),
        (
            vec![ins(0, &[], -1)],
            "zigzag: operation 0 inserts cell 0 of dimension -1",
        ),
        // The check order: the dimension first, then the id,
        // then the face count, then each face in the listed order, then
        // repeats.
        (
            vec![ins(0, &[], 0), ins(0, &[7], -3)],
            "zigzag: operation 1 inserts cell 0 of dimension -3",
        ),
        (
            vec![ins(0, &[], 0), ins(0, &[7], 0)],
            "zigzag: operation 1 inserts cell 0, which is already in the complex",
        ),
        (
            vec![ins(0, &[], 0), ins(1, &[], 0), ins(2, &[0, 1], 1), ins(3, &[2, 9, 2], 2)],
            "zigzag: operation 3 inserts cell 3 with the face 9, which is not in the complex",
        ),
        (
            vec![ins(0, &[], 0), ins(1, &[], 0), ins(2, &[0, 1], 1), ins(3, &[2, 0, 2], 2)],
            "zigzag: operation 3 inserts cell 3 of dimension 2 with the face 0 of dimension 0",
        ),
        (
            vec![ins(0, &[], 0), ins(1, &[], 0), ins(2, &[0, 1], 1), ins(3, &[2, 2], 2)],
            "zigzag: operation 3 inserts cell 3, which lists the face 2 twice",
        ),
        // The faces of a 2-cell must form a cycle: two edges of a path do
        // not, one edge does not, and over Z/2 two edges on the same two
        // vertices (a bigon) do.
        (
            vec![
                ins(0, &[], 0),
                ins(1, &[], 0),
                ins(2, &[], 0),
                ins(3, &[0, 1], 1),
                ins(4, &[1, 2], 1),
                ins(5, &[0, 2], 1),
                ins(6, &[3, 4], 2),
            ],
            "zigzag: operation 6 inserts cell 6, whose faces do not form a cycle: the cell 0 is a face of 1 of them, an odd number",
        ),
        (
            vec![ins(0, &[], 0), ins(1, &[], 0), ins(3, &[0, 1], 1), ins(4, &[3], 2)],
            "zigzag: operation 3 inserts cell 4, whose faces do not form a cycle: the cell 0 is a face of 1 of them, an odd number",
        ),
        (
            vec![
                ins(0, &[], 0),
                ins(1, &[], 0),
                ins(2, &[], 0),
                ins(3, &[], 0),
                ins(4, &[0, 1], 1),
                ins(5, &[1, 2], 1),
                ins(6, &[0, 2], 1),
                ins(7, &[0, 3], 1),
                ins(8, &[1, 3], 1),
                ins(9, &[2, 3], 1),
                ins(10, &[4, 5, 6], 2),
                ins(11, &[4, 7, 8], 2),
                ins(12, &[5, 8, 9], 2),
                ins(13, &[10, 11, 12], 3),
            ],
            "zigzag: operation 13 inserts cell 13, whose faces do not form a cycle: the cell 6 is a face of 1 of them, an odd number",
        ),
        // A cell may come back after it left, and a coface may leave first.
        (
            vec![
                ins(0, &[], 0),
                ins(1, &[], 0),
                ins(2, &[0, 1], 1),
                rem(2),
                rem(1),
                ins(1, &[], 0),
                ins(2, &[1, 0], 1),
            ],
            "",
        ),
        // Ids anywhere in the 32-bit range.
        (
            vec![
                ins(i32::MIN, &[], 0),
                ins(i32::MAX, &[], 0),
                ins(-1, &[i32::MAX, i32::MIN], 1),
                rem(i32::MAX),
            ],
            "zigzag: operation 3 removes cell 2147483647 while its coface -1 is still in the complex",
        ),
    ];
    for (ops, want) in cases {
        assert_eq!(refusal(&ops, false), want, "{ops:?}");
        assert_eq!(refusal(&ops, true), want, "{ops:?} (with values)");
    }

    // The coface a refused removal names: the latest inserted one still in
    // the complex, read from the latest copy down; keep looking
    // while the id it found is negative (its "not found yet" mark), so it
    // names the latest coface with an id >= 0, and when every coface's id is
    // negative, the earliest one.
    let tri = |a: i32, b: i32, c: i32| {
        vec![
            ins(0, &[], 0),
            ins(1, &[], 0),
            ins(2, &[], 0),
            ins(a, &[0, 1], 1),
            ins(b, &[0, 2], 1),
            ins(c, &[1, 2], 1),
            rem(0),
        ]
    };
    assert_eq!(
        refusal(&tri(10, 11, 12), false),
        "zigzag: operation 6 removes cell 0 while its coface 11 is still in the complex"
    );
    assert_eq!(
        refusal(&tri(10, -11, 12), false),
        "zigzag: operation 6 removes cell 0 while its coface 10 is still in the complex"
    );
    assert_eq!(
        refusal(&tri(-10, -11, 12), false),
        "zigzag: operation 6 removes cell 0 while its coface -10 is still in the complex"
    );
    // A coface that left is not named; a copy that came back is the copy
    // in the complex.
    let ops = vec![
        ins(0, &[], 0),
        ins(1, &[], 0),
        ins(5, &[0, 1], 1),
        ins(6, &[0, 1], 1),
        rem(6),
        rem(0),
    ];
    assert_eq!(
        refusal(&ops, false),
        "zigzag: operation 5 removes cell 0 while its coface 5 is still in the complex"
    );
}

// ---- Z9: the flat records -------------------------------------------------------------------

#[test]
fn flat_records() {
    let read = |data: &[f64]| ZigzagOps::from_records(data).err().map(message);
    let cut = "numbers left; a record has op_type, cell_id, dimension, filtration, boundary_size and the boundary)";
    assert_eq!(
        read(&[0.0, 1.0, 0.0]),
        Some(format!("zigzag: record 0 is cut short (3 {cut}"))
    );
    assert_eq!(
        read(&[0.0, 1.0, 0.0, 0.0, 0.0, 1.0]),
        Some(format!("zigzag: record 1 is cut short (1 {cut}"))
    );
    assert_eq!(
        read(&[0.0, 1.0, 0.0, 0.0, 2.0, 5.0]),
        Some("zigzag: record 0 is cut short (boundary_size 2, 1 numbers left)".into())
    );
    assert_eq!(
        read(&[0.0, 1.0, 0.0, 0.0, -1.0]),
        Some("zigzag: record 0 is cut short (boundary_size -1, 0 numbers left)".into())
    );
    assert_eq!(
        read(&[2.0, 1.0, 0.0, 0.0, 0.0]),
        Some("zigzag: record 0: op_type must be 0 (insert) or 1 (remove), got 2".into())
    );
    for (bad, spelled) in [
        (1.5, "1.500000"),
        (f64::NAN, "nan"),
        (f64::INFINITY, "inf"),
        (f64::NEG_INFINITY, "-inf"),
        (2147483648.0, "2147483648.000000"),
        (-2147483649.0, "-2147483649.000000"),
        (1e-7, "0.000000"),
        (-1e-7, "-0.000000"),
    ] {
        for (field, name) in [
            (0, "op_type"),
            (1, "cell_id"),
            (2, "dimension"),
            (4, "boundary_size"),
        ] {
            let mut data = vec![0.0, 1.0, 0.0, 0.0, 0.0];
            data[field] = bad;
            assert_eq!(
                read(&data),
                Some(format!(
                    "zigzag: record 0: {name} must be a 32-bit integer, got {spelled}"
                )),
                "{name} = {bad}"
            );
        }
        let data = [0.0, 1.0, 1.0, 0.0, 2.0, 0.0, bad];
        assert_eq!(
            read(&data),
            Some(format!(
                "zigzag: record 0: a boundary id must be a 32-bit integer, got {spelled}"
            ))
        );
    }
    // The 32-bit range is inclusive, -0 is the integer 0; the value is read
    // as it is, and a removal's dimension and boundary are ignored.
    let ok = [
        0.0,
        -2147483648.0,
        0.0,
        f64::NAN,
        0.0, // insert, value NaN (not checked without values)
        0.0,
        2147483647.0,
        -0.0,
        0.5,
        -0.0, // insert, dimension -0, boundary_size -0
        1.0,
        2147483647.0,
        9.0,
        1.0,
        1.0,
        12345.0, // remove with a dimension and a boundary
    ];
    let ops = ZigzagOps::from_records(&ok).unwrap();
    assert_eq!(ops.len(), 3);
    let out = zigzag_persistence(&ok, false).unwrap();
    assert_eq!(out.values, None);
    // Recorded output, in order.
    assert_eq!(out.indices, vec![0.0, 0.0, -1.0, 0.0, 1.0, 2.0]);
    assert!(ZigzagOps::from_records(&[]).unwrap().is_empty());
}

// ---- Z10, Z11: values -------------------------------------------------------------------------

#[test]
fn values() {
    let mono = "zigzag: filtration values must be monotone (all non-decreasing or all non-increasing); operation";
    let v = |vals: &[f64]| -> Vec<Op> {
        vals.iter()
            .enumerate()
            .map(|(i, &x)| at(ins(i as i32, &[], 0), x))
            .collect()
    };
    // Directions: up then down, down then up; equal steps (and -0 against
    // +0) take no side.
    assert_eq!(
        refusal(&v(&[0.0, 2.0, 1.0]), true),
        format!("{mono} 2 goes from 2.000000 to 1.000000 after the values went the other way")
    );
    assert_eq!(
        refusal(&v(&[3.0, 2.0, 2.0, 5.0]), true),
        format!("{mono} 3 goes from 2.000000 to 5.000000 after the values went the other way")
    );
    assert_eq!(refusal(&v(&[0.0, -0.0, 0.0, 1.0, 1.0]), true), "");
    assert_eq!(refusal(&v(&[1.0, -0.0, 0.0, -1.0]), true), "");
    // std::to_string's "%f" (the module's musl): six decimals, correctly
    // rounded with ties to even, the sign of a negative that rounds to
    // zero, every digit of a large value, inf and -inf.
    for (a, b, spelled_a, spelled_b) in [
        (0.0078125, 0.0, "0.007812", "0.000000"),
        (0.0234375, 0.0, "0.023438", "0.000000"),
        (-1e-9, -2.0, "-0.000000", "-2.000000"),
        (1e21, 0.0, "1000000000000000000000.000000", "0.000000"),
        (f64::INFINITY, 1.0, "inf", "1.000000"),
        (2.5, f64::NEG_INFINITY, "2.500000", "-inf"),
        (123.4567895, 0.0, "123.456789", "0.000000"),
        (5e-7, 0.0, "0.000000", "0.000000"),
        (1.5e-6, 0.0, "0.000002", "0.000000"),
        (2.5e-6, 0.0, "0.000003", "0.000000"),
    ] {
        // up to a, then down to b
        let lo = if a > 0.0 { 0.0 } else { a - 1.0 };
        assert_eq!(
            refusal(&v(&[lo, a, b]), true),
            format!(
                "{mono} 2 goes from {spelled_a} to {spelled_b} after the values went the other way"
            )
        );
    }
    // NaN: refused where it is met, before a later change of direction.
    assert_eq!(
        refusal(&v(&[f64::NAN]), true),
        "zigzag: operation 0 has a NaN filtration value"
    );
    assert_eq!(
        refusal(&v(&[0.0, 1.0, f64::NAN, 0.0]), true),
        "zigzag: operation 2 has a NaN filtration value"
    );
    assert_eq!(
        refusal(&v(&[0.0, 2.0, 1.0, f64::NAN]), true),
        format!("{mono} 2 goes from 2.000000 to 1.000000 after the values went the other way")
    );
    // Without values asked for, the values are not looked at.
    assert_eq!(refusal(&v(&[0.0, 2.0, 1.0, f64::NAN]), false), "");
    // The values are checked before the operations.
    let ops = vec![
        at(ins(0, &[], 0), 1.0),
        at(ins(0, &[], 0), 0.0),
        at(ins(1, &[], 0), 2.0),
    ];
    assert!(refusal(&ops, true).starts_with(mono));
    assert_eq!(
        refusal(&ops, false),
        "zigzag: operation 1 inserts cell 0, which is already in the complex"
    );

    // Bars on values: the endpoints copied through, +inf for an essential
    // bar, swapped on non-increasing values, zero-length bars left out.
    let up = vec![
        at(ins(0, &[], 0), 0.5),
        at(ins(1, &[], 0), 1.25),
        at(ins(2, &[0, 1], 1), 1.25),
        at(ins(3, &[], 0), 2.0),
        at(ins(4, &[0, 3], 1), 3.0),
    ];
    let out = zigzag_persistence(&records(&up), true).unwrap();
    let indices = out.indices.clone();
    let values = out.values.unwrap();
    // index form: (0,0,inf), (0,1,2), (0,3,4); on values (0,1.25,1.25) has
    // length zero.
    let mut idx: Vec<(f64, f64, f64)> = indices.chunks(3).map(|t| (t[0], t[1], t[2])).collect();
    idx.sort_by(|a, b| a.partial_cmp(b).unwrap());
    assert_eq!(
        idx,
        vec![(0.0, 0.0, -1.0), (0.0, 1.0, 2.0), (0.0, 3.0, 4.0)]
    );
    let mut val: Vec<(f64, f64, f64)> = values.chunks(3).map(|t| (t[0], t[1], t[2])).collect();
    val.sort_by(|a, b| a.partial_cmp(b).unwrap());
    assert_eq!(val, vec![(0.0, 0.5, f64::INFINITY), (0.0, 2.0, 3.0)]);
    let down = vec![
        at(ins(0, &[], 0), 3.0),
        at(ins(1, &[], 0), 2.0),
        at(ins(2, &[0, 1], 1), 1.0),
    ];
    let out = zigzag_persistence(&records(&down), true).unwrap();
    let mut val: Vec<(f64, f64, f64)> = out
        .values
        .unwrap()
        .chunks(3)
        .map(|t| (t[0], t[1], t[2]))
        .collect();
    val.sort_by(|a, b| a.partial_cmp(b).unwrap());
    assert_eq!(val, vec![(0.0, 1.0, 2.0), (0.0, 3.0, f64::INFINITY)]);
    // Without values asked for: none.
    assert_eq!(
        zigzag_persistence(&records(&up), false).unwrap().values,
        None
    );
    // Signed zeros are copied through.
    let zeros = vec![
        at(ins(0, &[], 0), -0.0),
        at(ins(1, &[], 0), 0.0),
        at(ins(2, &[0, 1], 1), 1.0),
    ];
    let out = zigzag_persistence(&records(&zeros), true).unwrap();
    let values = out.values.unwrap();
    let births: Vec<u64> = values.chunks(3).map(|t| t[1].to_bits()).collect();
    assert!(births.contains(&(-0.0f64).to_bits()) && births.contains(&0.0f64.to_bits()));
}

// ---- Z12, Z13, Z14 -----------------------------------------------------------------------------

#[test]
fn empty_input() {
    let out = zigzag_persistence(&[], false).unwrap();
    assert_eq!(
        out,
        ZigzagOutput {
            indices: vec![],
            values: None
        }
    );
    let out = zigzag_persistence(&[], true).unwrap();
    assert_eq!(
        out,
        ZigzagOutput {
            indices: vec![],
            values: Some(vec![])
        }
    );
    assert!(zigzag_bars(&ZigzagOps::from_records(&[]).unwrap())
        .unwrap()
        .is_empty());
}

#[test]
fn high_dimensions() {
    // The d-sphere with two cells in each dimension, the cells of dimension
    // k each on the two cells of dimension k - 1 (over Z/2 a boundary of
    // boundary is zero), built up to dimension 300 one cell at a time and
    // taken down again: a cone of dimension 301.
    let top: i32 = 300;
    let id = |k: i32, side: i32| 2 * k + side;
    let mut ops = Vec::new();
    for k in 0..=top {
        for side in 0..2 {
            let faces: Vec<i32> = if k == 0 {
                vec![]
            } else {
                vec![id(k - 1, 0), id(k - 1, 1)]
            };
            ops.push(ins(id(k, side), &faces, k));
        }
    }
    for k in (1..=top).rev() {
        ops.push(rem(id(k, 1)));
        ops.push(rem(id(k, 0)));
    }
    let bars = bars_of(&ops);
    assert!(bars.iter().any(|b| b.dimension == top as u32));
    for t in 0..ops.len() {
        let want = betti_after(&ops, t, top as usize);
        assert_eq!(
            alive_after(&bars, t as u32, top as usize),
            want,
            "after {t}"
        );
    }
}

#[test]
fn bars_and_flat_agree() {
    let mut rng = Rng(99);
    for _ in 0..20 {
        let cells = random_complex(&mut rng, 6, true);
        let ops = random_zigzag(&mut rng, &cells, 80);
        let bars = bars_of(&ops);
        let flat: Vec<f64> = bars
            .iter()
            .flat_map(|b| {
                [
                    f64::from(b.dimension),
                    f64::from(b.birth),
                    b.death.map_or(-1.0, f64::from),
                ]
            })
            .collect();
        assert_eq!(
            zigzag_persistence(&records(&ops), false).unwrap().indices,
            flat
        );
    }
}

#[test]
fn record_integer_conversion_boundaries() {
    // Pin exact acceptance next to both saturation limits before replacing
    // floor/range checks with an i32 -> f64 round trip.
    for id in [-2147483648.0, -0.0, 0.0, 2147483647.0] {
        assert!(ZigzagOps::from_records(&[0.0, id, id, 0.0, 0.0]).is_ok());
    }
    for id in [
        f64::from_bits(2147483647.0f64.to_bits() + 1),
        f64::from_bits((-2147483648.0f64).to_bits() + 1),
        f64::from_bits(1),
        -f64::from_bits(1),
        f64::MAX,
        -f64::MAX,
    ] {
        for field in [1, 2] {
            let mut record = [0.0; 5];
            record[field] = id;
            assert!(ZigzagOps::from_records(&record).is_err(), "{id:?}");
        }
    }
}
