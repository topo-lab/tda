//! The generic persistence reducer `tda_core::persistence`, the Rust port of
//! the C++ reducer (archive/cpp:test/native/twist_persistence.hpp, since
//! 2026-10-11 archive/cpp:test/native/twist_persistence.hpp):
//! `persistence_diagram` (homology with the twist),
//! `persistence_diagram_cohomology` (coboundary columns with clearing) and
//! `persistence_diagram_auto`, over simplicial complexes and general cell
//! complexes, Z/p for every prime p <= 2^31 - 1, the diagram one list per
//! dimension.
//!
//! ORACLES
//!  * The C++ reducer it replaces. tests/fixtures/persistence/cases.txt is
//!    recorded by generate.mjs in that folder (provenance in its README.md)
//!    through the public API of @topolab/tda-wasm 0.3: each complex as the
//!    arrays the API returned (vertex lists increasing), and its diagram over
//!    Z/2, Z/3, Z/5, Z/7, Z/46337 and Z/2147483647 as `persistence(complex,
//!    { coeff })` returns it, one `[birth, death, ...]` array per dimension
//!    (the Rust core orders the complex, the C++ `persistence_diagram_auto`
//!    reduces it), or for grids that are neither 2D nor 3D as
//!    `cubicalPersistence(image, { coeff })` returns it (the same reducer
//!    over the cubical cells of `cubicalComplex(image)`). Fixtures: Rips from
//!    points and from a distance matrix, alpha 3D (weighted and not, a
//!    degenerate grid), alpha 2D (the coupled alpha complex with every point a
//!    survivor, and with two colours), Čech, Delaunay–Čech, cubical grids of
//!    1, 4, 5 and 6 axes, and hand-made complexes: RP^2 and the Klein bottle
//!    (Z/2 and odd fields differ), the torus, S^2, S^3, a filtration of ties
//!    with both signs of zero and many zero-length pairs, a hollow and a
//!    filled tetrahedron, vertices only, one vertex at -0.
//!  * The brute-force reduction of tests/common (the standard column
//!    algorithm over Z/p, written separately) on random simplicial complexes
//!    and on random cubical grids whose boundary is built here from the
//!    bitmap coordinates, compared as multisets.
//!  * GUDHI 3.12 (SimplexTree and CubicalComplex persistence) on the fixture
//!    complexes, run at development time outside the repository; see the
//!    README next to the fixtures. Never a dependency.
//!
//! FAILURE LIST, written before the code. "how" names the test that catches it.
//!  P1  a pair differs from the C++ reducer's: dimension, birth, death, the
//!      f64 bits (-0 against +0 included) or the position in its dimension's
//!      list ............................................ fixtures_reproduced
//!  P2  homology, cohomology and auto disagree on the pairs, their cells or
//!      their order .................. fixtures_reproduced, random_simplicial,
//!                                                          random_cubical
//!  P3  a pairing that matches the fixtures by luck but is wrong elsewhere
//!      (clearing a column that is not zero, a stale pivot, the twist taking
//!      the wrong dimension first) ...... random_simplicial, random_cubical
//!                                                        (brute force)
//!  P4  the documented order broken: within a dimension the finite pairs by
//!      death cell, then the essential classes by birth cell; a pair whose
//!      cells are not the ones its values and dimension say
//!      ..................... check_structure, run on every diagram computed
//!  P5  zero-length pairs: the kept/dropped rule is `value(death) -
//!      value(birth) > 0`, exactly: equal values, -0 against +0, a death at
//!      +inf, -inf - -inf, NaN (the reducer itself refuses no value)
//!      ......................................... zero_length_pairs_are_dropped
//!  P6  torsion: RP^2 and the Klein bottle have an H1 (and H2) class over
//!      Z/2 that odd fields do not have ............... torsion_depends_on_field
//!  P7  large primes: a product or a sum overflowing near 2^31, the inverse
//!      table's end (65521 with one, 65537 without), a wrong inverse past it
//!      ......... fixtures_reproduced (2147483647 recorded),
//!                large_primes_reproduce_torsion_free_fixtures,
//!                random_simplicial and random_cubical (brute force at 2^31 - 1)
//!  P8  field validation: main's C++ check, "coefficient field must be a
//!      prime, got {p}" for p <= 1 and for a composite (a square of a prime
//!      included), every prime up to 2^31 - 1 taken; made before anything
//!      else, an empty complex included .................. field_validation
//!  P9  facet counts: d + 1 for a simplex; for a general cell two for an edge
//!      and at least one otherwise; the C++ text ............ facet_counts
//!  P10 a facet that does not precede its coface (after it, or the cell
//!      itself), refused before any index is used ...... facet_order
//!  P11 an edge naming a cell that is not a vertex, first or second facet
//!      .................................................... edge_facets
//!  P12 which error an input with several gets: each path checks in the
//!      C++'s order (homology: every edge in the dimension-0 pass, then the
//!      cells it reads top dimension first, never the boundary of a cleared
//!      cell; cohomology: every boundary first, then the edges) ...... error_order
//!  P13 a facet of the wrong dimension (a cell of dimension >= 2 listing
//!      anything but a (d-1)-cell). The C++ does not check it and reduces a
//!      meaningless column, which can index the stored columns of another
//!      dimension; refused here with a message of its own, where the C++
//!      would first reduce with that cell, after every C++ check made up to
//!      there (an input failing one of those gets the C++ text)
//!      ................................................ wrong_dimension_facets
//!  P14 general cell complexes: the count rule above, the alternating signs
//!      of facet j, facets listed in any order, cubical cells .. polygon_cells,
//!      facets_listed_in_decreasing_order, fixtures_reproduced (cubical),
//!      random_cubical
//!  P15 small and degenerate complexes: empty, one vertex, vertices only, the
//!      elder rule's ties (equal values, the later vertex dies) and its
//!      essential classes in the order of their oldest vertex .... small_complexes
//!  P16 the auto pick (cohomology exactly when the top dimension has more
//!      cells than the one below) ............................ auto_pick
//!  P17 the per-dimension diagram (the primary output, as the 0.3 API gives
//!      it) wrong: a dimension of the complex missing (one list per dimension
//!      0..=top, empty ones included), the lists not the flat order cut by
//!      dimension, `birth_death` not `[birth, death, ...]` in that order
//!      ................................ check_structure, fixtures_reproduced
//!  P18 non-determinism: two runs, or two views of the same arrays, differ
//!      ............................................................ deterministic
//!  P19 per-cell allocation in the reduction loops (tests/persistence_alloc.rs)
//!  P20 a view built from inconsistent arrays panics or reads out of bounds
//!      instead of refusing ............................. view_construction
//!  P21 a prefix of the order (a subcomplex) reduced differently from the
//!      same subcomplex built on its own ......................... prefixes
//!  P22 (found while porting the previous version of this reducer, by a
//!      differential test against the C++) a cell of dimension >= 2 listing a
//!      facet twice: the C++ sorts the column without merging the repeated
//!      rows, a pivot can stop cancelling and the reduction then loops
//!      forever (Z/2 and Z/3 reproduced on main's C++; a port that copies it
//!      hangs too). Refused here, naming the smallest repeated facet, with
//!      the placement of P13; an edge may still list one vertex twice
//!      ......................................... repeated_facets, facet_counts
//!  P23 trusted views (FilteredCells::is_trusted): the views of what the Rust
//!      core builds itself (FlatComplex::from_complex and its prefixes,
//!      CubicalView) skip the two checks of P13 and P22 and reduce as the C++
//!      does, on malformed input too wherever the C++ is defined (where it
//!      reads out of range, from a stale pivot entry, the Rust panics or
//!      returns meaningless pairs; a repeated row can loop forever in both);
//!      every C++ check is still made; every other view keeps both checks;
//!      trusted and checked views of the same arrays give the same
//!      diagrams ............................................... trusted_views
//!  P24 a dimension past what a u8 holds (cells read with u32 dimensions: a
//!      zigzag's cone over a cell of dimension 255 or more goes past 255) .. tall_cells
//!
//! The C++ texts are compared as the payload of `Error::InvalidInput` (its
//! `Display` adds "invalid input: "); each expected text of P8 to P12 was
//! checked against main's C++ reducer compiled natively.
//!
//! The C and C++ named here (`archive/cpp:test/native/…`,
//! `archive/cpp:benchmarks/…/*.cpp`, `archive/cpp:rust/tda-core-c`) left main
//! on 2026-10-16 and are on the branch `archive/cpp` (tag
//! `archive/cpp-2026-10-16`); main keeps the fixtures recorded from them,
//! which this file checks.
mod common;

use std::sync::OnceLock;

use common::{assert_same, reduce_cells, Cell, Rng};
use tda_core::complex::{cubical_cells, Complex, CubicalCells};
use tda_core::persistence::{
    persistence_diagram, persistence_diagram_auto, persistence_diagram_cohomology,
    top_outnumbers_below, validate_coefficient_field, CubicalView, Diagram, DiagramPair,
    FilteredCells, FlatComplex,
};
use tda_core::{Error, Pair, MAX_MODULUS};

const INF: f64 = f64::INFINITY;

/// The largest field, 2^31 - 1 (a prime; `MAX_MODULUS`).
const MAX_FIELD: i32 = i32::MAX;

/// The fields every fixture was recorded with.
const RECORDED_FIELDS: [i32; 6] = [2, 3, 5, 7, 46337, MAX_FIELD];

/// Primes past the recorded ones: the last with an inverse table, the first
/// without, a large one.
const LARGE_PRIMES: [i32; 3] = [65521, 65537, 1_000_000_007];

// ---- running the three reductions -------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Path {
    Homology,
    Cohomology,
    Auto,
}

const PATHS: [Path; 3] = [Path::Homology, Path::Cohomology, Path::Auto];

fn run<C: FilteredCells + ?Sized>(cx: &C, p: i32, path: Path) -> Result<Diagram, Error> {
    match path {
        Path::Homology => persistence_diagram(cx, p),
        Path::Cohomology => persistence_diagram_cohomology(cx, p),
        Path::Auto => persistence_diagram_auto(cx, p),
    }
}

/// The message of an `InvalidInput` error, or "(ok)".
fn text(r: Result<Diagram, Error>) -> String {
    match r {
        Ok(_) => "(ok)".to_string(),
        Err(Error::InvalidInput(m)) => m,
        Err(e) => panic!("expected InvalidInput, got {e:?}"),
    }
}

/// What each path says about `cx` over Z/`p`.
fn texts(cx: &dyn FilteredCells, p: i32) -> [String; 3] {
    PATHS.map(|path| text(run(cx, p, path)))
}

/// The same text from every path.
fn all(m: &str) -> [String; 3] {
    [m.to_string(), m.to_string(), m.to_string()]
}

fn same_pair(a: &DiagramPair, b: &DiagramPair) -> bool {
    a.dimension == b.dimension
        && a.birth.to_bits() == b.birth.to_bits()
        && a.death.to_bits() == b.death.to_bits()
        && a.birth_cell == b.birth_cell
        && a.death_cell == b.death_cell
}

/// Bit-for-bit equality of two diagrams, cells and dimensions included.
fn same_diagram(a: &Diagram, b: &Diagram) -> Result<(), String> {
    if a.num_dimensions() != b.num_dimensions() {
        return Err(format!(
            "{} dimensions against {}",
            a.num_dimensions(),
            b.num_dimensions()
        ));
    }
    for (d, (x, y)) in a.dimensions().zip(b.dimensions()).enumerate() {
        if x.len() != y.len() {
            return Err(format!(
                "dimension {d}: {} pairs against {}",
                x.len(),
                y.len()
            ));
        }
        for (i, (p, q)) in x.iter().zip(y).enumerate() {
            if !same_pair(p, q) {
                return Err(format!("dimension {d}, pair {i}: {p:?} against {q:?}"));
            }
        }
    }
    Ok(())
}

/// P4, P5, P17: the documented order, the cells behind every pair, the
/// zero-length rule and the per-dimension shape, read off the complex.
fn check_structure(cx: &dyn FilteredCells, dg: &Diagram) -> Result<(), String> {
    let n = cx.num_cells();
    let dims = (0..n)
        .map(|k| cx.dimension(k) as usize + 1)
        .max()
        .unwrap_or(0);
    if dg.num_dimensions() != dims {
        return Err(format!(
            "{} dimensions in the diagram, {dims} in the complex",
            dg.num_dimensions()
        ));
    }
    let lists: Vec<&[DiagramPair]> = dg.dimensions().collect();
    if lists.len() != dims {
        return Err(format!("dimensions() gave {} lists", lists.len()));
    }
    let joined: Vec<DiagramPair> = lists.iter().flat_map(|s| s.iter().copied()).collect();
    if joined.len() != dg.len() || !joined.iter().zip(dg.pairs()).all(|(a, b)| same_pair(a, b)) {
        return Err("pairs() is not the per-dimension lists end to end".into());
    }
    if !dg.dimension(dims).is_empty() || !dg.dimension(dims + 7).is_empty() {
        return Err("a dimension past the top has pairs".into());
    }
    for (d, list) in lists.iter().enumerate() {
        if list.len() != dg.dimension(d).len() {
            return Err(format!("dimension({d}) is not the list of dimensions()"));
        }
        let flat: Vec<u64> = dg.birth_death(d).iter().map(|x| x.to_bits()).collect();
        let want: Vec<u64> = list
            .iter()
            .flat_map(|p| [p.birth.to_bits(), p.death.to_bits()])
            .collect();
        if flat != want {
            return Err(format!(
                "birth_death({d}) is not [birth, death, ...] of the list"
            ));
        }
        let mut last_death: Option<u32> = None;
        let mut last_essential: Option<u32> = None;
        for p in list.iter() {
            let b = p.birth_cell;
            if p.dimension as usize != d || b >= n || cx.dimension(b) as usize != d {
                return Err(format!(
                    "dimension {d}: {p:?} has the wrong dimension or birth cell"
                ));
            }
            if p.birth.to_bits() != cx.value(b).to_bits() {
                return Err(format!("{p:?}: birth is not the value of its birth cell"));
            }
            match p.death_cell {
                Some(k) => {
                    if last_essential.is_some() {
                        return Err(format!("{p:?}: a finite pair after an essential class"));
                    }
                    if k >= n || k <= b || cx.dimension(k) as usize != d + 1 {
                        return Err(format!("{p:?}: bad death cell"));
                    }
                    if p.death.to_bits() != cx.value(k).to_bits() {
                        return Err(format!("{p:?}: death is not the value of its death cell"));
                    }
                    // The C++ expression, NaN and all.
                    let positive_length = cx.value(k) - cx.value(b) > 0.0;
                    if !positive_length {
                        return Err(format!("{p:?}: a pair of length zero was kept"));
                    }
                    if last_death.is_some_and(|l| l >= k) {
                        return Err(format!("{p:?}: finite pairs not by increasing death cell"));
                    }
                    last_death = Some(k);
                }
                None => {
                    if p.death.to_bits() != INF.to_bits() {
                        return Err(format!("{p:?}: an essential class must die at +inf"));
                    }
                    if last_essential.is_some_and(|l| l >= b) {
                        return Err(format!(
                            "{p:?}: essential classes not by increasing birth cell"
                        ));
                    }
                    last_essential = Some(b);
                }
            }
        }
    }
    Ok(())
}

// ---- the fixture --------------------------------------------------------------

enum Input {
    Simplicial {
        vertices: Vec<i32>,
        offsets: Vec<u32>,
        filtrations: Vec<f64>,
    },
    Cubical {
        /// The API's shape (NumPy order: the last axis fastest).
        shape: Vec<usize>,
        data: Vec<f64>,
        cells: CubicalCells,
    },
}

/// One recorded diagram: per dimension, `[birth, death, ...]` as the API's
/// `pairs[k]`.
type Recorded = Vec<Vec<f64>>;

struct Case {
    name: String,
    input: Input,
    /// Per recorded field, its diagram.
    diagrams: Vec<(i32, Recorded)>,
}

impl Case {
    /// The grid's extents in the Rust core's order (axis 0 fastest): the
    /// API's shape reversed.
    fn extents(&self) -> Vec<usize> {
        match &self.input {
            Input::Cubical { shape, .. } => shape.iter().rev().copied().collect(),
            Input::Simplicial { .. } => panic!("{} is not a grid", self.name),
        }
    }
}

/// Numbers written as the shortest decimal that reads back to the same
/// double (JavaScript's own; "inf", "-inf" and "-0" spelled out), parsed by
/// Rust's correctly rounded parser: every bit comes back.
fn decimals<'a>(tokens: impl Iterator<Item = &'a str>) -> Vec<f64> {
    tokens
        .map(|t| {
            t.parse::<f64>()
                .unwrap_or_else(|_| panic!("not a number: {t:?}"))
        })
        .collect()
}

fn integers<'a, T: std::str::FromStr>(tokens: impl Iterator<Item = &'a str>) -> Vec<T> {
    tokens
        .map(|t| {
            t.parse::<T>()
                .unwrap_or_else(|_| panic!("not an integer: {t:?}"))
        })
        .collect()
}

/// tests/fixtures/persistence/cases.txt: a first line naming the format,
/// `#` comments, `fields p ...`, then per case `case <name>`, `how <text>`,
/// the complex (`vertices`, `offsets`, `filtrations`) or the grid (`shape`,
/// `data`, `cells`, `dims`, `filtrations`), one `pairs <field> <dimension>
/// <birth death ...>` line per field and dimension, and `end`.
fn fixtures() -> &'static [Case] {
    static CASES: OnceLock<Vec<Case>> = OnceLock::new();
    CASES.get_or_init(|| {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/fixtures/persistence/cases.txt"
        );
        let text = std::fs::read_to_string(path).expect("read the fixture");
        let mut lines = text.lines();
        assert_eq!(
            lines.next(),
            Some("tda-wasm persistence fixtures, format 1"),
            "the fixture's first line"
        );
        let mut fields: Vec<i32> = Vec::new();
        let mut cases = Vec::new();
        let mut current: Option<(String, Entries)> = None;
        for line in lines {
            if line.starts_with('#') || line.is_empty() {
                continue;
            }
            let (key, rest) = line.split_once(' ').unwrap_or((line, ""));
            match key {
                "fields" => fields = integers(rest.split_whitespace()),
                "case" => {
                    assert!(current.is_none(), "case {rest} inside another");
                    current = Some((rest.to_string(), Vec::new()));
                }
                "end" => {
                    let (name, entries) = current.take().expect("end outside a case");
                    cases.push(parse_case(name, &entries, &fields));
                }
                _ => {
                    let (_, entries) = current.as_mut().expect("a line outside a case");
                    let tokens = if key == "how" {
                        vec![rest.to_string()]
                    } else {
                        rest.split_whitespace().map(str::to_string).collect()
                    };
                    entries.push((key.to_string(), tokens));
                }
            }
        }
        assert!(current.is_none(), "the last case has no end");
        assert_eq!(fields, RECORDED_FIELDS, "the fixture's fields");
        cases
    })
}

/// A case's lines: the key and its tokens.
type Entries = Vec<(String, Vec<String>)>;

fn parse_case(name: String, entries: &Entries, fields: &[i32]) -> Case {
    let get = |key: &str| -> &[String] {
        &entries
            .iter()
            .find(|(k, _)| k == key)
            .unwrap_or_else(|| panic!("{name}: no {key}"))
            .1
    };
    let words = |key: &str| get(key).iter().map(String::as_str);
    let has = |key: &str| entries.iter().any(|(k, _)| k == key);
    let input = if has("vertices") {
        Input::Simplicial {
            vertices: integers(words("vertices")),
            offsets: integers(words("offsets")),
            filtrations: decimals(words("filtrations")),
        }
    } else {
        Input::Cubical {
            shape: integers(words("shape")),
            data: decimals(words("data")),
            cells: CubicalCells {
                cells: integers(words("cells")),
                dims: integers(words("dims")),
                values: decimals(words("filtrations")),
            },
        }
    };
    let mut diagrams: Vec<(i32, Recorded)> = fields.iter().map(|&p| (p, Vec::new())).collect();
    for (key, tokens) in entries {
        if key != "pairs" {
            continue;
        }
        let p: i32 = tokens[0].parse().expect("a field");
        let d: usize = tokens[1].parse().expect("a dimension");
        let values = decimals(tokens[2..].iter().map(String::as_str));
        assert!(values.len() % 2 == 0, "{name}: an odd pair list");
        let at = fields
            .iter()
            .position(|&f| f == p)
            .expect("a recorded field");
        let diagram = &mut diagrams[at].1;
        assert_eq!(diagram.len(), d, "{name}: Z/{p} dimensions out of order");
        diagram.push(values);
    }
    Case {
        name,
        input,
        diagrams,
    }
}

fn case(name: &str) -> &'static Case {
    fixtures()
        .iter()
        .find(|c| c.name == name)
        .unwrap_or_else(|| panic!("no fixture named {name}"))
}

/// Runs `f` on the reducer's view of a fixture's complex: the Rust core's
/// ordered complex (what `persistence` reduces) or the cubical cells.
fn with_view<R>(case: &Case, f: impl FnOnce(&dyn FilteredCells) -> R) -> R {
    match &case.input {
        Input::Simplicial {
            vertices,
            offsets,
            filtrations,
        } => {
            let mut complex = Complex::from_flat(vertices, offsets, filtrations).expect("valid");
            let view = FlatComplex::from_complex(&mut complex).expect("a view");
            f(&view)
        }
        Input::Cubical { cells, .. } => {
            let view = CubicalView::new(&case.extents(), cells).expect("a view");
            f(&view)
        }
    }
}

fn matches_recorded(got: &Diagram, want: &Recorded) -> Result<(), String> {
    if got.num_dimensions() != want.len() {
        return Err(format!(
            "{} dimensions, {} recorded",
            got.num_dimensions(),
            want.len()
        ));
    }
    for (d, w) in want.iter().enumerate() {
        let g = got.birth_death(d);
        if g.len() != w.len() {
            return Err(format!(
                "dimension {d}: {} values, {} recorded",
                g.len(),
                w.len()
            ));
        }
        if let Some(i) = (0..g.len()).find(|&i| g[i].to_bits() != w[i].to_bits()) {
            return Err(format!(
                "dimension {d}, pair {}: {} {:?}, recorded {:?}",
                i / 2,
                if i % 2 == 0 { "birth" } else { "death" },
                g[i],
                w[i]
            ));
        }
    }
    Ok(())
}

// ---- P1, P2, P4, P17: the fixtures ---------------------------------------------

#[test]
fn fixtures_reproduced() {
    let mut failures = Vec::new();
    let mut runs = 0;
    for case in fixtures() {
        with_view(case, |cx| {
            for (p, want) in &case.diagrams {
                for path in PATHS {
                    runs += 1;
                    match run(cx, *p, path) {
                        Ok(dg) => {
                            if let Err(e) = matches_recorded(&dg, want) {
                                failures.push(format!("{} Z/{p} {path:?}: {e}", case.name));
                            }
                            if let Err(e) = check_structure(cx, &dg) {
                                failures.push(format!("{} Z/{p} {path:?}: {e}", case.name));
                            }
                        }
                        Err(e) => failures.push(format!("{} Z/{p} {path:?}: {e}", case.name)),
                    }
                }
            }
        });
    }
    assert!(
        failures.is_empty(),
        "{} of {runs} runs differ from the C++ reducer:\n{}",
        failures.len(),
        failures.join("\n")
    );
    // Every family of the fixture is there (a truncated file fails here).
    for name in [
        "rips_points_circle_2d",
        "rips_points_3d",
        "rips_points_grid_ties",
        "rips_matrix_integer",
        "rips_matrix_infinite",
        "alpha_3d",
        "alpha_3d_weighted",
        "alpha_3d_grid",
        "alpha_2d",
        "alpha_2d_two_colours",
        "cech_2d",
        "cech_3d",
        "delaunay_cech_3d",
        "rp2",
        "rp2_ties",
        "klein_bottle",
        "torus",
        "sphere_2",
        "sphere_3",
        "ties_signed_zeros",
        "hollow_and_filled_tetrahedra",
        "vertices_only",
        "single_vertex_negative_zero",
        "cubical_1d",
        "cubical_1d_single",
        "cubical_4d",
        "cubical_4d_parity",
        "cubical_4d_flat",
        "cubical_5d",
        "cubical_6d",
    ] {
        case(name);
    }
}

/// The complexes are what the API returned: the cubical cells are the Rust
/// core's cells of the recorded grid (the simplicial ones are reordered by
/// the same Rust core in `with_view`).
#[test]
fn fixture_cells_are_the_rust_cores() {
    for case in fixtures() {
        if let Input::Cubical { data, cells, .. } = &case.input {
            let again = cubical_cells(&case.extents(), data).expect("cells");
            assert!(
                again == *cells,
                "{}: cells differ from the recorded ones",
                case.name
            );
        }
    }
}

// ---- P6: torsion ------------------------------------------------------------------

fn essential_dims(dg: &Diagram) -> Vec<u32> {
    dg.pairs()
        .iter()
        .filter(|p| p.death_cell.is_none())
        .map(|p| p.dimension)
        .collect()
}

/// A closed simplicial complex from its maximal simplices, every face at
/// `value(face)` (which must be monotone), as `Complex::from_flat` takes it.
fn closure(maximal: &[&[i32]], value: &dyn Fn(&[i32]) -> f64) -> (Vec<i32>, Vec<u32>, Vec<f64>) {
    let mut faces: Vec<Vec<i32>> = Vec::new();
    for s in maximal {
        for mask in 1u32..(1 << s.len()) {
            let mut f: Vec<i32> = (0..s.len())
                .filter(|&i| mask & (1 << i) != 0)
                .map(|i| s[i])
                .collect();
            f.sort_unstable();
            faces.push(f);
        }
    }
    faces.sort();
    faces.dedup();
    let (mut vertices, mut offsets, mut values) = (Vec::new(), vec![0u32], Vec::new());
    for f in &faces {
        vertices.extend_from_slice(f);
        offsets.push(vertices.len() as u32);
        values.push(value(f));
    }
    (vertices, offsets, values)
}

/// The 6-vertex real projective plane (H1 = Z/2 over the integers).
const RP2: [[i32; 3]; 10] = [
    [0, 1, 2],
    [0, 2, 3],
    [0, 3, 4],
    [0, 4, 5],
    [0, 5, 1],
    [1, 2, 4],
    [2, 3, 5],
    [3, 4, 1],
    [4, 5, 2],
    [5, 1, 3],
];

/// The Klein bottle as a 4 x 4 grid of squares, each split along a
/// diagonal: (i, j) ~ (i + 4, j) and (i, 4) ~ (-i, 0) (H1 = Z + Z/2).
fn klein_bottle() -> Vec<[i32; 3]> {
    let k = 4;
    let v = |i: i32, j: i32| -> i32 {
        let (i, j) = if j == k { (-i, 0) } else { (i, j) };
        j * k + i.rem_euclid(k)
    };
    let mut t = Vec::new();
    for j in 0..k {
        for i in 0..k {
            let (a, b, c, d) = (v(i, j), v(i + 1, j), v(i, j + 1), v(i + 1, j + 1));
            t.push([a, b, d]);
            t.push([a, c, d]);
        }
    }
    t
}

#[test]
fn torsion_depends_on_field() {
    let by_dimension = |s: &[i32]| (s.len() - 1) as f64;
    let rp2: Vec<&[i32]> = RP2.iter().map(|t| &t[..]).collect();
    let klein = klein_bottle();
    let klein: Vec<&[i32]> = klein.iter().map(|t| &t[..]).collect();
    for (name, maximal, z2, odd) in [
        ("rp2", &rp2, vec![0, 1, 2], vec![0]),
        ("klein_bottle", &klein, vec![0, 1, 1, 2], vec![0, 1]),
    ] {
        let (v, o, f) = closure(maximal, &by_dimension);
        let mut complex = Complex::from_flat(&v, &o, &f).expect("a valid surface");
        let view = FlatComplex::from_complex(&mut complex).unwrap();
        for path in PATHS {
            assert_eq!(
                essential_dims(&run(&view, 2, path).unwrap()),
                z2,
                "{name} Z/2 {path:?}"
            );
            for p in [3, 5, 7, 46337, 65521, 65537, MAX_FIELD] {
                let dg = run(&view, p, path).unwrap();
                assert_eq!(essential_dims(&dg), odd, "{name} Z/{p} {path:?}");
            }
        }
        // The recorded fixture of the same surface says the same.
        with_view(case(name), |cx| {
            for (p, recorded) in &case(name).diagrams {
                let essential: Vec<u32> = recorded
                    .iter()
                    .enumerate()
                    .flat_map(|(d, l)| l.chunks(2).filter(|bd| bd[1] == INF).map(move |_| d as u32))
                    .collect();
                let dg = run(cx, *p, Path::Auto).unwrap();
                assert_eq!(essential_dims(&dg), essential, "{name} fixture Z/{p}");
                assert_eq!(essential, if *p == 2 { z2.clone() } else { odd.clone() });
            }
        });
    }
}

// ---- P7: large primes -------------------------------------------------------------

#[test]
fn large_primes_reproduce_torsion_free_fixtures() {
    let bits = |r: &Recorded| -> Vec<Vec<u64>> {
        r.iter()
            .map(|l| l.iter().map(|x| x.to_bits()).collect())
            .collect()
    };
    let mut checked = 0;
    for case in fixtures() {
        let first = &case.diagrams[0].1;
        if !case.diagrams.iter().all(|(_, d)| bits(d) == bits(first)) {
            continue;
        }
        checked += 1;
        with_view(case, |cx| {
            for p in LARGE_PRIMES {
                for path in PATHS {
                    let dg = run(cx, p, path).unwrap();
                    if let Err(e) = matches_recorded(&dg, first) {
                        panic!("{} Z/{p} {path:?}: {e}", case.name);
                    }
                }
            }
        });
    }
    assert!(checked >= 20, "only {checked} torsion-free fixtures");
}

// ---- P8: the field -----------------------------------------------------------------

#[test]
fn field_validation() {
    let refused = |p: i32| format!("coefficient field must be a prime, got {p}");
    let check = |p: i32| match validate_coefficient_field(p) {
        Ok(()) => "(ok)".to_string(),
        Err(Error::InvalidInput(m)) => m,
        Err(e) => panic!("{e:?}"),
    };
    assert_eq!(MAX_FIELD as u32, MAX_MODULUS);
    // main's C++ (validate_coefficient_field of the C++ reducer,
    // archive/cpp:test/native/twist_persistence.hpp since 2026-10-11).
    for p in [
        i32::MIN,
        -3,
        0,
        1,
        4,
        9,
        15,
        // 2 * 23169: field_validation of
        // archive/cpp:test/native/test_alpha_persistence.cpp.
        46338,
        46341,         // 211^2
        46337 * 46337, // the largest square of a prime below 2^31
        65535,
        2_147_483_645, // 5 * 429496729
        2_147_483_646,
    ] {
        assert_eq!(check(p), refused(p), "p = {p}");
    }
    for p in [
        2,
        3,
        5,
        11,
        46337,
        46349, // past GUDHI's 32-bit limit
        65521,
        65537,
        1_000_000_007,
        MAX_FIELD,
    ] {
        assert_eq!(check(p), "(ok)", "p = {p}");
    }
    // Every reduction checks the field before it looks at the complex.
    let empty = Cells::new(&[]);
    assert_eq!(texts(&empty.simplicial(), 4), all(&refused(4)));
    assert_eq!(texts(&empty.simplicial(), 2), all("(ok)"));
    assert_eq!(
        texts(&triangle_with(&[3, 4]).simplicial(), 1),
        all(&refused(1))
    );
}

// ---- explicit complexes ----------------------------------------------------------

/// Explicit cells (dimension, value, facets) as the arrays of a FlatComplex.
struct Cells {
    dims: Vec<u8>,
    values: Vec<f64>,
    offsets: Vec<u32>,
    facets: Vec<u32>,
}

impl Cells {
    fn new(cells: &[(u8, f64, &[u32])]) -> Cells {
        let mut c = Cells {
            dims: Vec::new(),
            values: Vec::new(),
            offsets: vec![0],
            facets: Vec::new(),
        };
        for &(d, v, f) in cells {
            c.dims.push(d);
            c.values.push(v);
            c.facets.extend_from_slice(f);
            c.offsets.push(c.facets.len() as u32);
        }
        c
    }

    fn simplicial(&self) -> FlatComplex<'_> {
        FlatComplex::simplicial(&self.dims, &self.values, &self.offsets, &self.facets).unwrap()
    }

    fn cellular(&self) -> FlatComplex<'_> {
        FlatComplex::cellular(&self.dims, &self.values, &self.offsets, &self.facets).unwrap()
    }
}

/// The filled triangle {0, 1, 2}: vertices at 0, edges at 1, the triangle at
/// 2, its facets [01, 02, 12]. The hand-made complexes here omit, for facet
/// j, the j-th vertex in decreasing order (an edge {a < b} lists [a, b]);
/// any vertex order fixed for the whole complex gives the same pairs.
/// `triangle` replaces the triangle's facets.
fn triangle_with(triangle: &[u32]) -> Cells {
    Cells::new(&[
        (0, 0.0, &[]),
        (0, 0.0, &[]),
        (0, 0.0, &[]),
        (1, 1.0, &[0, 1]),
        (1, 1.0, &[0, 2]),
        (1, 1.0, &[1, 2]),
        (2, 2.0, triangle),
    ])
}

/// Cells as (dimension, value, facets), editable before `cells_of`.
type CellList = Vec<(u8, f64, Vec<u32>)>;

fn triangle_cells() -> CellList {
    vec![
        (0, 0.0, vec![]),
        (0, 0.0, vec![]),
        (0, 0.0, vec![]),
        (1, 1.0, vec![0, 1]),
        (1, 1.0, vec![0, 2]),
        (1, 1.0, vec![1, 2]),
        (2, 2.0, vec![3, 4, 5]),
    ]
}

fn cells_of(list: &CellList) -> Cells {
    Cells::new(
        &list
            .iter()
            .map(|(d, v, f)| (*d, *v, &f[..]))
            .collect::<Vec<_>>(),
    )
}

/// The full tetrahedron: vertices 0-3 at 0, edges 4-9 at 1, triangles 10-13
/// at 2, the tetrahedron 14 at 3, and the edge index of a vertex pair.
fn tetrahedron() -> (CellList, impl Fn(u32, u32) -> u32) {
    let mut cells: CellList = Vec::new();
    for _ in 0..4 {
        cells.push((0, 0.0, vec![]));
    }
    let edges = [(0, 1), (0, 2), (1, 2), (0, 3), (1, 3), (2, 3)];
    for &(a, b) in &edges {
        cells.push((1, 1.0, vec![a, b]));
    }
    let e = move |a: u32, b: u32| 4 + edges.iter().position(|&x| x == (a, b)).unwrap() as u32;
    for &(a, b, c) in &[(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)] {
        cells.push((2, 2.0, vec![e(a, b), e(a, c), e(b, c)]));
    }
    cells.push((3, 3.0, vec![13, 12, 11, 10]));
    (cells, e)
}

// ---- P9, P10, P11: the C++ checks ----------------------------------------------

#[test]
fn facet_counts() {
    let count = |k: u32, d: u32, m: usize| {
        all(&format!(
            "filtered complex: cell {k} of dimension {d} lists {m} facets"
        ))
    };
    let edge1 = Cells::new(&[(0, 0.0, &[]), (0, 0.0, &[]), (1, 1.0, &[0])]);
    let edge3 = Cells::new(&[(0, 0.0, &[]), (0, 0.0, &[]), (1, 1.0, &[0, 1, 0])]);
    for c in [&edge1, &edge3] {
        let m = c.facets.len();
        assert_eq!(texts(&c.simplicial(), 2), count(2, 1, m));
        assert_eq!(texts(&c.cellular(), 3), count(2, 1, m));
    }
    assert_eq!(
        texts(&triangle_with(&[3, 4]).simplicial(), 2),
        count(6, 2, 2)
    );
    assert_eq!(
        texts(&triangle_with(&[3, 4, 5, 5]).simplicial(), 3),
        count(6, 2, 4)
    );
    assert_eq!(texts(&triangle_with(&[]).simplicial(), 5), count(6, 2, 0));
    // A general cell: at least one facet from dimension 2 on.
    assert_eq!(texts(&triangle_with(&[]).cellular(), 2), count(6, 2, 0));
    assert_eq!(texts(&triangle_with(&[3, 4, 5]).cellular(), 3), all("(ok)"));
    assert_eq!(texts(&triangle_with(&[3]).cellular(), 3), all("(ok)"));
    // Four facets are fine for a general cell (polygon_cells); a facet listed
    // twice is not (P22).
    assert_eq!(
        texts(&triangle_with(&[3, 4, 5, 5]).cellular(), 3),
        all("filtered complex: cell 6 of dimension 2 lists cell 5 more than once as a facet")
    );
    // A tetrahedron with three facets.
    let (mut cells, _) = tetrahedron();
    cells[14].2 = vec![13, 12, 11];
    assert_eq!(texts(&cells_of(&cells).simplicial(), 2), count(14, 3, 3));
}

#[test]
fn facet_order() {
    let msg = |k: u32| {
        all(&format!(
            "filtered complex: a facet of cell {k} does not precede it in the filtration order"
        ))
    };
    // archive/cpp:test/native/test_alpha_persistence.cpp,
    // reducer_refuses_a_face_after_its_coface.
    let after = Cells::new(&[(0, 0.0, &[]), (1, 1.0, &[0, 2]), (0, 2.0, &[])]);
    assert_eq!(texts(&after.simplicial(), 2), msg(1));
    assert_eq!(texts(&after.cellular(), 2), msg(1));
    let itself = Cells::new(&[(0, 0.0, &[]), (1, 1.0, &[1, 0])]);
    assert_eq!(texts(&itself.simplicial(), 3), msg(1));
    // Past the end of the complex: refused, not indexed.
    assert_eq!(texts(&triangle_with(&[3, 4, 7]).simplicial(), 2), msg(6));
    assert_eq!(
        texts(&triangle_with(&[3, 4, u32::MAX]).simplicial(), 7),
        msg(6)
    );
    assert_eq!(texts(&triangle_with(&[6, 4, 5]).cellular(), 2), msg(6));
}

#[test]
fn edge_facets() {
    let msg = |k: u32, v: u32| {
        all(&format!(
            "filtered complex: edge {k} lists cell {v}, which is not a vertex, as a facet"
        ))
    };
    let first = Cells::new(&[
        (0, 0.0, &[]),
        (0, 0.0, &[]),
        (0, 0.0, &[]),
        (1, 1.0, &[0, 1]),
        (1, 1.0, &[0, 2]),
        (1, 1.0, &[3, 2]),
    ]);
    assert_eq!(texts(&first.simplicial(), 2), msg(5, 3));
    assert_eq!(texts(&first.cellular(), 3), msg(5, 3));
    let second = Cells::new(&[
        (0, 0.0, &[]),
        (0, 0.0, &[]),
        (0, 0.0, &[]),
        (1, 1.0, &[0, 1]),
        (1, 1.0, &[1, 3]),
    ]);
    assert_eq!(texts(&second.simplicial(), 5), msg(4, 3));
    // Both facets wrong: the first one is named.
    let both = Cells::new(&[
        (0, 0.0, &[]),
        (0, 0.0, &[]),
        (1, 1.0, &[0, 1]),
        (1, 1.0, &[0, 1]),
        (1, 1.0, &[3, 2]),
    ]);
    assert_eq!(texts(&both.simplicial(), 2), msg(4, 3));
    // A loop edge (both facets one vertex) is not refused: it closes a cycle.
    let one_loop = Cells::new(&[(0, 0.0, &[]), (1, 1.0, &[0, 0])]);
    for path in PATHS {
        let dg = run(&one_loop.cellular(), 3, path).unwrap();
        assert_eq!(essential_dims(&dg), vec![0, 1], "{path:?}");
    }
}

// ---- P12: which error comes first --------------------------------------------------

#[test]
fn error_order() {
    // Edge 5 names an edge and the triangle 7 lists two facets. Homology
    // reads every edge before any triangle; cohomology reads every boundary
    // (count and order) before it looks at an edge's vertices. Auto takes
    // homology here (one triangle, four edges). Texts from the C++ reducer.
    let two = Cells::new(&[
        (0, 0.0, &[]),
        (0, 0.0, &[]),
        (0, 0.0, &[]),
        (1, 1.0, &[0, 1]),
        (1, 1.0, &[0, 2]),
        (1, 1.0, &[3, 2]),
        (1, 1.0, &[1, 2]),
        (2, 2.0, &[3, 4]),
    ]);
    let edge = "filtered complex: edge 5 lists cell 3, which is not a vertex, as a facet";
    let count = "filtered complex: cell 7 of dimension 2 lists 2 facets";
    assert_eq!(texts(&two.simplicial(), 2), [edge, count, edge]);

    // A tetrahedron whose last triangle lists itself as a facet. Homology
    // clears that triangle (it is the pivot of the tetrahedron's column) and
    // never reads its boundary, so it reduces the complex, as the C++ does;
    // cohomology reads every boundary and refuses it. Auto takes homology.
    let (mut cells, _) = tetrahedron();
    let good = cells_of(&cells);
    cells[13].2[2] = 13;
    let bad = cells_of(&cells);
    let want: [(u32, f64, f64, u32, Option<u32>); 8] = [
        (0, 0.0, 1.0, 1, Some(4)),
        (0, 0.0, 1.0, 2, Some(5)),
        (0, 0.0, 1.0, 3, Some(7)),
        (0, 0.0, INF, 0, None),
        (1, 1.0, 2.0, 6, Some(10)),
        (1, 1.0, 2.0, 8, Some(11)),
        (1, 1.0, 2.0, 9, Some(12)),
        (2, 2.0, 3.0, 13, Some(14)),
    ];
    let as_tuples = |dg: &Diagram| -> Vec<(u32, f64, f64, u32, Option<u32>)> {
        dg.pairs()
            .iter()
            .map(|p| (p.dimension, p.birth, p.death, p.birth_cell, p.death_cell))
            .collect()
    };
    for c in [&good, &bad] {
        for path in [Path::Homology, Path::Auto] {
            assert_eq!(as_tuples(&run(&c.simplicial(), 2, path).unwrap()), want);
        }
    }
    assert_eq!(
        as_tuples(&run(&good.simplicial(), 3, Path::Cohomology).unwrap()),
        want
    );
    assert_eq!(
        text(run(&bad.simplicial(), 2, Path::Cohomology)),
        "filtered complex: a facet of cell 13 does not precede it in the filtration order"
    );
    assert!(!top_outnumbers_below(&bad.simplicial()));
}

// ---- P13: facets of the wrong dimension ---------------------------------------------

#[test]
fn wrong_dimension_facets() {
    let msg = |k: u32, d: u32, f: u32, e: u32| {
        format!("filtered complex: cell {k} of dimension {d} lists cell {f}, of dimension {e}, as a facet")
    };
    // A triangle listing a vertex: right count, right order, wrong dimension.
    let vertex = triangle_with(&[3, 4, 2]);
    assert_eq!(texts(&vertex.simplicial(), 2), all(&msg(6, 2, 2, 0)));
    assert_eq!(texts(&vertex.cellular(), 3), all(&msg(6, 2, 2, 0)));
    // A tetrahedron listing an edge.
    let mut cells = triangle_cells();
    cells.push((3, 3.0, vec![6, 6, 5, 6]));
    assert_eq!(
        texts(&cells_of(&cells).simplicial(), 2),
        all(&msg(7, 3, 5, 1))
    );
    // The C++ errors still come first: an edge naming a non-vertex after the
    // bad triangle is what the C++ reports (it never looks at dimensions),
    // in both paths.
    let mut cells = triangle_cells();
    cells[6].2 = vec![3, 4, 2];
    cells.push((1, 3.0, vec![3, 0]));
    assert_eq!(
        texts(&cells_of(&cells).simplicial(), 2),
        all("filtered complex: edge 7 lists cell 3, which is not a vertex, as a facet")
    );
}

// ---- P22: a facet listed twice ---------------------------------------------------

#[test]
fn repeated_facets() {
    let msg = |k: u32, d: u32, f: u32| {
        format!(
            "filtered complex: cell {k} of dimension {d} lists cell {f} more than once as a facet"
        )
    };
    // The input on which the C++ reducer loops forever: the 2-cell 4 lists
    // edge 3 twice, the 2-cell 5 then reduces against it. Every path and
    // field returns (the test finishing is the check), with the message.
    let hang = Cells::new(&[
        (0, 0.0, &[]),
        (0, 0.0, &[]),
        (1, 1.0, &[0, 1]),
        (1, 1.0, &[0, 1]),
        (2, 2.0, &[2, 3, 3]),
        (2, 2.0, &[2, 3]),
    ]);
    for p in [2, 3, 5, 46337, MAX_FIELD] {
        assert_eq!(texts(&hang.cellular(), p), all(&msg(4, 2, 3)), "Z/{p}");
    }
    // The smallest repeated facet is named, whatever the listing order.
    let twice = Cells::new(&[
        (0, 0.0, &[]),
        (0, 0.0, &[]),
        (0, 0.0, &[]),
        (1, 1.0, &[0, 1]),
        (1, 1.0, &[0, 2]),
        (1, 1.0, &[1, 2]),
        (2, 2.0, &[5, 4, 4, 5, 3]),
    ]);
    for p in [2, 3] {
        assert_eq!(texts(&twice.cellular(), p), all(&msg(6, 2, 4)), "Z/{p}");
    }
    // A wrong dimension in the same cell is reported first (P13 before P22).
    let both = triangle_with(&[3, 2, 3]);
    assert_eq!(
        texts(&both.cellular(), 2),
        all("filtered complex: cell 6 of dimension 2 lists cell 2, of dimension 0, as a facet")
    );
    // The C++ errors still come first: an edge naming a non-vertex after the
    // cell with the repeated facet.
    let mut cells = triangle_cells();
    cells[6].2 = vec![3, 4, 4];
    cells.push((1, 3.0, vec![3, 0]));
    assert_eq!(
        texts(&cells_of(&cells).cellular(), 2),
        all("filtered complex: edge 7 lists cell 3, which is not a vertex, as a facet")
    );
    // A cleared cell is not read by homology (P12), so its repeated facet is
    // not seen there, as in the C++; cohomology reads every boundary and
    // refuses it (the C++ cohomology happens to finish on this input, with
    // the pairs of homology).
    let (mut cells, e) = tetrahedron();
    cells[13].2 = vec![e(1, 2), e(1, 2), e(2, 3)];
    let cleared = cells_of(&cells);
    let [h, c, a] = texts(&cleared.cellular(), 2);
    assert_eq!((h.as_str(), a.as_str()), ("(ok)", "(ok)"));
    assert_eq!(c, msg(13, 2, e(1, 2)));
}

// ---- P23: trusted views -------------------------------------------------------------

/// A view that claims to be trusted, over any FlatComplex.
struct Trusting<'a>(FlatComplex<'a>);

impl FilteredCells for Trusting<'_> {
    fn num_cells(&self) -> u32 {
        self.0.num_cells()
    }
    fn dimension(&self, k: u32) -> u32 {
        self.0.dimension(k)
    }
    fn value(&self, k: u32) -> f64 {
        self.0.value(k)
    }
    fn facets<'b>(&'b self, k: u32, buf: &'b mut Vec<u32>) -> &'b [u32] {
        self.0.facets(k, buf)
    }
    fn is_cell_complex(&self) -> bool {
        self.0.is_cell_complex()
    }
    fn is_trusted(&self) -> bool {
        true
    }
}

type Tuple = (u32, f64, f64, u32, Option<u32>);

fn tuples(dg: &Diagram) -> Vec<Tuple> {
    dg.pairs()
        .iter()
        .map(|p| (p.dimension, p.birth, p.death, p.birth_cell, p.death_cell))
        .collect()
}

#[test]
fn trusted_views() {
    // Which views are trusted.
    let c = triangle_with(&[3, 4, 5]);
    assert!(!c.simplicial().is_trusted() && !c.cellular().is_trusted());
    let (v, o, f) = closure(&[&[0, 1, 2]], &|s: &[i32]| s.len() as f64);
    let mut complex = Complex::from_flat(&v, &o, &f).unwrap();
    let view = FlatComplex::from_complex(&mut complex).unwrap();
    assert!(view.is_trusted() && view.prefix(3).is_trusted());
    let grid = cubical_cells(&[2, 2], &[0.0, 1.0, 2.0, 3.0]).unwrap();
    assert!(CubicalView::new(&[2, 2], &grid).unwrap().is_trusted());

    // A trusted view skips the two extra checks and reduces as the C++
    // does: main's C++ reducer on the malformed inputs of
    // wrong_dimension_facets (a triangle listing a vertex; there homology
    // and cohomology even disagree) and repeated_facets (a 2-cell listing
    // edge 5 twice), recorded with its native build.
    let wrong = triangle_with(&[3, 4, 2]);
    let homology: [Tuple; 5] = [
        (0, 0.0, 1.0, 1, Some(3)),
        (0, 0.0, 1.0, 2, Some(4)),
        (0, 0.0, INF, 0, None),
        (1, 1.0, 2.0, 4, Some(6)),
        (1, 1.0, INF, 5, None),
    ];
    let cohomology: [Tuple; 5] = [
        (0, 0.0, 1.0, 1, Some(3)),
        (0, 0.0, 1.0, 2, Some(4)),
        (0, 0.0, INF, 0, None),
        (1, 1.0, INF, 5, None),
        (2, 2.0, INF, 6, None),
    ];
    let t = Trusting(wrong.simplicial());
    assert_eq!(tuples(&run(&t, 2, Path::Homology).unwrap()), homology);
    assert_eq!(tuples(&run(&t, 2, Path::Auto).unwrap()), homology);
    assert_eq!(tuples(&run(&t, 2, Path::Cohomology).unwrap()), cohomology);
    assert_eq!(
        texts(&wrong.simplicial(), 2),
        all("filtered complex: cell 6 of dimension 2 lists cell 2, of dimension 0, as a facet")
    );
    let repeated = triangle_with(&[3, 4, 5, 5]);
    let want: [Tuple; 4] = [
        (0, 0.0, 1.0, 1, Some(3)),
        (0, 0.0, 1.0, 2, Some(4)),
        (0, 0.0, INF, 0, None),
        (1, 1.0, 2.0, 5, Some(6)),
    ];
    for p in [2, 3] {
        for path in PATHS {
            let dg = run(&Trusting(repeated.cellular()), p, path).unwrap();
            assert_eq!(tuples(&dg), want, "Z/{p} {path:?}");
        }
    }
    assert_eq!(
        texts(&repeated.cellular(), 3),
        all("filtered complex: cell 6 of dimension 2 lists cell 5 more than once as a facet")
    );

    // The C++ checks are made for a trusted view too.
    let after = Cells::new(&[(0, 0.0, &[]), (1, 1.0, &[0, 2]), (0, 2.0, &[])]);
    assert_eq!(
        texts(&Trusting(after.simplicial()), 2),
        all("filtered complex: a facet of cell 1 does not precede it in the filtration order")
    );
    assert_eq!(
        texts(&Trusting(triangle_with(&[3, 4]).simplicial()), 2),
        all("filtered complex: cell 6 of dimension 2 lists 2 facets")
    );
    let non_vertex = Cells::new(&[
        (0, 0.0, &[]),
        (0, 0.0, &[]),
        (0, 0.0, &[]),
        (1, 1.0, &[0, 1]),
        (1, 1.0, &[0, 2]),
        (1, 1.0, &[3, 2]),
    ]);
    assert_eq!(
        texts(&Trusting(non_vertex.simplicial()), 2),
        all("filtered complex: edge 5 lists cell 3, which is not a vertex, as a facet")
    );

    // Trusted and checked views of the same arrays: the same diagrams, on
    // every fixture.
    for case in fixtures() {
        match &case.input {
            Input::Simplicial {
                vertices,
                offsets,
                filtrations,
            } => {
                let mut complex = Complex::from_flat(vertices, offsets, filtrations).unwrap();
                complex.prepare(false, true).unwrap();
                let checked = FlatComplex::simplicial(
                    complex.dims(),
                    complex.values(),
                    complex.offsets(),
                    complex.facets(),
                )
                .unwrap();
                assert!(!checked.is_trusted());
                let trusted = Trusting(checked);
                for p in [2, 3] {
                    for path in PATHS {
                        same_diagram(
                            &run(&checked, p, path).unwrap(),
                            &run(&trusted, p, path).unwrap(),
                        )
                        .unwrap_or_else(|e| panic!("{} Z/{p} {path:?}: {e}", case.name));
                    }
                }
            }
            Input::Cubical { cells, .. } => {
                let trusted = CubicalView::new(&case.extents(), cells).unwrap();
                let mut buf = Vec::new();
                let (mut offsets, mut facets) = (vec![0u32], Vec::new());
                for k in 0..trusted.num_cells() {
                    if trusted.dimension(k) > 0 {
                        facets.extend_from_slice(trusted.facets(k, &mut buf));
                    }
                    offsets.push(facets.len() as u32);
                }
                let checked =
                    FlatComplex::cellular(&cells.dims, &cells.values, &offsets, &facets).unwrap();
                for p in [2, 3] {
                    for path in PATHS {
                        same_diagram(
                            &run(&checked, p, path).unwrap(),
                            &run(&trusted, p, path).unwrap(),
                        )
                        .unwrap_or_else(|e| panic!("{} Z/{p} {path:?}: {e}", case.name));
                    }
                }
            }
        }
    }
}

// ---- P24: dimensions past 255 ----------------------------------------------------------

/// The `top`-sphere with two cells in each dimension, cell `2k + side` of
/// dimension `k` on the two cells of dimension `k - 1` (boundary `e0 - e1`,
/// so a boundary of boundary is zero over every field), valued `k`.
struct TallSphere {
    top: u32,
}

impl FilteredCells for TallSphere {
    fn num_cells(&self) -> u32 {
        2 * (self.top + 1)
    }
    fn dimension(&self, k: u32) -> u32 {
        k / 2
    }
    fn value(&self, k: u32) -> f64 {
        f64::from(k / 2)
    }
    fn facets<'a>(&'a self, k: u32, buf: &'a mut Vec<u32>) -> &'a [u32] {
        buf.clear();
        let d = k / 2;
        if d > 0 {
            buf.extend_from_slice(&[2 * (d - 1), 2 * (d - 1) + 1]);
        }
        buf
    }
    fn is_cell_complex(&self) -> bool {
        true
    }
}

#[test]
fn tall_cells() {
    for top in [254u32, 255, 256, 300] {
        let cx = TallSphere { top };
        let cells = brute_cells(&cx);
        for p in [2, 3] {
            let want = reduce_cells(&cells, p, top);
            for path in PATHS {
                let dg = run(&cx, p as i32, path).unwrap();
                assert_eq!(dg.num_dimensions(), top as usize + 1, "top {top}");
                assert_same(
                    to_pairs(&dg),
                    want.clone(),
                    &format!("top {top} Z/{p} {path:?}"),
                );
            }
        }
        // The pick counts the top two dimensions past 255 as below.
        assert!(!top_outnumbers_below(&cx));
    }
}

// ---- P14: general cell complexes ---------------------------------------------------

/// A polygon on vertices 0..m (all at 0): edge j joins v_j and v_(j+1),
/// listed [v_(j+1), v_j] for even j and [v_j, v_(j+1)] for odd j, so that
/// sum_j (-1)^j d(edge j) = 0 for every m; the edges at 1. Then `cells`
/// 2-cells on all m edges, at 2, 3, ...
fn polygon(m: u32, cells: u32) -> Cells {
    let mut list: CellList = Vec::new();
    for _ in 0..m {
        list.push((0, 0.0, vec![]));
    }
    for j in 0..m {
        let (a, b) = (j, (j + 1) % m);
        list.push((1, 1.0, if j % 2 == 0 { vec![b, a] } else { vec![a, b] }));
    }
    for c in 0..cells {
        list.push((2, 2.0 + f64::from(c), (m..2 * m).collect()));
    }
    cells_of(&list)
}

#[test]
fn polygon_cells() {
    for m in [4u32, 5, 6] {
        // One cell: a disk. Two on the same boundary: a sphere.
        for (cells, essential) in [(1, vec![0]), (2, vec![0, 2])] {
            let c = polygon(m, cells);
            for p in [2, 3, 5, 7, 46337, MAX_FIELD] {
                for path in PATHS {
                    let dg = run(&c.cellular(), p, path).unwrap();
                    check_structure(&c.cellular(), &dg).unwrap();
                    assert_eq!(essential_dims(&dg), essential, "m = {m} Z/{p} {path:?}");
                    assert_eq!(dg.birth_death(1), vec![1.0, 2.0], "m = {m} Z/{p} {path:?}");
                }
            }
        }
    }
    // The simplicial count rule refuses a square.
    assert_eq!(
        texts(&polygon(4, 1).simplicial(), 2),
        all("filtered complex: cell 8 of dimension 2 lists 4 facets")
    );
    // A simplicial complex read as a general cell complex: the same diagram.
    let (v, o, f) = closure(&[&[0, 1, 2, 3], &[3, 4, 5]], &|s: &[i32]| s.len() as f64);
    let mut complex = Complex::from_flat(&v, &o, &f).unwrap();
    complex.prepare(false, true).unwrap();
    let arrays = (
        complex.dims(),
        complex.values(),
        complex.offsets(),
        complex.facets(),
    );
    let view = FlatComplex::simplicial(arrays.0, arrays.1, arrays.2, arrays.3).unwrap();
    let cellular = FlatComplex::cellular(arrays.0, arrays.1, arrays.2, arrays.3).unwrap();
    for p in [2, 3] {
        for path in PATHS {
            same_diagram(
                &run(&view, p, path).unwrap(),
                &run(&cellular, p, path).unwrap(),
            )
            .unwrap();
        }
    }
}

#[test]
fn facets_listed_in_decreasing_order() {
    // A bigon: vertices 0 and 1, edges 2 and 3 between them (each listed
    // [1, 0]), and a 2-cell on both edges, listed in either order (boundary
    // e2 - e3 or e3 - e2): a disk. Every reduction sorts a column before
    // reducing it, so the order of the list does not matter; read unsorted,
    // [3, 2] would take edge 2, which killed a component, as its pivot.
    let want: [Tuple; 3] = [
        (0, 0.0, 1.0, 1, Some(2)),
        (0, 0.0, INF, 0, None),
        (1, 1.5, 2.0, 3, Some(4)),
    ];
    for facets in [vec![2, 3], vec![3, 2]] {
        let c = cells_of(&vec![
            (0, 0.0, vec![]),
            (0, 0.0, vec![]),
            (1, 1.0, vec![1, 0]),
            (1, 1.5, vec![1, 0]),
            (2, 2.0, facets.clone()),
        ]);
        for p in [2, 3, 5] {
            for path in PATHS {
                let dg = run(&c.cellular(), p, path).unwrap();
                assert_eq!(tuples(&dg), want, "{facets:?} Z/{p} {path:?}");
            }
        }
    }
}

// ---- P5: zero-length pairs ----------------------------------------------------------

#[test]
fn zero_length_pairs_are_dropped() {
    // Two vertices and the edge between them, at (a, b, e): the pair
    // (vertex 1, edge) is kept exactly when e - b > 0 (vertex 1 is the
    // younger, b its value), whatever a is.
    let nan = f64::NAN;
    let cases: [(f64, f64, f64, bool); 10] = [
        (0.0, 0.0, 0.0, false),
        (0.0, 1.0, 1.0, false),
        (0.0, 1.0, 1.0 + f64::EPSILON, true),
        (-0.0, 0.0, 0.0, false),
        (0.0, -0.0, 0.0, false),
        (0.0, -0.0, 1.0, true),
        (0.0, 1.0, INF, true),
        (-INF, -INF, -INF, false),
        (0.0, INF, INF, false),
        (0.0, nan, 1.0, false),
    ];
    for (a, b, e, kept) in cases {
        let c = Cells::new(&[(0, a, &[]), (0, b, &[]), (1, e, &[0, 1])]);
        for path in PATHS {
            let dg = run(&c.simplicial(), 3, path).unwrap();
            let finite: Vec<&DiagramPair> = dg
                .pairs()
                .iter()
                .filter(|p| p.death_cell.is_some())
                .collect();
            assert_eq!(finite.len(), usize::from(kept), "({a}, {b}, {e}) {path:?}");
            if kept {
                assert_eq!(finite[0].birth.to_bits(), b.to_bits());
                assert_eq!(finite[0].death.to_bits(), e.to_bits());
                assert_eq!((finite[0].birth_cell, finite[0].death_cell), (1, Some(2)));
            }
            // The essential class is vertex 0's, with its value's bits.
            let essential: Vec<&DiagramPair> = dg
                .pairs()
                .iter()
                .filter(|p| p.death_cell.is_none())
                .collect();
            assert_eq!(essential.len(), 1);
            assert_eq!(essential[0].birth.to_bits(), a.to_bits());
            assert_eq!(essential[0].birth_cell, 0);
        }
    }
    // The same rule above dimension 0: a triangle at the value of its last
    // edge closes the edge's cycle with a pair of length zero.
    for (t, kept) in [(1.0, false), (1.5, true)] {
        let c = triangle_with(&[3, 4, 5]);
        let mut values = c.values.clone();
        values[6] = t;
        let view = FlatComplex::simplicial(&c.dims, &values, &c.offsets, &c.facets).unwrap();
        for path in PATHS {
            let dg = run(&view, 2, path).unwrap();
            assert_eq!(dg.dimension(1).len(), usize::from(kept), "t = {t} {path:?}");
            assert!(dg.dimension(2).is_empty());
            assert_eq!(dg.num_dimensions(), 3);
        }
    }
}

// ---- P15: small complexes and the elder rule ---------------------------------------

#[test]
fn small_complexes() {
    // Empty: no pairs, no dimensions, every path.
    let empty = Cells::new(&[]);
    for path in PATHS {
        let dg = run(&empty.simplicial(), 2, path).unwrap();
        assert!(dg.is_empty() && dg.num_dimensions() == 0 && dg.dimensions().count() == 0);
        assert!(dg.dimension(0).is_empty() && dg.birth_death(0).is_empty());
    }
    assert!(!top_outnumbers_below(&empty.simplicial()));
    // One vertex at -0: one essential class born at -0, bit for bit.
    let one = Cells::new(&[(0, -0.0, &[])]);
    for path in PATHS {
        let dg = run(&one.simplicial(), 46337, path).unwrap();
        assert_eq!((dg.len(), dg.num_dimensions()), (1, 1));
        let p = dg.pairs()[0];
        assert_eq!((p.dimension, p.birth_cell, p.death_cell), (0, 0, None));
        assert_eq!(p.birth.to_bits(), (-0.0f64).to_bits());
        assert_eq!(p.death, INF);
    }
    // Vertices only: every one essential, in order.
    let vertices = Cells::new(&[(0, 3.0, &[]), (0, 1.0, &[]), (0, 2.0, &[])]);
    for path in PATHS {
        let dg = run(&vertices.simplicial(), 2, path).unwrap();
        let born: Vec<(u32, f64)> = dg.pairs().iter().map(|p| (p.birth_cell, p.birth)).collect();
        let want: Vec<(u32, f64)> = vec![(0, 3.0), (1, 1.0), (2, 2.0)];
        assert_eq!(born, want);
        assert_eq!(dg.num_dimensions(), 1);
        assert_eq!(dg.birth_death(0), vec![3.0, INF, 1.0, INF, 2.0, INF]);
    }
    // The elder rule. Vertices a = 0 (value 0), b = 1 (value 1), c = 2
    // (value 2), d = 3 (value 0); edges bc at 3, ab at 4, cd at 5. bc kills
    // c's component (c is younger than b); ab kills b's (born at b); cd joins
    // {a, b, c} and {d}: d (cell 3) is younger than a (cell 0) although both
    // are at 0, so d dies, a pair of length 5.
    let elder = Cells::new(&[
        (0, 0.0, &[]),
        (0, 1.0, &[]),
        (0, 2.0, &[]),
        (0, 0.0, &[]),
        (1, 3.0, &[1, 2]),
        (1, 4.0, &[0, 1]),
        (1, 5.0, &[2, 3]),
    ]);
    for path in PATHS {
        let dg = run(&elder.simplicial(), 2, path).unwrap();
        let got: Vec<(u32, f64, f64, u32, Option<u32>)> = dg
            .pairs()
            .iter()
            .map(|p| (p.dimension, p.birth, p.death, p.birth_cell, p.death_cell))
            .collect();
        let want: [(u32, f64, f64, u32, Option<u32>); 4] = [
            (0, 2.0, 3.0, 2, Some(4)),
            (0, 1.0, 4.0, 1, Some(5)),
            (0, 0.0, 5.0, 3, Some(6)),
            (0, 0.0, INF, 0, None),
        ];
        assert_eq!(got, want, "{path:?}");
    }
    // Several components: essential classes by their oldest vertex, which is
    // not the order the components were merged in.
    let parts = Cells::new(&[
        (0, 0.0, &[]),
        (0, 0.0, &[]),
        (0, 0.0, &[]),
        (0, 0.0, &[]),
        (0, 0.0, &[]),
        (1, 1.0, &[3, 4]),
        (1, 1.0, &[1, 4]),
        (1, 2.0, &[0, 2]),
    ]);
    for path in PATHS {
        let dg = run(&parts.simplicial(), 2, path).unwrap();
        let essential: Vec<u32> = dg
            .pairs()
            .iter()
            .filter(|p| p.death_cell.is_none())
            .map(|p| p.birth_cell)
            .collect();
        assert_eq!(essential, vec![0, 1], "{path:?}");
        let finite: Vec<(u32, Option<u32>)> = dg
            .pairs()
            .iter()
            .filter(|p| p.death_cell.is_some())
            .map(|p| (p.birth_cell, p.death_cell))
            .collect();
        let want: Vec<(u32, Option<u32>)> = vec![(4, Some(5)), (3, Some(6)), (2, Some(7))];
        assert_eq!(finite, want, "{path:?}");
    }
}

// ---- P16: the auto pick --------------------------------------------------------------

#[test]
fn auto_pick() {
    with_view(case("rips_points_circle_2d"), |cx| {
        assert!(top_outnumbers_below(cx))
    });
    with_view(case("alpha_3d"), |cx| assert!(!top_outnumbers_below(cx)));
    with_view(case("vertices_only"), |cx| {
        assert!(!top_outnumbers_below(cx))
    });
    // Counts (2, 1): no. (3, 3): no, the comparison is strict, as the C++'s.
    // (6, 15, 20): yes. (4, 6, 4, 1): no.
    let edge = Cells::new(&[(0, 0.0, &[]), (0, 0.0, &[]), (1, 1.0, &[0, 1])]);
    assert!(!top_outnumbers_below(&edge.simplicial()));
    let hollow = Cells::new(&[
        (0, 0.0, &[]),
        (0, 0.0, &[]),
        (0, 0.0, &[]),
        (1, 1.0, &[0, 1]),
        (1, 1.0, &[0, 2]),
        (1, 1.0, &[1, 2]),
    ]);
    assert!(!top_outnumbers_below(&hollow.simplicial()));
    let (v, o, f) = closure(&[&[0, 1, 2, 3, 4, 5]], &|s: &[i32]| s.len() as f64);
    let (v2, o2, f2) = {
        // The 2-skeleton of the 5-simplex.
        let n = o.len() - 1;
        let (mut vv, mut oo, mut ff) = (Vec::new(), vec![0u32], Vec::new());
        for i in 0..n {
            let s = &v[o[i] as usize..o[i + 1] as usize];
            if s.len() <= 3 {
                vv.extend_from_slice(s);
                oo.push(vv.len() as u32);
                ff.push(f[i]);
            }
        }
        (vv, oo, ff)
    };
    let mut skeleton = Complex::from_flat(&v2, &o2, &f2).unwrap();
    assert_eq!(skeleton.counts(), vec![6, 15, 20]);
    assert!(top_outnumbers_below(
        &FlatComplex::from_complex(&mut skeleton).unwrap()
    ));
    let (v, o, f) = closure(&[&[0, 1, 2, 3]], &|s: &[i32]| s.len() as f64);
    let mut tet = Complex::from_flat(&v, &o, &f).unwrap();
    assert!(!top_outnumbers_below(
        &FlatComplex::from_complex(&mut tet).unwrap()
    ));
}

// ---- P18: determinism ------------------------------------------------------------------

#[test]
fn deterministic() {
    for name in [
        "alpha_3d",
        "rips_points_circle_2d",
        "cubical_4d_parity",
        "ties_signed_zeros",
    ] {
        with_view(case(name), |cx| {
            for path in PATHS {
                for p in [2, 3] {
                    let a = run(cx, p, path).unwrap();
                    let b = run(cx, p, path).unwrap();
                    same_diagram(&a, &b).unwrap_or_else(|e| panic!("{name} {path:?}: {e}"));
                }
            }
        });
    }
    // Two views of copies of the same arrays.
    let c = triangle_with(&[3, 4, 5]);
    let copy = Cells {
        dims: c.dims.clone(),
        values: c.values.clone(),
        offsets: c.offsets.clone(),
        facets: c.facets.clone(),
    };
    for path in PATHS {
        same_diagram(
            &run(&c.simplicial(), 5, path).unwrap(),
            &run(&copy.simplicial(), 5, path).unwrap(),
        )
        .unwrap();
    }
}

// ---- P20: building views -----------------------------------------------------------------

#[test]
fn view_construction() {
    let invalid = |r: Result<FlatComplex<'_>, Error>| match r {
        Err(Error::InvalidInput(m)) => m,
        other => panic!("expected InvalidInput, got {:?}", other.map(|_| ())),
    };
    let dims = [0u8, 0, 1];
    let values = [0.0, 0.0, 1.0];
    assert_eq!(
        invalid(FlatComplex::simplicial(
            &dims,
            &values[..2],
            &[0, 0, 0, 2],
            &[0, 1]
        )),
        "flat complex: 3 dimensions for 2 values"
    );
    assert_eq!(
        invalid(FlatComplex::simplicial(&dims, &values, &[0, 0, 2], &[0, 1])),
        "flat complex: offsets must have length n + 1 = 4, got 3"
    );
    assert_eq!(
        invalid(FlatComplex::cellular(
            &dims,
            &values,
            &[0, 1, 0, 2],
            &[0, 1]
        )),
        "flat complex: offsets must be non-decreasing; offsets[2] = 0 < offsets[1] = 1"
    );
    assert_eq!(
        invalid(FlatComplex::simplicial(
            &dims,
            &values,
            &[0, 0, 0, 3],
            &[0, 1]
        )),
        "flat complex: offsets[3] = 3 is past the end of facets (2 entries)"
    );
    assert!(FlatComplex::simplicial(&dims, &values, &[5, 5, 5, 7], &[9, 9, 9, 9, 9, 0, 1]).is_ok());

    let cube = |shape: &[usize], cells: &CubicalCells| match CubicalView::new(shape, cells) {
        Err(Error::InvalidInput(m)) => m,
        other => panic!("expected InvalidInput, got {:?}", other.map(|_| ())),
    };
    let good = cubical_cells(&[2], &[1.0, 0.0]).unwrap();
    assert!(CubicalView::new(&[2], &good).is_ok());
    assert_eq!(
        cube(&[], &good),
        "cubical view: the grid needs at least one axis"
    );
    assert_eq!(cube(&[2, 0], &good), "cubical view: extent 1 is 0");
    assert_eq!(
        cube(&[3], &good),
        "cubical view: 5 cells, 5 dimensions and 5 values for a grid of 7 cells"
    );
    let mut far = good.clone();
    far.cells[1] = 9;
    assert_eq!(
        cube(&[2], &far),
        "cubical view: cell 1 is at position 9, past the grid's 5 cells"
    );
    let mut twice = good.clone();
    twice.cells[1] = twice.cells[0];
    assert_eq!(
        cube(&[2], &twice),
        format!(
            "cubical view: cells 0 and 1 are both at position {}",
            good.cells[0]
        )
    );
    let mut dim = good.clone();
    let k = dim.dims.iter().position(|&d| d == 1).unwrap();
    dim.dims[k] = 0;
    assert_eq!(
        cube(&[2], &dim),
        format!(
            "cubical view: cell {k} at position {} has dimension 0, but its position spans 1 axes",
            good.cells[k]
        )
    );
}

// ---- P21: prefixes ----------------------------------------------------------------------

#[test]
fn prefixes() {
    for name in ["alpha_3d", "rips_points_3d", "ties_signed_zeros"] {
        let Input::Simplicial {
            vertices,
            offsets,
            filtrations,
        } = &case(name).input
        else {
            panic!("{name} is simplicial")
        };
        let mut complex = Complex::from_flat(vertices, offsets, filtrations).unwrap();
        let view = FlatComplex::from_complex(&mut complex).unwrap();
        let n = view.num_cells();
        assert_eq!(view.prefix(n + 5).num_cells(), n);
        // Cut at every distinct value: the simplices at or below it.
        let mut cuts: Vec<f64> = filtrations.clone();
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        for t in cuts.iter().step_by(cuts.len().div_ceil(6).max(1)) {
            let count = (0..n).filter(|&k| view.value(k) <= *t).count() as u32;
            let prefix = view.prefix(count);
            let (mut sv, mut so, mut sf) = (Vec::new(), vec![0u32], Vec::new());
            for (i, &value) in filtrations.iter().enumerate() {
                if value <= *t {
                    sv.extend_from_slice(&vertices[offsets[i] as usize..offsets[i + 1] as usize]);
                    so.push(sv.len() as u32);
                    sf.push(value);
                }
            }
            let mut sub = Complex::from_flat(&sv, &so, &sf).unwrap();
            let sub = FlatComplex::from_complex(&mut sub).unwrap();
            for path in PATHS {
                same_diagram(
                    &run(&prefix, 3, path).unwrap(),
                    &run(&sub, 3, path).unwrap(),
                )
                .unwrap_or_else(|e| panic!("{name} at {t} {path:?}: {e}"));
            }
        }
    }
}

// ---- P2, P3, P7: random complexes against each other and the brute force ---------------

/// A random closed, monotone simplicial complex as `Complex::from_flat`
/// takes it: up to 8 vertices with arbitrary ids, simplices up to dimension
/// 3, values from a small set (ties, zero-length pairs) or continuous, now
/// and then a top simplex at +inf, simplices and vertex lists shuffled.
fn random_simplicial_input(rng: &mut Rng) -> (Vec<i32>, Vec<u32>, Vec<f64>) {
    let nv = rng.range(1, 8);
    let top = rng.range(0, 3);
    let ids: Vec<i32> = (0..nv as i32).map(|i| 3 * i - 7).collect();
    let mut faces: Vec<Vec<usize>> = (0..nv).map(|v| vec![v]).collect();
    for _ in 0..rng.range(1, 12) {
        let size = rng.range(1, (top + 1).min(nv));
        let mut s: Vec<usize> = Vec::new();
        while s.len() < size {
            let v = rng.range(0, nv - 1);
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
    faces.sort_by(|a, b| a.len().cmp(&b.len()).then(a.cmp(b)));
    faces.dedup();
    let style = rng.below(3);
    let mut values: Vec<f64> = Vec::with_capacity(faces.len());
    for (i, f) in faces.iter().enumerate() {
        let mut v = match style {
            0 => rng.below(2) as f64,
            1 => rng.below(5) as f64 * 0.5,
            _ => rng.f64(),
        };
        if f.len() > 1 {
            for drop in 0..f.len() {
                let facet: Vec<usize> = f
                    .iter()
                    .enumerate()
                    .filter(|&(j, _)| j != drop)
                    .map(|(_, &x)| x)
                    .collect();
                let j = faces[..i].iter().position(|g| *g == facet).expect("closed");
                v = v.max(values[j]);
            }
            if f.len() == top + 1 && rng.below(25) == 0 {
                v = INF;
            }
        }
        values.push(v);
    }
    // Shuffle the simplices and each one's vertex list.
    let mut order: Vec<usize> = (0..faces.len()).collect();
    for i in (1..order.len()).rev() {
        order.swap(i, rng.range(0, i));
    }
    let (mut vertices, mut offsets, mut out) = (Vec::new(), vec![0u32], Vec::new());
    for &i in &order {
        let mut s: Vec<i32> = faces[i].iter().map(|&v| ids[v]).collect();
        for a in (1..s.len()).rev() {
            s.swap(a, rng.range(0, a));
        }
        vertices.extend_from_slice(&s);
        offsets.push(vertices.len() as u32);
        out.push(values[i]);
    }
    (vertices, offsets, out)
}

/// The cells of a view with the boundary signs (-1)^j, for the brute force.
fn brute_cells(cx: &dyn FilteredCells) -> Vec<Cell> {
    let mut buf = Vec::new();
    (0..cx.num_cells())
        .map(|k| {
            let d = cx.dimension(k);
            let boundary = if d == 0 {
                Vec::new()
            } else {
                cx.facets(k, &mut buf)
                    .iter()
                    .enumerate()
                    .map(|(j, &f)| (f as usize, if j % 2 == 0 { 1 } else { -1 }))
                    .collect()
            };
            Cell {
                dim: d,
                value: cx.value(k),
                boundary,
            }
        })
        .collect()
}

fn to_pairs(dg: &Diagram) -> Vec<Pair> {
    dg.to_pairs()
}

#[test]
fn random_simplicial() {
    let mut rng = Rng(0x7157_2026_1011);
    for case in 0..400 {
        let (v, o, f) = random_simplicial_input(&mut rng);
        let mut complex = Complex::from_flat(&v, &o, &f)
            .unwrap_or_else(|e| panic!("case {case}: the generator made an invalid complex: {e}"));
        let view = FlatComplex::from_complex(&mut complex).unwrap();
        let top = (0..view.num_cells())
            .map(|k| view.dimension(k))
            .max()
            .unwrap();
        let cells = brute_cells(&view);
        let mut reference: Option<Diagram> = None;
        for p in [2, 3, 5, 7, 46337, 65537, 1_000_000_007, MAX_FIELD] {
            let h = run(&view, p, Path::Homology).unwrap();
            check_structure(&view, &h).unwrap_or_else(|e| panic!("case {case} Z/{p}: {e}"));
            for path in [Path::Cohomology, Path::Auto] {
                same_diagram(&h, &run(&view, p, path).unwrap())
                    .unwrap_or_else(|e| panic!("case {case} Z/{p} {path:?}: {e}"));
            }
            if p <= 7 || p == MAX_FIELD {
                let want = reduce_cells(&cells, i64::from(p), top);
                assert_same(
                    to_pairs(&h),
                    want,
                    &format!("case {case} Z/{p} brute force"),
                );
            }
            // Small random complexes have no 46337-torsion or above: every
            // large field pairs alike.
            if p == 46337 {
                reference = Some(h);
            } else if p > 46337 {
                same_diagram(reference.as_ref().unwrap(), &h)
                    .unwrap_or_else(|e| panic!("case {case} Z/{p} against Z/46337: {e}"));
            }
        }
    }
}

/// The cells of a cubical grid in bitmap order with their boundary built
/// from the doubled coordinates (faces at c[a] - 1 and c[a] + 1 along each
/// odd axis, signs alternating over the odd axes), independently of
/// `CubicalView`, valued as `cells` values them. `extents` in the Rust
/// core's order (axis 0 fastest).
fn brute_cubical(extents: &[usize], cells: &CubicalCells) -> Vec<Cell> {
    let sizes: Vec<usize> = extents.iter().map(|&s| 2 * s + 1).collect();
    let total: usize = sizes.iter().product();
    let mut value = vec![0.0; total];
    for (k, &c) in cells.cells.iter().enumerate() {
        value[c as usize] = cells.values[k];
    }
    let lin = |c: &[usize]| c.iter().zip(&sizes).rev().fold(0, |i, (&x, &s)| i * s + x);
    let mut out = Vec::with_capacity(total);
    let mut c = vec![0usize; extents.len()];
    for (i, &v) in value.iter().enumerate() {
        let mut rest = i;
        for (a, x) in c.iter_mut().enumerate() {
            *x = rest % sizes[a];
            rest /= sizes[a];
        }
        let mut boundary = Vec::new();
        let mut sign = 1i64;
        for a in 0..extents.len() {
            if c[a] % 2 == 1 {
                let mut f = c.clone();
                f[a] -= 1;
                boundary.push((lin(&f), sign));
                f[a] += 2;
                boundary.push((lin(&f), -sign));
                sign = -sign;
            }
        }
        out.push(Cell {
            dim: c.iter().filter(|&&x| x % 2 == 1).count() as u32,
            value: v,
            boundary,
        });
    }
    out
}

#[test]
fn random_cubical() {
    let mut rng = Rng(0xC0BE_2026_1011);
    for case in 0..150 {
        let axes = rng.range(1, 4);
        let extents: Vec<usize> = (0..axes)
            .map(|_| rng.range(1, if axes >= 4 { 2 } else { 3 }))
            .collect();
        let pixels: usize = extents.iter().product();
        let levels = rng.range(2, 6) as u64;
        let data: Vec<f64> = (0..pixels).map(|_| rng.below(levels) as f64).collect();
        let cells = cubical_cells(&extents, &data).unwrap();
        let view = CubicalView::new(&extents, &cells).unwrap();
        let brute = brute_cubical(&extents, &cells);
        for p in [2, 3, 46337, MAX_FIELD] {
            let h = run(&view, p, Path::Homology).unwrap();
            check_structure(&view, &h)
                .unwrap_or_else(|e| panic!("case {case} {extents:?} Z/{p}: {e}"));
            for path in [Path::Cohomology, Path::Auto] {
                same_diagram(&h, &run(&view, p, path).unwrap())
                    .unwrap_or_else(|e| panic!("case {case} {extents:?} Z/{p} {path:?}: {e}"));
            }
            if p != 46337 {
                let want = reduce_cells(&brute, i64::from(p), axes as u32);
                assert_same(
                    to_pairs(&h),
                    want,
                    &format!("case {case} {extents:?} Z/{p}"),
                );
            }
        }
    }
}
