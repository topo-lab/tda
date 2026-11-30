//! The barcodes along lines that the npm and Python packages must return,
//! computed here with this crate's `Line::from_angle` and `Line::new`, and
//! kept in `test/fixtures/two_parameter_lines/lines.json`:
//! `test/two_parameter_lines.test.mjs` gives the same lines to the npm
//! package's `fiberedBarcode` (as `{ point, angle }` and `{ point, direction }`)
//! and to its augmented arrangement, and `python/tests/test_oracle.py` to the
//! Python package's, and both compare the barcodes and the lines they return
//! with the file, bit for bit.
//!
//! This test writes the file's text again and fails when it differs from the
//! file; `TDA_UPDATE_FIXTURES=1 cargo test -p topolab-tda --test
//! two_parameter_lines` writes it.

use std::fmt::Write as _;
use std::path::PathBuf;

use topolab_tda::two_parameter::{
    degree_rips_presentation_points, function_rips_presentation_points, Line, Presentation,
};

const FORMAT: &str = "tda-wasm two-parameter lines, format 1";

/// A double as the 16 hexadecimal digits of its bits.
fn hex(v: f64) -> String {
    format!("\"{:016x}\"", v.to_bits())
}

fn list<T>(items: impl IntoIterator<Item = T>, f: impl Fn(T) -> String) -> String {
    let items: Vec<String> = items.into_iter().map(f).collect();
    format!("[{}]", items.join(", "))
}

/// Uniform doubles in [0, 1) from a 64-bit linear congruential generator.
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// How a line is given to the packages.
enum Given {
    Angle(f64),
    Direction([f64; 2]),
}

fn lines() -> Vec<([f64; 2], Given)> {
    let mut rng = Lcg(2026_11_30);
    let mut point = || [2.0 * rng.next() - 1.0, 2.0 * rng.next() - 1.0];
    let angles = [
        0.0,
        1e-9,
        0.5,
        1.0,
        7.3,
        10.0,
        15.0,
        22.5,
        30.0,
        33.3,
        44.9,
        45.0,
        45.1,
        60.0,
        67.5,
        75.0,
        80.0,
        89.0,
        89.99,
        89.999_999_999,
        90.0,
    ];
    let directions = [
        [1.0, 0.0],
        [0.0, 1.0],
        [1.0, 1.0],
        [2.0, 2.0],
        [3.0, 0.5],
        [1.0, 2.0],
        [0.1, 0.7],
        [1e-300, 1.0],
        [1e300, 3e299],
        [0.7, 1e-12],
        [0.866_025_403_784_438_6, 0.5],
    ];
    let mut out: Vec<([f64; 2], Given)> = Vec::new();
    for &a in &angles {
        out.push((point(), Given::Angle(a)));
    }
    for &d in &directions {
        out.push((point(), Given::Direction(d)));
    }
    // Through the origin, where the grades of the first module start.
    out.push(([0.0, 0.0], Given::Angle(30.0)));
    out.push(([0.0, 0.0], Given::Direction([1.0, 3.0])));
    out
}

fn presentations() -> Vec<(&'static str, Presentation)> {
    let mut rng = Lcg(7);
    let cloud: Vec<f64> = (0..32).map(|_| rng.next()).collect();
    let values: Vec<f64> = (0..16).map(|_| (rng.next() * 4.0).floor() / 2.0).collect();
    let small: Vec<f64> = (0..20).map(|_| rng.next()).collect();
    let inf = f64::INFINITY;
    vec![
        (
            "function-Rips, 16 points, degree 0",
            function_rips_presentation_points(&cloud, 2, &values, inf, 0).unwrap(),
        ),
        (
            "function-Rips, 16 points, degree 1",
            function_rips_presentation_points(&cloud, 2, &values, inf, 1).unwrap(),
        ),
        (
            "degree-Rips, 10 points, degree 0",
            degree_rips_presentation_points(&small, 2, inf, 0).unwrap(),
        ),
    ]
}

fn fixture() -> String {
    let lines = lines();
    let built: Vec<Line> = lines
        .iter()
        .map(|(point, given)| match given {
            Given::Angle(a) => Line::from_angle(*point, *a).unwrap(),
            Given::Direction(d) => Line::new(*point, *d).unwrap(),
        })
        .collect();
    let mut s = String::new();
    writeln!(s, "{{\n  \"format\": \"{FORMAT}\",").unwrap();
    writeln!(
        s,
        "  \"generator\": \"rust/tda-core/tests/two_parameter_lines.rs\","
    )
    .unwrap();
    writeln!(s, "  \"lines\": [").unwrap();
    for (i, (point, given)) in lines.iter().enumerate() {
        let given = match given {
            Given::Angle(a) => format!("\"angle\": {}", hex(*a)),
            Given::Direction(d) => format!("\"direction\": {}", list(d.iter(), |v| hex(*v))),
        };
        let comma = if i + 1 < lines.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"point\": {}, {given}}}{comma}",
            list(point.iter(), |v| hex(*v))
        )
        .unwrap();
    }
    writeln!(s, "  ],").unwrap();
    writeln!(
        s,
        "  \"built\": {},",
        list(&built, |l| list(
            l.point().iter().chain(&l.direction()),
            |v| hex(*v)
        ))
    )
    .unwrap();
    writeln!(s, "  \"presentations\": [").unwrap();
    let presentations = presentations();
    for (k, (name, p)) in presentations.iter().enumerate() {
        let grid = |g: &[(u32, u32)]| list(g.iter().flat_map(|c| [c.0, c.1]), |v| v.to_string());
        writeln!(s, "    {{").unwrap();
        writeln!(s, "      \"name\": \"{name}\",").unwrap();
        writeln!(s, "      \"xs\": {},", list(p.xs(), |v| hex(*v))).unwrap();
        writeln!(s, "      \"ys\": {},", list(p.ys(), |v| hex(*v))).unwrap();
        writeln!(s, "      \"generators\": {},", grid(p.generator_grid())).unwrap();
        writeln!(s, "      \"relations\": {},", grid(p.relation_grid())).unwrap();
        writeln!(
            s,
            "      \"offsets\": {},",
            list(p.offsets(), |v| v.to_string())
        )
        .unwrap();
        writeln!(s, "      \"rows\": {},", list(p.rows(), |v| v.to_string())).unwrap();
        writeln!(s, "      \"barcodes\": [").unwrap();
        for (i, line) in built.iter().enumerate() {
            let bars = p.slice(line);
            let comma = if i + 1 < built.len() { "," } else { "" };
            writeln!(
                s,
                "        {}{comma}",
                list(bars.iter().flatten(), |v| hex(*v))
            )
            .unwrap();
        }
        writeln!(s, "      ]").unwrap();
        let comma = if k + 1 < presentations.len() { "," } else { "" };
        writeln!(s, "    }}{comma}").unwrap();
    }
    writeln!(s, "  ]\n}}").unwrap();
    s
}

#[test]
fn the_fixture_of_the_packages_is_this_crates_lines_and_barcodes() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../test/fixtures/two_parameter_lines/lines.json");
    let text = fixture();
    if std::env::var_os("TDA_UPDATE_FIXTURES").is_some() {
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(&path, &text).unwrap();
    }
    let on_disk = std::fs::read_to_string(&path).unwrap_or_default();
    assert!(
        on_disk == text,
        "{} is not this crate's output; write it with TDA_UPDATE_FIXTURES=1 cargo test -p \
         topolab-tda --test two_parameter_lines",
        path.display()
    );
}

#[test]
fn the_lines_cover_generic_angles_and_unnormalised_directions() {
    // Most lines must be neither axis-parallel nor at 45 degrees, where
    // every way of computing the direction gives the same bits.
    let generic = lines()
        .iter()
        .filter(|(point, given)| {
            let d = match given {
                Given::Angle(a) => Line::from_angle(*point, *a).unwrap().direction(),
                Given::Direction(d) => Line::new(*point, *d).unwrap().direction(),
            };
            d[0] != 0.0 && d[1] != 0.0 && d[0] != d[1]
        })
        .count();
    assert!(generic >= 20, "{generic}");
    // And the presentations must have bars along the lines.
    let built: Vec<Line> = lines()
        .iter()
        .map(|(point, given)| match given {
            Given::Angle(a) => Line::from_angle(*point, *a).unwrap(),
            Given::Direction(d) => Line::new(*point, *d).unwrap(),
        })
        .collect();
    for (name, p) in presentations() {
        let bars: usize = built.iter().map(|l| p.slice(l).len()).sum();
        assert!(bars >= built.len(), "{name}: {bars} bars");
    }
}
