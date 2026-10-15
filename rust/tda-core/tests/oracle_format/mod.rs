//! Reader of the geometric builders' API oracles (format 2 of
//! `test/fixtures/geometric_rust/common.mjs`): what the C++ builders returned
//! through the public API, recorded from the WebAssembly module, for the
//! Rust ports to reproduce bit for bit.

use std::collections::HashMap;
use std::fs;
use std::path::PathBuf;

const FORMAT: &str = "tda-wasm geometric oracle, format 2";

/// One recorded call.
pub struct Case {
    /// Its name.
    pub name: String,
    /// The API function.
    pub api: String,
    /// The ambient dimension.
    pub d: i32,
    /// The points.
    pub points: Vec<f64>,
    /// The engine's arguments, `None` when the TypeScript refused the call.
    pub args: Option<Vec<f64>>,
    /// `(class, message)` of a refusal.
    pub error: Option<(String, String)>,
    /// The result's lines by key (`out.vertices`, ...), values unparsed.
    pub out: HashMap<String, String>,
}

impl Case {
    /// The numbers of an output line; panics when it is missing.
    pub fn numbers(&self, key: &str) -> Vec<f64> {
        let v = self
            .out
            .get(key)
            .unwrap_or_else(|| panic!("{}: no line {key}", self.name));
        parse_numbers(v)
    }

    /// Whether the result has a line `key`.
    pub fn has(&self, key: &str) -> bool {
        self.out.contains_key(key)
    }
}

/// A fixture decimal: the shortest round-trip decimal, `inf`, `-inf`, `-0`.
pub fn parse_number(s: &str) -> f64 {
    match s {
        "inf" => f64::INFINITY,
        "-inf" => f64::NEG_INFINITY,
        _ => s.parse().unwrap_or_else(|_| panic!("not a number: {s}")),
    }
}

/// A line of fixture decimals.
pub fn parse_numbers(s: &str) -> Vec<f64> {
    s.split_whitespace().map(parse_number).collect()
}

/// The file `test/fixtures/<dir>/<file>` of the checkout.
pub fn fixture_path(dir: &str, file: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("..")
        .join("..")
        .join("test")
        .join("fixtures")
        .join(dir)
        .join(file)
}

/// The cases of a fixture file.
pub fn load(dir: &str, file: &str) -> Vec<Case> {
    let path = fixture_path(dir, file);
    let text = fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut lines = text.lines();
    assert_eq!(lines.next(), Some(FORMAT), "{}", path.display());
    let mut cases = Vec::new();
    let mut c: Option<Case> = None;
    for raw in lines {
        if raw.is_empty() || raw.starts_with('#') {
            continue;
        }
        let (key, rest) = raw.split_once(' ').unwrap_or((raw, ""));
        if key == "case" {
            assert!(c.is_none(), "case {rest} inside another");
            c = Some(Case {
                name: rest.to_owned(),
                api: String::new(),
                d: 0,
                points: Vec::new(),
                args: None,
                error: None,
                out: HashMap::new(),
            });
            continue;
        }
        let case = c.as_mut().expect("a line outside a case");
        match key {
            "api" => case.api = rest.to_owned(),
            "options" => {}
            "d" => case.d = rest.parse().unwrap(),
            "points" => case.points = parse_numbers(rest),
            "args" => case.args = (rest != "-").then(|| parse_numbers(rest)),
            "error" => {
                let (class, message) = rest.split_once(' ').unwrap();
                case.error = Some((class.to_owned(), message.to_owned()));
            }
            "end" => cases.push(c.take().unwrap()),
            _ => {
                assert!(key.starts_with("out"), "{}: unknown line {key}", case.name);
                case.out.insert(key.to_owned(), rest.to_owned());
            }
        }
    }
    assert!(c.is_none(), "the last case has no end");
    cases
}

/// The bits of every value, for comparisons that tell -0 from 0.
pub fn bits(v: &[f64]) -> Vec<u64> {
    v.iter().map(|x| x.to_bits()).collect()
}
