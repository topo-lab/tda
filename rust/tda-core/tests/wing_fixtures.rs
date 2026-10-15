//! The Rust wing builder (`tda_core::wing`) against what the C++ builder
//! returned through the public API, bit for bit: the oracle
//! `test/fixtures/wing_rust/cases.txt` (format 2 of
//! `test/fixtures/geometric_rust/common.mjs`), recorded from the shipped
//! WebAssembly module, whose `sin` and `cos` are musl's. Run natively, this
//! also shows that the `libm` crate gives the module's bits on this platform.
//! The TypeScript checks' refusals (`args -`) are not the engine's and are
//! skipped; `test/wing_oracle.test.mjs` replays every case through the API.

use std::collections::HashMap;
use std::fs;
use std::path::PathBuf;

use tda_core::complex::Complex;
use tda_core::wing;
use tda_core::Error;

const FORMAT: &str = "tda-wasm geometric oracle, format 2";

struct Case {
    name: String,
    api: String,
    options: String,
    points: Vec<f64>,
    args: Option<Vec<f64>>,
    out: Vec<(String, String)>,
}

fn number(s: &str) -> f64 {
    // `inf`, `-inf` and `-0` are Rust's own spellings too.
    s.parse()
        .unwrap_or_else(|_| panic!("not a number in the oracle: {s}"))
}

fn numbers(s: &str) -> Vec<f64> {
    s.split_whitespace().map(number).collect()
}

fn load() -> Vec<Case> {
    let path =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../test/fixtures/wing_rust/cases.txt");
    let text = fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut lines = text.lines();
    assert_eq!(lines.next(), Some(FORMAT));
    let mut cases = Vec::new();
    let mut cur: Option<Case> = None;
    for line in lines {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let (key, rest) = line.split_once(' ').unwrap_or((line, ""));
        match key {
            "case" => {
                cur = Some(Case {
                    name: rest.into(),
                    api: String::new(),
                    options: String::new(),
                    points: Vec::new(),
                    args: None,
                    out: Vec::new(),
                })
            }
            "end" => cases.push(cur.take().expect("end without case")),
            _ => {
                let c = cur.as_mut().expect("line outside a case");
                match key {
                    "api" => c.api = rest.into(),
                    "options" => c.options = rest.into(),
                    "d" => {}
                    "points" => c.points = numbers(rest),
                    "args" => c.args = (rest != "-").then(|| numbers(rest)),
                    _ => c.out.push((key.into(), rest.into())),
                }
            }
        }
    }
    assert!(cur.is_none());
    cases
}

/// The `normals` array of the options JSON (numbers only), if any.
fn json_normals(options: &str) -> Vec<f64> {
    let Some(at) = options.find("\"normals\":[") else {
        return Vec::new();
    };
    let rest = &options[at + "\"normals\":[".len()..];
    let end = rest.find(']').expect("unterminated normals");
    rest[..end].split(',').map(number).collect()
}

fn bits(v: &[f64]) -> Vec<u64> {
    v.iter().map(|x| x.to_bits()).collect()
}

fn same(case: &str, what: &str, got: &[f64], want: &[f64]) {
    assert_eq!(bits(got), bits(want), "{case}: {what}");
}

fn expect_error(case: &Case, e: &Error) {
    let Error::InvalidInput(m) = e else {
        panic!("{}: unexpected {e:?}", case.name)
    };
    let (key, rest) = (&case.out[0].0, &case.out[0].1);
    assert_eq!(
        key, "error",
        "{}: refused ({m}) but the C++ was not",
        case.name
    );
    assert_eq!(rest, &format!("RangeError {m}"), "{}", case.name);
}

fn compare_complex(case: &Case, mut c: Complex, out: &HashMap<&str, &str>, prefix: &str) {
    c.prepare(true, false).unwrap();
    let vertices: Vec<f64> = c.vertices().iter().map(|&v| f64::from(v)).collect();
    let offsets: Vec<f64> = c.offsets().iter().map(|&v| f64::from(v)).collect();
    let get = |k: &str| {
        numbers(
            out.get(format!("{prefix}.{k}").as_str())
                .copied()
                .unwrap_or(""),
        )
    };
    same(&case.name, "vertices", &vertices, &get("vertices"));
    same(&case.name, "offsets", &offsets, &get("offsets"));
    same(&case.name, "filtrations", c.values(), &get("filtrations"));
}

#[test]
fn the_wing_builder_reproduces_the_cpp_one() {
    let cases = load();
    assert!(cases.len() >= 180, "{} cases", cases.len());
    const SOURCES: [&str; 4] = ["supplied", "osculating", "tangent", "isolated"];
    let (mut checked, mut refusals, mut simplices, mut wings) = (0, 0, 0usize, 0usize);
    for case in &cases {
        let Some(args) = &case.args else { continue };
        let (q, theta, k, max_dim, max_eps) = (args[0], args[1], args[2], args[3], args[4]);
        let normals = if k > 0.0 {
            vec![k]
        } else {
            json_normals(&case.options)
        };
        let out: HashMap<&str, &str> = case
            .out
            .iter()
            .map(|(k, v)| (k.as_str(), v.as_str()))
            .collect();
        checked += 1;
        match case.api.as_str() {
            "wings" => match wing::geometry(&case.points, q, theta, &normals) {
                Err(e) => {
                    expect_error(case, &e);
                    refusals += 1;
                }
                Ok(g) => {
                    assert_ne!(case.out[0].0, "error", "{}: the C++ refused", case.name);
                    let n = g.len() / wing::GEOMETRY_STRIDE;
                    assert_eq!(out["out"], format!("[]{n}"), "{}", case.name);
                    for (i, r) in g.chunks_exact(wing::GEOMETRY_STRIDE).enumerate() {
                        let f = |k: &str| numbers(out[format!("out.{i}.{k}").as_str()]);
                        same(&case.name, "point", &r[0..2], &f("point"));
                        same(&case.name, "normal", &r[2..4], &f("normal"));
                        assert_eq!(
                            out[format!("out.{i}.normalSource").as_str()],
                            format!("=\"{}\"", SOURCES[r[4] as usize]),
                            "{}",
                            case.name
                        );
                        same(
                            &case.name,
                            "curvatureRadius",
                            &r[5..6],
                            &f("curvatureRadius"),
                        );
                        same(
                            &case.name,
                            "neighborhoodScale",
                            &r[6..7],
                            &f("neighborhoodScale"),
                        );
                        for v in 0..6 {
                            same(
                                &case.name,
                                "outline",
                                &r[7 + 2 * v..9 + 2 * v],
                                &f(&format!("outline.{v}")),
                            );
                        }
                        wings += 1;
                    }
                }
            },
            "wingComplex" | "wingPersistence" => {
                match wing::complex(&case.points, q, theta, &normals, max_dim as i32, max_eps) {
                    Err(e) => {
                        expect_error(case, &e);
                        refusals += 1;
                    }
                    Ok(c) => {
                        assert_ne!(case.out[0].0, "error", "{}: the C++ refused", case.name);
                        simplices += c.len();
                        if case.api == "wingComplex" {
                            compare_complex(case, c, &out, "out");
                        } else if out.contains_key("out.complex.vertices") {
                            compare_complex(case, c, &out, "out.complex");
                        }
                    }
                }
            }
            other => panic!("{}: unknown api {other}", case.name),
        }
    }
    eprintln!("{checked} cases: {wings} wings, {simplices} simplices, {refusals} refusals");
    assert!(checked >= 170 && refusals >= 10);
}
