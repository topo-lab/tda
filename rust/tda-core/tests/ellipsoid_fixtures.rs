//! The Rust ellipsoid builders (`tda_core::ellipsoid`) against what the C++
//! builders returned through the public API, recorded from the WebAssembly
//! module before the port (`test/fixtures/ellipsoid_rust/rips.txt`, see
//! `record.mjs` there): every fitted centre, frame and semi-axis, the
//! Rips-type complex in the documented order with every value, bit for bit,
//! and every refusal with its kind and message. The module's `hypot` is
//! musl's; run natively, this also shows that the `libm` crate gives the
//! module's bits on this platform. The persistence entry point's cases are
//! checked through the complex it returned with `complex: true`. The
//! ellipsoidal Čech complex has its own file, `cech.txt`.

mod oracle_format;

use oracle_format::{bits, load, Case};
use tda_core::complex::Complex;
use tda_core::ellipsoid::{self, Error};

fn assert_same(got: &[f64], want: &[f64], what: &str) {
    assert_eq!(got.len(), want.len(), "{what}: length");
    if let Some(i) = (0..got.len()).find(|&i| got[i].to_bits() != want[i].to_bits()) {
        panic!("{what}: entry {i} is {:e}, recorded {:e}", got[i], want[i]);
    }
}

fn assert_complex(mut c: Complex, case: &Case, prefix: &str) {
    let key = |k: &str| format!("{prefix}.{k}");
    c.prepare(true, false).expect("prepare");
    let vertices: Vec<f64> = c.vertices().iter().map(|&v| f64::from(v)).collect();
    let offsets: Vec<f64> = c.offsets().iter().map(|&o| f64::from(o)).collect();
    assert_eq!(
        vertices,
        case.numbers(&key("vertices")),
        "{}: vertices",
        case.name
    );
    assert_eq!(
        offsets,
        case.numbers(&key("offsets")),
        "{}: offsets",
        case.name
    );
    assert_eq!(
        bits(c.values()),
        bits(&case.numbers(&key("filtrations"))),
        "{}: filtrations",
        case.name
    );
}

fn assert_refusal(e: &Error, case: &Case) {
    let (class, message) = case
        .error
        .as_ref()
        .unwrap_or_else(|| panic!("{}: unexpected refusal {e}", case.name));
    let kind = match e {
        Error::Allocation(a) => panic!("unexpected allocation failure: {a:?}"),
        Error::Invalid(_) => "RangeError",
        Error::Failed(_) | Error::TooLarge(_) => "Error",
    };
    assert_eq!(
        (kind, e.message()),
        (class.as_str(), message.as_str()),
        "{}",
        case.name
    );
}

#[test]
fn the_fitted_ellipsoids_reproduce_the_cpp_fitting() {
    let cases = load("ellipsoid_rust", "rips.txt");
    let (mut fits, mut refusals) = (0, 0);
    for case in cases.iter().filter(|c| c.api == "ellipsoids") {
        let Some(a) = &case.args else { continue };
        let d = case.d as usize;
        match ellipsoid::geometry(&case.points, case.d, a[0] as i32, a[1]) {
            Ok(flat) => {
                assert!(case.error.is_none(), "{}: recorded a refusal", case.name);
                let stride = 2 * d + d * d;
                let n = flat.len() / stride;
                let mut recorded = Vec::with_capacity(flat.len());
                for i in 0..n {
                    recorded.extend(case.numbers(&format!("out.{i}.center")));
                    for r in 0..d {
                        recorded.extend(case.numbers(&format!("out.{i}.frame.{r}")));
                    }
                    recorded.extend(case.numbers(&format!("out.{i}.semiAxes")));
                }
                assert!(
                    !case.has(&format!("out.{n}.center")),
                    "{}: count",
                    case.name
                );
                assert_same(&flat, &recorded, &case.name);
                fits += 1;
            }
            Err(e) => {
                assert_refusal(&e, case);
                refusals += 1;
            }
        }
    }
    assert!(fits >= 30, "{fits} fits");
    assert!(refusals >= 1, "{refusals} refusals");
}

#[test]
fn the_rips_type_complex_reproduces_the_cpp_builder() {
    let cases = load("ellipsoid_rust", "rips.txt");
    let (mut complexes, mut refusals) = (0, 0);
    for case in cases.iter().filter(|c| c.api != "ellipsoids") {
        let Some(a) = &case.args else { continue };
        let r = ellipsoid::rips_complex(&case.points, case.d, a[0] as i32, a[1], a[2] as i32, a[3]);
        match r {
            Ok(c) => {
                assert!(case.error.is_none(), "{}: recorded a refusal", case.name);
                let prefix = if case.api == "ellipsoidRipsComplex" {
                    "out"
                } else {
                    "out.complex"
                };
                if case.has(&format!("{prefix}.vertices")) {
                    assert_complex(c, case, prefix);
                    complexes += 1;
                }
            }
            Err(e) => {
                assert_refusal(&e, case);
                refusals += 1;
            }
        }
    }
    assert!(complexes >= 60, "{complexes} complexes");
    assert!(refusals >= 8, "{refusals} refusals");
}

#[test]
fn the_ellipsoidal_cech_complex_reproduces_the_cpp_builder() {
    let cases = load("ellipsoid_rust", "cech.txt");
    let (mut complexes, mut refusals) = (0, 0);
    for case in &cases {
        let Some(a) = &case.args else { continue };
        let r =
            ellipsoid::cech::complex(&case.points, case.d, a[0] as i32, a[1], a[2] as i32, a[3]);
        match r {
            Ok(c) => {
                assert!(case.error.is_none(), "{}: recorded a refusal", case.name);
                let prefix = if case.api == "ellipsoidCechComplex" {
                    "out"
                } else {
                    "out.complex"
                };
                if case.has(&format!("{prefix}.vertices")) {
                    assert_complex(c, case, prefix);
                    complexes += 1;
                }
            }
            Err(e) => {
                assert_refusal(&e, case);
                refusals += 1;
            }
        }
    }
    assert!(complexes >= 55, "{complexes} complexes");
    assert!(refusals >= 2, "{refusals} refusals");
}

/// `f64::hypot` (and `sin`, `cos`) on native targets is the platform's libm,
/// which differs from musl's in about 3% of values; the builders must take
/// the `libm` crate's. A method call on a float would read `.hypot(`.
#[test]
fn the_ellipsoid_builders_take_their_libm_from_the_libm_crate() {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src/ellipsoid");
    let mut checked = 0;
    for entry in std::fs::read_dir(&dir).unwrap() {
        let path = entry.unwrap().path();
        if path.extension().is_some_and(|e| e == "rs") {
            let text = std::fs::read_to_string(&path).unwrap();
            for bad in [
                ".hypot(", ".sin(", ".cos(", ".tan(", ".exp(", ".ln(", ".powf(",
            ] {
                assert!(!text.contains(bad), "{}: {bad}", path.display());
            }
            checked += 1;
        }
    }
    assert!(checked >= 2);
}
