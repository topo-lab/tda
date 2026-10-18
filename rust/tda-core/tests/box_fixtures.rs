//! The Rust box filtration (`tda_core::boxes`) against what the C++ builder
//! returned through the public API, recorded from the WebAssembly module
//! before the port (`test/fixtures/box_rust/cases.txt`, see `record.mjs`
//! there): the complex in the documented order, every value, the boxes of
//! every step, the counts and diagnostics, bit for bit, and every refusal
//! with its kind and message. The persistence entry point's cases are
//! checked through the complex it returned with `complex: true`; its
//! diagrams are the reducer's (`test/box_oracle.test.mjs` compares them).

mod oracle_format;

use oracle_format::{bits, load, Case};
use tda_core::boxes::{self, BoxFiltration, Error};

fn assert_same(got: &[f64], want: &[f64], what: &str) {
    assert_eq!(got.len(), want.len(), "{what}: length");
    if let Some(i) = (0..got.len()).find(|&i| got[i].to_bits() != want[i].to_bits()) {
        panic!("{what}: entry {i} is {:e}, recorded {:e}", got[i], want[i]);
    }
}

/// The result against the recording under `prefix` (`out`, or `out.complex`
/// for the persistence entry point).
fn assert_result(mut b: BoxFiltration, case: &Case, prefix: &str, with_boxes: bool) {
    let key = |k: &str| format!("{prefix}.{k}");
    b.complex.prepare(true, false).expect("prepare");
    let vertices: Vec<f64> = b.complex.vertices().iter().map(|&v| f64::from(v)).collect();
    let offsets: Vec<f64> = b.complex.offsets().iter().map(|&o| f64::from(o)).collect();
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
        bits(b.complex.values()),
        bits(&case.numbers(&key("filtrations"))),
        "{}: filtrations",
        case.name
    );
    let numbers = [
        ("numSteps", f64::from(b.num_steps)),
        ("stepSize", b.step_size),
        ("growth", b.alpha),
        ("maxBirthStep", f64::from(b.max_birth_step)),
        ("numEdges", b.num_edges as f64),
        ("diagnostics.expansions", b.num_expansions as f64),
        ("diagnostics.descentSteps", b.num_descent_steps as f64),
        (
            "diagnostics.iterationCapHits",
            b.num_iteration_cap_hits as f64,
        ),
    ];
    for (k, v) in numbers {
        assert_same(&[v], &case.numbers(&key(k)), &format!("{}: {k}", case.name));
    }
    if with_boxes {
        // boxes.<step>.<box>.lower / .upper, step after step, box after box:
        // the order of `box_extents`.
        let dim = b.dimension as usize;
        let n = b.num_boxes as usize;
        let mut recorded = Vec::with_capacity(b.box_extents.len());
        for step in 0..=b.num_steps as usize {
            for i in 0..n {
                recorded.extend(case.numbers(&key(&format!("boxes.{step}.{i}.lower"))));
                recorded.extend(case.numbers(&key(&format!("boxes.{step}.{i}.upper"))));
            }
        }
        assert_eq!(recorded.len(), (b.num_steps as usize + 1) * n * 2 * dim);
        assert_same(&b.box_extents, &recorded, &format!("{}: boxes", case.name));
        assert!(!case.has(&key(&format!("boxes.{}", b.num_steps + 1))));
    } else {
        assert!(b.box_extents.is_empty());
        assert!(!case.has(&key("boxes")), "{}: boxes recorded", case.name);
    }
}

#[test]
fn the_box_filtration_reproduces_the_cpp_builder() {
    let cases = load("box_rust", "cases.txt");
    let (mut results, mut refusals, mut with_boxes, mut persistence) = (0, 0, 0, 0);
    for case in &cases {
        let Some(a) = &case.args else { continue };
        let keep = a[4] != 0.0;
        let r = boxes::box_filtration(
            &case.points,
            case.d,
            a[0],
            a[1],
            a[2] as i32,
            a[3] as i32,
            keep,
        );
        match (r, &case.error) {
            (Ok(b), None) => {
                let prefix = if case.api == "boxFiltration" {
                    "out"
                } else {
                    persistence += 1;
                    "out.complex"
                };
                if !case.has(&format!("{prefix}.vertices")) {
                    continue; // a persistence case without its complex
                }
                if keep {
                    with_boxes += 1;
                }
                assert_result(b, case, prefix, keep);
                results += 1;
            }
            (Err(e), Some((class, message))) => {
                let kind = match e {
                    Error::Allocation(a) => panic!("unexpected allocation failure: {a:?}"),
                    Error::Invalid(_) => "RangeError",
                    Error::TooLarge(_) => "Error",
                };
                assert_eq!(
                    (kind, e.message()),
                    (class.as_str(), message.as_str()),
                    "{}",
                    case.name
                );
                refusals += 1;
            }
            (Ok(_), Some(e)) => panic!("{}: recorded {e:?}, got a result", case.name),
            (Err(e), None) => panic!("{}: unexpected refusal {e}", case.name),
        }
    }
    assert!(results >= 60, "{results} results");
    assert!(with_boxes >= 12, "{with_boxes} with boxes");
    assert!(refusals >= 4, "{refusals} refusals");
    assert!(persistence >= 3, "{persistence} persistence cases");
}
