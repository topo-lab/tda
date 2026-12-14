//! musl-math against the recorded results of musl (src/lib.rs
//! describes the corpus and the fixtures). Bit for bit; a NaN as "is NaN".

use musl_math_oracle::{check_committed, edges, ranges, Func, Imp, RANGE_CASES};

fn assert_matches_musl(func: Func) {
    let report = check_committed(func, Imp::MuslMath).unwrap_or_else(|e| panic!("{e}"));
    assert!(report.ok(), "{report}");
    assert_eq!(report.cases, ranges(func).len() * RANGE_CASES);
}

#[test]
fn exp_is_musls_bit_for_bit() {
    assert_matches_musl(Func::Exp);
}

/// `musl_math::Exp` (the table's address taken once, for loops) is the same
/// `exp`.
#[test]
fn the_loop_form_of_exp_is_musls_bit_for_bit() {
    let report = check_committed(Func::Exp, Imp::MuslMathExpLoop).unwrap_or_else(|e| panic!("{e}"));
    assert!(report.ok(), "{report}");
    assert_eq!(report.cases, ranges(Func::Exp).len() * RANGE_CASES);
}

#[test]
fn log_is_musls_bit_for_bit() {
    assert_matches_musl(Func::Log);
}

#[test]
fn pow_is_musls_bit_for_bit() {
    assert_matches_musl(Func::Pow);
}

#[test]
fn hypot_is_musls_bit_for_bit() {
    assert_matches_musl(Func::Hypot);
}

#[test]
fn the_corpus_has_a_million_random_cases_per_function_and_the_edges() {
    for func in Func::ALL {
        assert!(
            ranges(func).len() * RANGE_CASES >= 1_000_000,
            "{}",
            func.name()
        );
        assert!(edges(func).len() / func.arity() >= 2_000, "{}", func.name());
    }
}

/// The corpus reaches every special value: both zeros, both infinities and a
/// NaN in every argument position.
#[test]
fn the_edges_hold_the_special_values_in_every_position() {
    for func in Func::ALL {
        let a = func.arity();
        let e = edges(func);
        for pos in 0..a {
            let col: Vec<f64> = e.chunks_exact(a).map(|c| c[pos]).collect();
            for want in [0.0f64, -0.0, f64::INFINITY, f64::NEG_INFINITY] {
                assert!(
                    col.iter().any(|v| v.to_bits() == want.to_bits()),
                    "{} arg {pos}: {want:?}",
                    func.name()
                );
            }
            assert!(
                col.iter().any(|v| v.is_nan()),
                "{} arg {pos}: NaN",
                func.name()
            );
        }
    }
}

/// Prints how the platform's libm (Rust's `f64` methods) compares, for the
/// record; `cargo test -- --ignored --nocapture`.
#[test]
#[ignore]
fn report_the_platform_libm() {
    for func in Func::ALL {
        println!("{}", check_committed(func, Imp::Std).unwrap());
    }
}

#[test]
fn the_oracle_rejects_corrupt_records_and_reports_bit_mismatches() {
    use musl_math_oracle::{check, fixtures};
    for (i, &func) in Func::ALL.iter().enumerate() {
        assert_eq!(Func::from_index(i as u32), Some(func));
    }
    assert_eq!(Func::from_index(u32::MAX), None);
    let exp = Func::Exp;
    let edges = fixtures::edges(exp);
    let check_exp = |e: &[u8], text: &str| check(exp, Imp::MuslMath, e, text);
    assert!(check_exp(&edges[8..], fixtures::RANDOM)
        .unwrap_err()
        .contains("edge cases"));
    for s in [
        "range exp x value",
        "range exp 1 value",
        "chunk exp x 0 1",
        "chunk exp 0 x 1",
        "chunk exp 0 0 x",
        "invalid",
    ] {
        assert!(
            check_exp(edges, s).unwrap_err().contains("malformed line"),
            "{s}"
        );
    }
    assert!(check_exp(edges, "").unwrap_err().contains("ranges"));
    let ranges = fixtures::RANDOM
        .lines()
        .filter(|s| s.starts_with("range "))
        .collect::<Vec<_>>()
        .join("\n");
    assert!(check_exp(edges, &ranges).unwrap_err().contains("chunks"));
    let missing = fixtures::RANDOM.replacen("chunk exp 0 0 ", "chunk exp 0 1 ", 1);
    assert!(check_exp(edges, &missing)
        .unwrap_err()
        .contains("no chunk 0"));
    let mut changed = edges.to_vec();
    changed[0] ^= 1;
    let report = check_exp(&changed, fixtures::RANDOM).unwrap();
    assert!(!report.ok());
    assert_eq!(report.edge_failures, 1);
    assert_eq!(report.chunk_failures, 0);
    let first = &report.first[0];
    assert_eq!(first.expected, first.got ^ 1);
    let description = report.to_string();
    assert!(description.contains(&format!("musl 0x{:016x}", first.expected)));
    assert!(description.contains(&format!("got 0x{:016x}", first.got)));
}
