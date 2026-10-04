//! Exact diagram distances (`tda_core::diagram`) against the oracle fixture
//! ported with them from ot-wasm (test/fixtures/diagram_distances/
//! persistence.json, unchanged from ot-wasm d7a97ba: GUDHI 3.12.0
//! `wasserstein_distance` with POT's exact solver and `bottleneck_distance`
//! (e = 0), Hera's bottleneck (delta = 0), and a brute force over every
//! partial matching for n, m <= 4).
//!
//! FAILURE LIST, written before the tests. "how" says what catches it.
//!  D1  the port changed a value (an expression, the summation order, the
//!      simplex's pivoting): Wasserstein off GUDHI/POT or the brute force by
//!      more than 1e-12 relative, bottleneck off GUDHI, Hera or the brute
//!      force by more than 4 ulp (ot-wasm's own tolerances) .... fixture tests
//!  D2  essential points: a kind matched across kinds, unsorted matching,
//!      a count mismatch not giving +inf, (-inf, +inf) points .... fixture
//!      (cases with +-inf), essential_points
//!  D3  the matching: a point unmatched or matched twice, the reported
//!      distance not attained by the reported matching ........ matchings_attain_distances
//!  D4  symmetry and identity: d(X, X) != 0, d(X, Y) != d(Y, X)
//!      (bit-exact for the bottleneck, 1e-12 for W_q) ......... symmetric_and_zero_on_identical
//!  D5  empty diagrams, one side empty, all points on the diagonal .. small_cases
//!  D6  invalid input accepted, or refused with a message that does not say
//!      which diagram, which point and which values ............ error_messages
//!  D7  checks in a different order than ot-wasm's (diagram 1, diagram 2,
//!      then order, then internal_p) ........................... checks_run_in_order
//!  D8  the size guard: allocating before refusing, refusing when there is
//!      no transport problem (one side has no finite point), refusing when
//!      the essential parts already give +inf, wrapping (n+1)(m+1) on
//!      32-bit ............................ size_guard (here) and the unit
//!      test transport_size_guard_boundary in src/diagram/mod.rs
//!  D9  a transport cost overflowing to +inf: the simplex's tolerance becomes
//!      infinite and it returns its starting basis, which is not optimal;
//!      refused instead ........................................ overflowing_costs
//!  D10 the simplex's own failures (pivot limit, infeasible supplies)
//!      ........................... unit tests in src/diagram/emd.rs
//!  D11 (found while porting; in ot-wasm d7a97ba) the simplex entered an
//!      arc only if its reduced cost was below -1e-12 * max cost, and costs
//!      are q-th powers: at q = 3, points within ~1e-4 of the diagonal were
//!      left on it, so W_3(X, X) of the fixture's noisy n = 300 diagram was
//!      1.38e-4, not 0. Fixed here by a final pricing pass that takes any arc
//!      whose reduced cost is negative beyond the rounding error of computing
//!      it ........................ self_distance_is_zero, shifted_copy_bound
//!  D12 (found routing tda-wasm onto this port; in ot-wasm d7a97ba) that
//!      tolerance was scaled by the largest cost of ANY arc, including the
//!      pruned far pairs that are never priced: one pair 1e6 apart costs 1e18
//!      at q = 3, the tolerance became 1e6, no improving arc entered and the
//!      all-to-the-diagonal start was returned (W_3 = 1.562 for a true 1.005).
//!      Now scaled by the largest PRICED cost .......... far_pairs_do_not_set_the_tolerance

use serde_json::Value;
use tda_core::diagram::{bottleneck, wasserstein, MatchedPair, MAX_WASSERSTEIN_ARCS};
use tda_core::Error;

const INF: f64 = f64::INFINITY;

struct Case {
    kind: String,
    x: Vec<f64>,
    y: Vec<f64>,
    wasserstein: Vec<(f64, f64, f64)>,
    bottleneck_gudhi: f64,
    bottleneck_hera: f64,
    brute: Option<Vec<(f64, f64, f64)>>,
    brute_bottleneck: Option<f64>,
}

/// A fixture number: a JSON number, or "inf" / "-inf".
fn num(v: &Value) -> f64 {
    match v {
        Value::Number(n) => n.as_f64().unwrap(),
        Value::String(s) if s == "inf" => INF,
        Value::String(s) if s == "-inf" => -INF,
        other => panic!("not a fixture number: {other}"),
    }
}

/// "q,p" keys: order and internal_p ("inf" allowed for p).
fn keyed(map: &Value) -> Vec<(f64, f64, f64)> {
    map.as_object()
        .unwrap()
        .iter()
        .map(|(key, v)| {
            let (q, p) = key.split_once(',').unwrap();
            let p = if p == "inf" { INF } else { p.parse().unwrap() };
            (q.parse().unwrap(), p, num(v))
        })
        .collect()
}

fn fixture() -> Vec<Case> {
    let path = format!(
        "{}/../../test/fixtures/diagram_distances/persistence.json",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let root: Value = serde_json::from_str(&text).unwrap();
    assert!(root["oracle"].as_str().unwrap().starts_with("GUDHI"));
    root["cases"]
        .as_array()
        .unwrap()
        .iter()
        .map(|c| Case {
            kind: c["kind"].as_str().unwrap().to_string(),
            x: c["x"].as_array().unwrap().iter().map(num).collect(),
            y: c["y"].as_array().unwrap().iter().map(num).collect(),
            wasserstein: keyed(&c["wasserstein"]),
            bottleneck_gudhi: num(&c["bottleneck_gudhi"]),
            bottleneck_hera: num(&c["bottleneck_hera"]),
            brute: c.get("brute").filter(|b| !b.is_null()).map(keyed),
            brute_bottleneck: c.get("brute_bottleneck").and_then(|b| b.as_f64()),
        })
        .collect()
}

fn close(ours: f64, oracle: f64, rel: f64) -> bool {
    (ours.is_infinite() && oracle.is_infinite())
        || (ours - oracle).abs() <= rel * oracle.abs().max(1.0)
}

fn label(c: &Case) -> String {
    format!("{} n={} m={}", c.kind, c.x.len() / 2, c.y.len() / 2)
}

#[test]
fn wasserstein_matches_gudhi_pot_and_brute_force() {
    let cases = fixture();
    assert_eq!(cases.len(), 17);
    let mut checked = 0;
    for c in &cases {
        for &(q, p, w) in &c.wasserstein {
            let r = wasserstein(&c.x, &c.y, q, p).unwrap();
            assert!(
                close(r.distance, w, 1e-12),
                "{} (q,p)=({q},{p}): ours {} vs GUDHI {w}",
                label(c),
                r.distance
            );
            checked += 1;
        }
        if let Some(brute) = &c.brute {
            for &(q, p, b) in brute {
                let r = wasserstein(&c.x, &c.y, q, p).unwrap();
                assert!(close(r.distance, b, 1e-12), "{} brute ({q},{p})", label(c));
                checked += 1;
            }
        }
    }
    assert_eq!(checked, 17 * 9 + 7 * 9);
}

#[test]
fn bottleneck_matches_gudhi_hera_and_brute_force() {
    for c in &fixture() {
        let r = bottleneck(&c.x, &c.y).unwrap();
        // exact algorithms: equal up to how the diagonal distance is rounded
        for (name, o) in [("GUDHI", c.bottleneck_gudhi), ("Hera", c.bottleneck_hera)] {
            assert!(
                close(r.distance, o, 4.0 * f64::EPSILON),
                "{}: ours {} vs {name} {o}",
                label(c),
                r.distance
            );
        }
        if let Some(b) = c.brute_bottleneck {
            assert!(
                close(r.distance, b, 4.0 * f64::EPSILON),
                "{} brute",
                label(c)
            );
        }
    }
}

/// The cost of one matched pair under the ground metric `L_p`, recomputed
/// independently (same expressions as the module's documentation states).
fn pair_cost(x: &[f64], y: &[f64], pair: MatchedPair, p: f64) -> f64 {
    let pt = |d: &[f64], i: usize| [d[2 * i], d[2 * i + 1]];
    let diag = |u: [f64; 2]| {
        let f = if p == INF {
            0.5
        } else {
            2f64.powf(1.0 / p - 1.0)
        };
        (u[1] - u[0]) * f
    };
    match pair {
        (Some(i), Some(j)) => {
            let (u, v) = (pt(x, i), pt(y, j));
            if u[0].is_finite() && u[1].is_finite() {
                let (a, b) = ((u[0] - v[0]).abs(), (u[1] - v[1]).abs());
                if p == INF {
                    a.max(b)
                } else if p == 1.0 {
                    a + b
                } else if p == 2.0 {
                    (a * a + b * b).sqrt()
                } else {
                    (a.powf(p) + b.powf(p)).powf(1.0 / p)
                }
            } else if u[0].is_finite() {
                (u[0] - v[0]).abs() // (b, +inf) against (b', +inf)
            } else if u[1].is_finite() {
                (u[1] - v[1]).abs() // (-inf, d) against (-inf, d')
            } else {
                0.0 // (-inf, +inf) against its own kind
            }
        }
        (Some(i), None) => diag(pt(x, i)),
        (None, Some(j)) => diag(pt(y, j)),
        (None, None) => panic!("diagonal matched to diagonal"),
    }
}

fn assert_covers(x: &[f64], y: &[f64], matching: &[MatchedPair], what: &str) {
    let (mut sx, mut sy) = (vec![0u32; x.len() / 2], vec![0u32; y.len() / 2]);
    for &(i, j) in matching {
        if let Some(i) = i {
            sx[i] += 1;
        }
        if let Some(j) = j {
            sy[j] += 1;
        }
    }
    assert!(
        sx.iter().chain(&sy).all(|&k| k == 1),
        "{what}: every point exactly once"
    );
}

#[test]
fn matchings_attain_distances() {
    for c in &fixture() {
        let r = bottleneck(&c.x, &c.y).unwrap();
        if r.distance.is_infinite() {
            assert!(r.matching.is_empty());
            continue;
        }
        assert_covers(&c.x, &c.y, &r.matching, &label(c));
        let worst = r
            .matching
            .iter()
            .map(|&pair| pair_cost(&c.x, &c.y, pair, INF))
            .fold(0.0_f64, f64::max);
        assert_eq!(
            worst.to_bits(),
            r.distance.to_bits(),
            "{}: bottleneck attained",
            label(c)
        );
        for &(q, p, _) in &c.wasserstein {
            let r = wasserstein(&c.x, &c.y, q, p).unwrap();
            if r.distance.is_infinite() {
                assert!(r.matching.is_empty());
                continue;
            }
            assert_covers(&c.x, &c.y, &r.matching, &label(c));
            let total: f64 = r
                .matching
                .iter()
                .map(|&pair| pair_cost(&c.x, &c.y, pair, p).powf(q))
                .sum();
            assert!(
                close(total.powf(1.0 / q), r.distance, 1e-12),
                "{} ({q},{p}): matching gives {} vs {}",
                label(c),
                total.powf(1.0 / q),
                r.distance
            );
        }
    }
}

#[test]
fn symmetric_and_zero_on_identical() {
    for c in &fixture() {
        let (a, b) = (
            bottleneck(&c.x, &c.y).unwrap(),
            bottleneck(&c.y, &c.x).unwrap(),
        );
        assert_eq!(a.distance.to_bits(), b.distance.to_bits(), "{}", label(c));
        assert_eq!(
            bottleneck(&c.x, &c.x).unwrap().distance,
            0.0,
            "{}",
            label(c)
        );
        // q = 3 is covered by the tolerance bound below (D11), not here.
        for q in [1.0, 2.0] {
            for p in [1.0, 2.0, INF] {
                let (a, b) = (
                    wasserstein(&c.x, &c.y, q, p).unwrap().distance,
                    wasserstein(&c.y, &c.x, q, p).unwrap().distance,
                );
                assert!(close(a, b, 1e-12), "{} ({q},{p}): {a} vs {b}", label(c));
                assert_eq!(
                    wasserstein(&c.x, &c.x, q, p).unwrap().distance,
                    0.0,
                    "{}",
                    label(c)
                );
            }
        }
    }
}

#[test]
fn self_distance_is_zero() {
    // Every diagram against itself, finite and essential points alike: the
    // identity matching costs exactly 0, so an optimal plan does too.
    let mut diagrams: Vec<Vec<f64>> = Vec::new();
    for c in &fixture() {
        diagrams.push(c.x.clone());
        diagrams.push(c.y.clone());
    }
    let mut s: u64 = 0x2545_F491_4F6C_DD1D;
    let mut next = || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s >> 11) as f64 / (1u64 << 53) as f64
    };
    for n in [5usize, 40, 200] {
        // births in [0, 1), persistences down to 1e-9 (near the diagonal)
        let mut d = Vec::new();
        for k in 0..n {
            let b = next();
            let scale = [1.0, 1e-3, 1e-6, 1e-9][k % 4];
            d.push(b);
            d.push(b + scale * next());
        }
        diagrams.push(d);
    }
    for d in &diagrams {
        for q in [1.0, 2.0, 3.0, 5.0, 7.0] {
            for p in [1.0, 2.0, INF] {
                let w = wasserstein(d, d, q, p).unwrap().distance;
                assert_eq!(w, 0.0, "n={} (q,p)=({q},{p})", d.len() / 2);
            }
        }
    }
}

#[test]
fn shifted_copy_bound() {
    // Y = X + delta in both coordinates: the identity matching costs
    // n * delta^q (L_inf), so W_q(X, Y) <= n^(1/q) * delta.
    for c in &fixture() {
        let x: Vec<f64> =
            c.x.chunks(2)
                .filter(|u| u[0].is_finite() && u[1].is_finite())
                .flatten()
                .copied()
                .collect();
        let n = x.len() / 2;
        if n == 0 {
            continue;
        }
        for delta in [1e-6, 1e-3] {
            let y: Vec<f64> = x.iter().map(|v| v + delta).collect();
            for q in [1.0, 2.0, 3.0, 5.0] {
                let w = wasserstein(&x, &y, q, INF).unwrap().distance;
                let bound = (n as f64).powf(1.0 / q) * delta;
                assert!(
                    w <= bound * (1.0 + 1e-9),
                    "{} q={q} delta={delta}: {w} above {bound}",
                    label(c)
                );
            }
        }
    }
}

/// The smallest W_q^q over every partial matching (n, m <= 4), L_inf ground.
fn brute_wq(x: &[[f64; 2]], y: &[[f64; 2]], q: f64) -> f64 {
    fn rec(i: usize, x: &[[f64; 2]], y: &[[f64; 2]], used: &mut Vec<bool>, q: f64) -> f64 {
        let diag = |u: [f64; 2]| ((u[1] - u[0]) * 0.5).powf(q);
        if i == x.len() {
            return y
                .iter()
                .zip(used.iter())
                .filter(|(_, &u)| !u)
                .map(|(v, _)| diag(*v))
                .sum();
        }
        let mut best = diag(x[i]) + rec(i + 1, x, y, used, q);
        for j in 0..y.len() {
            if used[j] {
                continue;
            }
            used[j] = true;
            let c = (x[i][0] - y[j][0])
                .abs()
                .max((x[i][1] - y[j][1]).abs())
                .powf(q);
            best = best.min(c + rec(i + 1, x, y, used, q));
            used[j] = false;
        }
        best
    }
    rec(0, x, y, &mut vec![false; y.len()], q)
}

#[test]
fn far_pairs_do_not_set_the_tolerance() {
    // The case that exposed it, through the public API of tda-wasm.
    let x = [1e6, 1e6 + 3.0, 2e6, 2e6 + 0.5];
    let y = [1e6 + 1.0, 1e6 + 2.5];
    for q in [1.0, 2.0, 3.0, 5.0] {
        let want = (1.0f64.powf(q) + 0.25f64.powf(q)).powf(1.0 / q);
        let got = wasserstein(&x, &y, q, INF).unwrap().distance;
        assert!((got - want).abs() <= 1e-12 * want, "q={q}: {got} vs {want}");
    }
    // Random small diagrams with one far outlier on either side, against the
    // brute force, for q up to 7.
    let mut s: u64 = 0x9E37_79B9_7F4A_7C15;
    let mut next = || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s >> 11) as f64 / (1u64 << 53) as f64
    };
    for trial in 0..400 {
        let (n, m) = (1 + trial % 4, 1 + (trial / 4) % 4);
        let mut pt = |far: bool| {
            let b = next() * 3.0 + if far { 1e5 } else { 0.0 };
            [b, b + next() * next() * 2.0]
        };
        let mut xs: Vec<[f64; 2]> = (0..n).map(|_| pt(false)).collect();
        let ys: Vec<[f64; 2]> = (0..m).map(|_| pt(false)).collect();
        if trial % 2 == 0 {
            xs[0] = pt(true);
        }
        let flat = |v: &[[f64; 2]]| v.iter().flatten().copied().collect::<Vec<f64>>();
        for q in [1.0, 2.0, 3.0, 7.0] {
            let want = brute_wq(&xs, &ys, q).powf(1.0 / q);
            let got = wasserstein(&flat(&xs), &flat(&ys), q, INF)
                .unwrap()
                .distance;
            assert!(
                (got - want).abs() <= 1e-12 * want.max(1e-300),
                "trial {trial} q={q}: {got} vs brute {want}; x={xs:?} y={ys:?}"
            );
        }
    }
}

#[test]
fn small_cases() {
    // empty against empty, and one side empty: everything to the diagonal
    assert_eq!(wasserstein(&[], &[], 2.0, INF).unwrap().distance, 0.0);
    assert_eq!(bottleneck(&[], &[]).unwrap().distance, 0.0);
    let y = [0.0, 1.0, 0.5, 0.75];
    let r = wasserstein(&[], &y, 1.0, INF).unwrap();
    assert_eq!(r.distance, 0.5 + 0.125);
    assert_eq!(r.matching, vec![(None, Some(0)), (None, Some(1))]);
    assert_eq!(bottleneck(&y, &[]).unwrap().distance, 0.5);
    // points on the diagonal cost nothing
    let d = [0.25, 0.25, 0.75, 0.75];
    assert_eq!(wasserstein(&d, &[], 2.0, 1.0).unwrap().distance, 0.0);
    assert_eq!(bottleneck(&d, &[]).unwrap().distance, 0.0);
    // one point each: matched to each other or both to the diagonal
    assert_eq!(bottleneck(&[0.0, 1.0], &[0.1, 0.9]).unwrap().distance, 0.1);
    assert_eq!(
        wasserstein(&[0.0, 1.0], &[0.0, 0.2], 1.0, INF)
            .unwrap()
            .distance,
        0.5 + 0.1
    );
}

#[test]
fn essential_points() {
    // births of (b, +inf) matched in sorted order, deaths of (-inf, d) too
    let x = [0.0, INF, 0.5, INF, -INF, 2.0, -INF, INF, 0.1, 0.2];
    let y = [0.6, INF, 0.05, INF, -INF, 3.0, -INF, INF];
    let r = bottleneck(&x, &y).unwrap();
    // |0 - 0.05| = 0.05, |0.5 - 0.6| = 0.1, |2 - 3| = 1, finite (0.1, 0.2) at 0.05
    assert_eq!(r.distance, 1.0);
    assert_covers(&x, &y, &r.matching, "essential");
    let w = wasserstein(&x, &y, 1.0, INF).unwrap();
    assert!(
        close(w.distance, 0.05 + 0.1 + 1.0 + 0.05, 1e-15),
        "{}",
        w.distance
    );
    // a count mismatch in any kind: +inf and no matching, for both distances
    for (a, b) in [
        (&[0.0, INF][..], &[][..]),
        (&[-INF, 1.0][..], &[0.0, 1.0][..]),
        (&[-INF, INF, -INF, INF][..], &[-INF, INF][..]),
    ] {
        let r = bottleneck(a, b).unwrap();
        assert!(r.distance.is_infinite() && r.matching.is_empty());
        let r = wasserstein(a, b, 2.0, INF).unwrap();
        assert!(r.distance.is_infinite() && r.matching.is_empty());
    }
}

fn invalid(r: Result<tda_core::diagram::DiagramMatching, Error>) -> String {
    match r {
        Err(Error::InvalidInput(m)) => m,
        other => panic!("expected InvalidInput, got {other:?}"),
    }
}

#[test]
fn error_messages() {
    let ok = [0.0, 1.0];
    let point = |which: u8, k: usize, b: &str, d: &str| {
        format!(
            "diagram {which}, point {k}: ({b}, {d}) is not a persistence pair (need birth <= \
             death, no NaN, birth != +inf, death != -inf)"
        )
    };
    let bad: [(&[f64], &str, &str); 6] = [
        (&[0.0, 1.0, 0.5, 0.25], "0.5", "0.25"),
        (&[f64::NAN, 1.0], "NaN", "1.0"),
        (&[0.0, f64::NAN], "0.0", "NaN"),
        (&[INF, INF], "inf", "inf"),
        (&[-INF, -INF], "-inf", "-inf"),
        (&[0.0, -INF], "0.0", "-inf"),
    ];
    for (d, b, e) in bad {
        let k = d.len() / 2 - 1;
        assert_eq!(invalid(bottleneck(d, &ok)), point(1, k, b, e));
        assert_eq!(invalid(bottleneck(&ok, d)), point(2, k, b, e));
        assert_eq!(invalid(wasserstein(d, &ok, 2.0, INF)), point(1, k, b, e));
        assert_eq!(invalid(wasserstein(&ok, d, 2.0, INF)), point(2, k, b, e));
    }
    let odd = |which: u8, len: usize| {
        format!(
            "diagram {which} has odd length {len}; a diagram is flat (birth, death) pairs [b0, \
             d0, b1, d1, ...]"
        )
    };
    assert_eq!(invalid(bottleneck(&[0.0, 1.0, 2.0], &ok)), odd(1, 3));
    assert_eq!(invalid(wasserstein(&ok, &[0.0], 1.0, INF)), odd(2, 1));
    for q in [0.5, 0.0, -1.0, f64::NAN, INF, -INF] {
        assert_eq!(
            invalid(wasserstein(&ok, &ok, q, INF)),
            format!("order (q) must be finite and >= 1, got {q:?}")
        );
    }
    for p in [0.5, 0.0, f64::NAN, -INF] {
        assert_eq!(
            invalid(wasserstein(&ok, &ok, 2.0, p)),
            format!("internal_p must be >= 1 or +inf, got {p:?}")
        );
    }
    // Display adds the kind, as for every tda_core error
    assert_eq!(
        wasserstein(&ok, &ok, 0.5, INF).unwrap_err().to_string(),
        "invalid input: order (q) must be finite and >= 1, got 0.5"
    );
}

#[test]
fn checks_run_in_order() {
    let ok = [0.0, 1.0];
    let bad1 = [1.0, 0.0];
    let bad2 = [f64::NAN, 0.0];
    // diagram 1 before diagram 2 before the parameters
    assert!(invalid(wasserstein(&bad1, &bad2, 0.5, 0.5)).starts_with("diagram 1, point 0"));
    assert!(invalid(wasserstein(&ok, &bad2, 0.5, 0.5)).starts_with("diagram 2, point 0"));
    assert!(invalid(wasserstein(&ok, &ok, 0.5, 0.5)).starts_with("order (q)"));
    assert!(invalid(wasserstein(&ok, &ok, 1.0, 0.5)).starts_with("internal_p"));
    // the first bad point of a diagram is the one named
    assert!(
        invalid(bottleneck(&[0.0, 1.0, 3.0, 2.0, 5.0, 4.0], &ok)).starts_with("diagram 1, point 1")
    );
}

fn grid_diagram(n: usize, seed: u64) -> Vec<f64> {
    let mut s = seed;
    let mut next = || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s >> 11) as f64 / (1u64 << 53) as f64
    };
    (0..n)
        .flat_map(|_| {
            let b = next();
            [b, b + next() * next()]
        })
        .collect()
}

#[test]
fn size_guard() {
    // (4096 + 1)(4095 + 1) > 2^24: refused at once, nothing built
    let x = grid_diagram(4096, 1);
    let y = grid_diagram(4095, 2);
    let t = std::time::Instant::now();
    match wasserstein(&x, &y, 2.0, INF) {
        Err(Error::TooLarge(m)) => {
            assert!(m.contains("between 4096 and 4095 finite points"), "{m}");
            assert!(
                m.contains(&format!("limit of {MAX_WASSERSTEIN_ARCS} arcs")),
                "{m}"
            );
            assert!(m.contains("bottleneck") && m.contains("greedy"), "{m}");
        }
        other => panic!("expected TooLarge, got {other:?}"),
    }
    assert!(
        t.elapsed().as_millis() < 500,
        "the refusal must come before any work"
    );
    // the bottleneck has no such limit
    assert!(bottleneck(&x, &y).unwrap().distance.is_finite());
    // no transport problem when one side has no finite point: no limit either
    let r = wasserstein(&x, &[0.0, INF], 1.0, INF).unwrap();
    assert!(r.distance.is_infinite()); // essential counts differ: +inf, not TooLarge
    let mut x_ess = x.clone();
    x_ess.extend([0.0, INF]);
    let y_ess = [0.25, INF];
    let r = wasserstein(&x_ess, &y_ess, 1.0, INF).unwrap();
    let to_diag: f64 = x.chunks(2).map(|p| (p[1] - p[0]) * 0.5).sum();
    assert!(
        close(r.distance, to_diag + 0.25, 1e-12),
        "{} vs {}",
        r.distance,
        to_diag + 0.25
    );
    // essential counts differ with huge finite parts: +inf, no refusal
    let mut y_more = y.clone();
    y_more.extend([0.0, INF]);
    assert!(wasserstein(&x, &y_more, 2.0, INF)
        .unwrap()
        .distance
        .is_infinite());
}

#[test]
fn overflowing_costs() {
    // L-infinity costs of these points are finite, their squares are not
    let x = [0.0, 1e200, 1.0, 3e200];
    let y = [0.0, 2e200];
    match wasserstein(&x, &y, 2.0, INF) {
        Err(Error::TooLarge(m)) => {
            assert_eq!(
                m,
                "exact Wasserstein: a transport cost overflowed to inf (order 2.0, internal_p \
                 inf); the diagrams' coordinates are too large for this order, rescale them"
            );
        }
        other => panic!("expected TooLarge, got {other:?}"),
    }
    // order 1 does not overflow, and the bottleneck never squares anything
    assert!(wasserstein(&x, &y, 1.0, INF).unwrap().distance.is_finite());
    assert_eq!(bottleneck(&x, &y).unwrap().distance, 1e200);
}
