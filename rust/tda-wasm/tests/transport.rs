//! Check Wasserstein-1 with L-infinity ground cost against two other
//! formulations. One duplicates the diagonal once per point and uses the
//! assignment solver. The other treats each diagonal as a reservoir.
use tda_wasm::diagram_wasserstein_flat;
use transport_oracle::emd::{emd, EmdOptions, EmdSolver};

fn cost(a: Option<&[f64]>, b: Option<&[f64]>) -> f64 {
    match (a, b) {
        (Some(x), Some(y)) => (x[0] - y[0]).abs().max((x[1] - y[1]).abs()),
        (Some(p), None) | (None, Some(p)) => (p[1] - p[0]) / 2.,
        (None, None) => 0.,
    }
}

#[test]
fn diagram_matching_agrees_with_expanded_and_compressed_transport() {
    let mut solver = EmdSolver::new();
    let opts = EmdOptions::default();
    let mut seed = 0x5ee1_u32;
    let mut draw = || {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        f64::from((seed >> 16) % 41)
    };
    for (n, m) in [(1, 1), (16, 11), (5, 8), (23, 23), (63, 32), (2, 1)] {
        for scale in [1., 0.1, 1e-40, 1e40] {
            let mut diagram = |k: usize| {
                (0..k)
                    .flat_map(|_| {
                        let birth = draw();
                        [birth * scale, (birth + 1. + draw()) * scale]
                    })
                    .collect::<Vec<_>>()
            };
            let a = diagram(n);
            let b = diagram(m);
            let result = diagram_wasserstein_flat(&a, &b, 1., f64::INFINITY).unwrap();
            let entries = |size, k| {
                (0..size)
                    .map(|i| if i < k { 1. } else { (n + m - k) as f64 })
                    .collect::<Vec<_>>()
            };
            let at = |i: usize, j: usize| cost(a.get(2 * i..2 * i + 2), b.get(2 * j..2 * j + 2));
            let matrix = |rows, cols| {
                (0..rows)
                    .flat_map(|i| (0..cols).map(move |j| at(i, j)))
                    .collect::<Vec<_>>()
            };
            let unit = vec![1.; n + m];
            let square = matrix(n + m, n + m);
            let assignment = solver.solve(&unit, &unit, &square, &opts).unwrap();
            let transport = emd(
                &entries(n + 1, n),
                &entries(m + 1, m),
                &matrix(n + 1, m + 1),
                &opts,
            )
            .unwrap();
            for expected in [assignment.cost, transport.cost] {
                assert!(
                    (result[0] - expected).abs() <= 1e-12 * expected,
                    "{n}x{m}: {result:?} vs {expected}"
                );
            }
            // A distance alone does not establish that the reported matching
            // uses every original point exactly once.
            let mut left = vec![0; n];
            let mut right = vec![0; m];
            let mut total = 0.;
            for pair in result[1..].chunks_exact(2) {
                let i = if pair[0] == -1. { n } else { pair[0] as usize };
                let j = if pair[1] == -1. { m } else { pair[1] as usize };
                assert!(i < n || j < m);
                if i < n {
                    left[i] += 1;
                }
                if j < m {
                    right[j] += 1;
                }
                total += at(i, j);
            }
            assert_eq!(left, vec![1; n]);
            assert_eq!(right, vec![1; m]);
            assert!((result[0] - total).abs() <= 1e-12 * total);
        }
    }
}

// Choose the first remaining column, then solve the smaller permutation
// problem. This uses neither potentials nor the simplex implementation.
// Each cost is an exact multiple of 1/8. Accumulate eighths in integers:
// a sum of six entries close to 2^51 need not fit in 53 significant bits.
fn minimum(costs: &[i64], n: usize, remaining: u32) -> i64 {
    if remaining == 0 {
        return 0;
    }
    (0..n)
        .filter(|j| remaining & (1 << j) != 0)
        .map(|j| costs[j] + minimum(&costs[n..], n, remaining ^ (1 << j)))
        .min()
        .unwrap()
}

#[test]
fn exact_and_fractional_assignments_preserve_both_marginals() {
    let mut solver = EmdSolver::new();
    for n in [4, 5, 3, 6] {
        let weights = vec![0.5; n];
        for shift in [0., 0.25, (1u64 << 51) as f64 - 16.] {
            // Every column first wants row zero, so the other rows need
            // augmenting paths. Exercise four lanes and the scalar remainder.
            let mut costs: Vec<_> = (0..n * n)
                .map(|e| shift + ((e / n) * (1 + e % n % 2)) as f64)
                .collect();
            if shift == 0.25 {
                costs[n * n - 1] += 0.125;
            }
            let eighths: Vec<_> = costs.iter().map(|x| (8. * x) as i64).collect();
            let expected = minimum(&eighths, n, (1 << n) - 1);
            let plan = solver
                .solve(&weights, &weights, &costs, &EmdOptions::default())
                .unwrap();
            let mut rows = vec![0.; n];
            let mut cols = vec![0.; n];
            let mut total = 0.;
            assert_eq!(plan.support.len(), n);
            assert_eq!(plan.mass.len(), n);
            for (&edge, &mass) in plan.support.iter().zip(&plan.mass) {
                rows[edge / n] += mass;
                cols[edge % n] += mass;
                total += mass * costs[edge];
            }
            assert_eq!(rows, weights);
            assert_eq!(cols, weights);
            assert_eq!(plan.cost, total);
            assert_eq!(
                plan.support.iter().map(|&e| eighths[e]).sum::<i64>(),
                expected
            );
        }
    }
}

#[test]
fn transport_refuses_malformed_problems_and_reuses_the_workspace() {
    use transport_oracle::OtError;
    let mut solver = EmdSolver::new();
    let opts = EmdOptions::default();
    let a = [1.; 5];
    for bad in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
        for column in 0..5 {
            let mut c = [0.; 25];
            c[20 + column] = bad;
            assert_eq!(
                solver.solve(&a, &a, &c, &opts).unwrap_err(),
                OtError::InvalidCost
            );
        }
    }
    assert_eq!(
        solver.solve(&[], &a, &[], &opts).unwrap_err(),
        OtError::Empty("a")
    );
    assert_eq!(
        solver.solve(&a, &[0.], &[], &opts).unwrap_err(),
        OtError::InvalidWeights("b")
    );
    assert_eq!(
        solver.solve(&a, &[1.], &[], &opts).unwrap_err(),
        OtError::MassMismatch {
            sum_a: 5.,
            sum_b: 1.
        }
    );
    assert_eq!(
        solver.solve(&a, &a, &[], &opts).unwrap_err(),
        OtError::Shape {
            what: "cost",
            expected: 25,
            got: 0
        }
    );
    // No finite reduced cost is available for the free row. Either
    // permutation has cost zero, and the simplex can send the mass.
    let max = f64::MAX;
    let p = solver
        .solve(&[1.; 2], &[1.; 2], &[max, max, -max, -max], &opts)
        .unwrap();
    assert_eq!(p.cost, 0.);
    assert_eq!(p.mass, [1., 1.]);
    assert!(p.support == [0, 3] || p.support == [1, 2]);
    let p = solver.solve(&a, &a, &[0.; 25], &opts).unwrap();
    assert_eq!(p.mass, a);
    assert_eq!(p.cost, 0.);
}

#[test]
fn zero_mass_rows_and_columns_have_tight_feasible_prices() {
    let a = [0., 1., 2.];
    let b = [2., 0., 1.];
    let costs = [7., 8., 4., 2., 4., 0., 1., 5., 3.];
    let p = emd(&a, &b, &costs, &EmdOptions::default()).unwrap();
    assert_eq!(p.plan, [0., 0., 0., 0., 0., 1., 2., 0., 0.]);
    assert_eq!(p.cost, 2.);
    let slack: Vec<_> = costs
        .iter()
        .enumerate()
        .map(|(i, c)| c - p.u[i / 3] - p.v[i % 3])
        .collect();
    assert!(slack.iter().all(|&r| r >= 0.));
    assert!(slack[..3].contains(&0.));
    assert!(slack.iter().skip(1).step_by(3).any(|&r| r == 0.));
    assert_eq!(slack[5], 0.);
    assert_eq!(slack[6], 0.);
    assert_eq!(transport_oracle::util::safe_ln(1.), 0.);
}

#[test]
fn the_final_accurate_pricing_pass_can_exhaust_a_custom_limit() {
    // One unit in the second column. Depending on which row supplies
    // it, the three exact costs are h+6, 3h and h+3. Ordinary double
    // pricing misses the last improvement next to the large potentials.
    let h = (1u64 << 54) as f64;
    let costs = [h, 4., 2., h, h, 1.];
    let solve = |max_pivots| emd(&[1.; 3], &[2., 1.], &costs, &EmdOptions { max_pivots });
    assert_eq!(
        solve(1).unwrap_err(),
        transport_oracle::OtError::IterationLimit
    );
    let exact = solve(2).unwrap();
    assert_eq!(exact.pivots, 2);
    assert_eq!(exact.plan, [1., 0., 1., 0., 0., 1.]);
    assert_eq!(exact.plan, solve(0).unwrap().plan);
}
