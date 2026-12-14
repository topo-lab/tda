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
