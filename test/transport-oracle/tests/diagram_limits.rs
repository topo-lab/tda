//! Fault-injection build of the same pinned sources. Only this executable
//! can supply an explicit pivot option at the diagonal solver's constructor.
//! The ordinary oracle and production builds keep the derived default.
#[path = "../lib.rs"]
mod bundled;
pub(crate) use bundled::certificate;
pub use bundled::{emd, persistence, util, OtError};
use std::cell::Cell;

thread_local! {
    static OPTIONS: Cell<(usize,usize)> = const { Cell::new((0,0)) };
}

impl emd::EmdOptions {
    // In this test crate the inherent constructor takes precedence over
    // Default::default(). Forward the usual value on every other test thread.
    fn default() -> Self {
        OPTIONS.with(|options| {
            let (budget, calls) = options.get();
            options.set((budget, calls + 1));
            if budget == 0 {
                return Default::default();
            }
            Self { max_pivots: budget }
        })
    }
}

#[test]
fn solver_refusal_reaches_both_wasserstein_calls() {
    // Two disjoint bars, each present in both diagrams. In the optimum
    // both identities have unit flow. The initial diagonal basis has
    // neither. Each pivot introduces only one new arc.
    for (scale, order, calls) in [(1., 1., 1), (1e-200, 2., 2)] {
        let x = [0., scale, 2. * scale, 3. * scale];
        let run = || persistence::wasserstein(&x, &x, order, f64::INFINITY);
        let initial = run().unwrap();
        assert_eq!(initial.distance, 0.);
        if order == 1. {
            let mut pairs = initial.matching;
            pairs.sort_unstable();
            assert_eq!(pairs, [(Some(0), Some(0)), (Some(1), Some(1))]);
        } else {
            // Squared diagonal costs round to zero. No pivot can improve
            // that plan. The second solve checks equality at order one.
            assert_eq!(scale * scale, 0.);
            assert!(scale * 0.5 > 0.);
        }
        OPTIONS.set((1, 0));
        let limited = run();
        assert_eq!(OPTIONS.replace((0, 0)), (1, calls));
        assert!(matches!(limited, Err(OtError::IterationLimit)));
        assert_eq!(run().unwrap().distance, 0.);
    }
}
