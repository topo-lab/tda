pub fn uniform(n: usize) -> Vec<f64> {
    let mut s = n as u64 + 9;
    let mut next = || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s >> 11) as f64 / (1u64 << 53) as f64
    };
    (0..n)
        .flat_map(|_| [next(), next(), next(), 0.002 * next()])
        .collect()
}

/// The input of size `n` (4 to 64) and family `family` (0 to 4).
pub fn input(n: usize, family: usize) -> Vec<f64> {
    let mut c = uniform(n);
    for i in 0..n {
        match family {
            1 => {
                // Exactly cospherical integer cube corners, including repeats.
                c[4 * i] = (i & 1) as f64;
                c[4 * i + 1] = ((i >> 1) & 1) as f64;
                c[4 * i + 2] = ((i >> 2) & 1) as f64;
                c[4 * i + 3] = 0.0;
            }
            2 => c[4 * i + 2] = 0.0,
            3 if i % 3 == 0 && i > 0 => {
                for d in 0..3 {
                    c[4 * i + d] = c[4 * (i - 1) + d];
                }
            }
            4 => {
                c[4 * i + 1] = 0.0;
                c[4 * i + 2] = 0.0;
            }
            _ => {}
        }
    }
    c
}

/// Every input of the snapshot.
#[allow(dead_code)]
pub fn alpha_inputs() -> Vec<Vec<f64>> {
    (4..=64)
        .flat_map(|n| (0..5).map(move |family| input(n, family)))
        .collect()
}

pub fn snapshot() -> String {
    use std::fmt::Write;
    use topolab_tda::triangulation::{regular_triangulation_3d, Options3};
    let mut out = String::new();
    for n in 4..=64 {
        for family in 0..5 {
            let c = input(n, family);
            for deterministic_order in [false, true] {
                let r = regular_triangulation_3d(
                    &c,
                    Options3 {
                        require_non_negative_weights: true,
                        deterministic_order,
                    },
                )
                .unwrap();
                writeln!(
                    out,
                    "{n} {family} {deterministic_order}: {:?} {:?}",
                    r.tets, r.hidden
                )
                .unwrap();
            }
            let f = topolab_tda::alpha::weighted::weighted_alpha_filtration(&c).unwrap();
            let bits = f
                .values
                .map(|v| v.into_iter().map(f64::to_bits).collect::<Vec<_>>());
            writeln!(
                out,
                "alpha: {} {:?} {:?} {:?}",
                f.dimension, f.simplices, bits, f.facets
            )
            .unwrap();
        }
    }
    out
}

/// FNV-1a 64 of [`snapshot`], with the tetrahedra in the order in which they
/// are returned.
#[allow(dead_code)]
pub fn order_digest() -> u64 {
    snapshot().bytes().fold(0xcbf2_9ce4_8422_2325, |h, b| {
        (h ^ u64::from(b)).wrapping_mul(0x0000_0100_0000_01b3)
    })
}
