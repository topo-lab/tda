use tda_ladder::cl4::decompose;
use tda_ladder::complex::{LadderFiltration, NEVER};
use tda_ladder::models::{clique_ladder, random_ladder};
use tda_ladder::rng::SplitMix64;
use tda_ladder::Field;

/// Clique model with the 4 thresholds drawn from the edge values (both rows).
fn clique_values(rng: &mut SplitMix64, m: usize, n: usize) -> LadderFiltration {
    let mut low = vec![];
    let mut up = vec![];
    for _a in 0..m {
        for _b in _a + 1..m {
            let t = rng.next_f64();
            let tt = rng.next_f64();
            low.push(t);
            up.push(t * tt);
        }
    }
    let mut vals: Vec<f64> = low.iter().chain(&up).copied().collect();
    vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mut th = vec![];
    while th.len() < n {
        let v = vals[rng.below(vals.len() as u64) as usize];
        if !th.contains(&v) {
            th.push(v);
        }
    }
    th.sort_by(|a, b| a.partial_cmp(b).unwrap());
    // flag complex up to triangles
    let mut simplices: Vec<Vec<u32>> = (0..m as u32).map(|v| vec![v]).collect();
    let mut fl = vec![0.0; m];
    let mut fu = vec![0.0; m];
    let e = |a: usize, b: usize| {
        let (a, b) = if a < b { (a, b) } else { (b, a) };
        let mut k = 0;
        for x in 0..a {
            k += m - 1 - x;
        }
        k + (b - a - 1)
    };
    for a in 0..m {
        for b in a + 1..m {
            simplices.push(vec![a as u32, b as u32]);
            fl.push(low[e(a, b)]);
            fu.push(up[e(a, b)]);
        }
    }
    for a in 0..m {
        for b in a + 1..m {
            for c in b + 1..m {
                simplices.push(vec![a as u32, b as u32, c as u32]);
                fl.push(low[e(a, b)].max(low[e(a, c)]).max(low[e(b, c)]));
                fu.push(up[e(a, b)].max(up[e(a, c)]).max(up[e(b, c)]));
            }
        }
    }
    let col = |v: f64| {
        th.iter()
            .position(|&t| v <= t)
            .map_or(NEVER, |i| i as u32 + 1)
    };
    let lower: Vec<u32> = fl.iter().map(|&v| col(v)).collect();
    let upper: Vec<u32> = fu.iter().map(|&v| col(v)).collect();
    LadderFiltration::from_simplices(n as u32, &simplices, &lower, &upper).unwrap()
}

fn main() {
    let f = Field::new(2).unwrap();
    let mut rng = SplitMix64::new(1);
    for (name, gen) in [
        ("clique i/4", 0),
        ("clique edge-value thresholds", 1),
        ("random_ladder", 2),
    ] {
        for m in [6usize, 8, 10, 14] {
            let (mut tot, mut nonint) = (0, 0);
            let mut kinds = std::collections::BTreeMap::new();
            for _ in 0..400 {
                let lf = match gen {
                    0 => clique_ladder(&mut rng, m, 4, 2),
                    1 => clique_values(&mut rng, m, 4),
                    _ => random_ladder(&mut rng, 4, m, 0.5, 0.4),
                };
                let d = decompose(&lf, 1, f).unwrap();
                if d.multiplicities.iter().all(|&x| x == 0) {
                    continue;
                }
                tot += 1;
                if !d.is_interval_decomposable() {
                    nonint += 1;
                    for k in 55..76 {
                        if d.multiplicities[k] > 0 {
                            *kinds.entry(k - 54).or_insert(0) += 1;
                        }
                    }
                }
            }
            println!("{name:30} m={m:2}: {nonint}/{tot} non-interval; N_k seen: {kinds:?}");
        }
    }
}
