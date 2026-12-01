//! Native timings of the interval approximation and the CL(4) decomposition
//! on Rips thinning ladders of seeded noisy circles (every other point kept),
//! the same clouds as `benchmarks/benchmark_ladder.mjs` (same LCG).
//!
//!     cargo run --release -p topolab-tda --example ladder_bench
use std::time::Instant;
use topolab_tda::ladder::{decompose_cl4, interval_approximation, rips_thinning_ladder, Field};

fn noisy_circle(count: usize, seed: u64) -> Vec<f64> {
    let mut s = seed;
    let mut r = || {
        s = (s * 9301 + 49297) % 233280;
        s as f64 / 233280.0
    };
    let mut pts = Vec::with_capacity(2 * count);
    for i in 0..count {
        let t = 2.0 * std::f64::consts::PI * i as f64 / count as f64;
        let (dx, dy) = (0.08 * (r() - 0.5), 0.08 * (r() - 0.5));
        pts.push(t.cos() + dx);
        pts.push(t.sin() + dy);
    }
    pts
}

fn main() {
    let f = Field::new(2).unwrap();
    for (count, rmax) in [(60usize, 1.2f64), (120, 1.2), (200, 0.6), (300, 0.45)] {
        let pts = noisy_circle(count, 11);
        let keep: Vec<bool> = (0..count).map(|i| i % 2 == 0).collect();
        for n in [4usize, 6, 8, 12, 16] {
            let th: Vec<f64> = (1..=n).map(|i| rmax * i as f64 / n as f64).collect();
            let lf = rips_thinning_ladder(&pts, 2, &keep, &th, 2).unwrap();
            let t = Instant::now();
            let a = interval_approximation(&lf, 1, f).unwrap();
            let ms = t.elapsed().as_secs_f64() * 1e3;
            let z = n * (n + 1) / 2;
            println!(
                "circle_{count:<4} approx CL({n:2}) simplices {:7} zigzags {z:3} {ms:10.1} ms ({:.3} ms/zigzag) neg={}",
                lf.len(),
                ms / z as f64,
                a.has_negative()
            );
        }
        let th: Vec<f64> = [0.25, 0.5, 0.75, 1.0].iter().map(|x| x * rmax).collect();
        let lf = rips_thinning_ladder(&pts, 2, &keep, &th, 2).unwrap();
        let t = Instant::now();
        let d = decompose_cl4(&lf, 1, f).unwrap();
        let ms = t.elapsed().as_secs_f64() * 1e3;
        println!(
            "circle_{count:<4} decomposeCL4 simplices {:7} zigzags  76 {ms:10.1} ms ({:.3} ms/zigzag) interval-decomposable={}",
            lf.len(),
            ms / 76.0,
            d.is_interval_decomposable()
        );
    }
}
