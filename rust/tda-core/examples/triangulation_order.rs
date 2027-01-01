//! Native full-wrapper benchmark of BRIO rounds against the spatial order; no benchmark-only public API.
//! Run with `cargo run -p topolab-tda --release --example triangulation_order`.
//! `--check-only` compares outputs without collecting timings.
use std::hint::black_box;
use std::process::Command;
use std::time::{Duration, Instant, SystemTime};
use topolab_tda::Error;
// The module below reads `crate::geometry::exact_int` (its integer fallback).
#[allow(unused_imports)]
use topolab_tda::geometry;

// And these of the crate's own modules.
#[allow(dead_code)]
#[path = "../src/grow.rs"]
mod grow;
#[allow(dead_code)]
#[path = "../src/lanes.rs"]
mod lanes;
#[allow(dead_code)]
#[path = "../src/sort.rs"]
mod sort;
#[allow(dead_code, unused_imports)]
#[path = "../src/triangulation/mod.rs"]
mod triangulation;
use triangulation::{regular_triangulation_3d_with_order, InsertionOrder, Options3};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}
fn uniform(n: usize, weighted: bool) -> Vec<f64> {
    // Same xorshift, seeds and arithmetic as the removed Geogram benchmark.
    let mut rng = Rng(n as u64 + if weighted { 9 } else { 7 });
    (0..n)
        .flat_map(|_| {
            let x = rng.next();
            let y = rng.next();
            let z = rng.next();
            let w = (if weighted { 0.002 } else { 0.0 }) * rng.next();
            [x, y, z, w]
        })
        .collect()
}
fn grid() -> Vec<f64> {
    let mut out = Vec::new();
    for x in 0..22 {
        for y in 0..22 {
            for z in 0..22 {
                out.extend_from_slice(&[x as f64, y as f64, z as f64, 0.0]);
            }
        }
    }
    out
}
fn cells(mut c: Vec<[u32; 4]>) -> Vec<[u32; 4]> {
    for t in &mut c {
        t.sort_unstable();
    }
    c.sort_unstable();
    c
}
fn uptime() -> (f64, String) {
    let out = Command::new("uptime").output().expect("uptime");
    assert!(out.status.success());
    let line = String::from_utf8(out.stdout).unwrap();
    let value = line
        .split_once("load averages:")
        .or_else(|| line.split_once("load average:"))
        .expect("uptime load averages")
        .1
        .split_whitespace()
        .next()
        .unwrap()
        .trim_end_matches(',')
        .parse()
        .expect("one-minute load");
    (value, line.trim().to_string())
}
fn wait_for_quiet() -> bool {
    let start = Instant::now();
    let mut consecutive = 0;
    loop {
        let (load, line) = uptime();
        eprintln!("{:?}: {line}", SystemTime::now());
        consecutive = if load < 6.0 { consecutive + 1 } else { 0 };
        if consecutive == 3 {
            return true;
        }
        if start.elapsed() >= Duration::from_secs(7200) {
            return false;
        }
        std::thread::sleep(Duration::from_secs(120));
    }
}
fn median(v: &mut [f64]) -> f64 {
    v.sort_unstable_by(f64::total_cmp);
    v[v.len() / 2]
}
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let check_only = args.iter().any(|s| s == "--check-only");
    assert!(args.iter().all(|s| s == "--check-only"));
    let mut cases = Vec::new();
    for n in [10, 300, 10_000, 100_000] {
        cases.push(("uniform", uniform(n, false)));
        cases.push(("uniform weighted", uniform(n, true)));
    }
    cases.push(("integer grid 22^3", grid()));
    let paths = [false, true]; // input-index and Morton perturbation priorities
    for (name, c) in &cases {
        for det in paths {
            let opts = Options3 {
                require_non_negative_weights: true,
                deterministic_order: det,
            };
            let a = regular_triangulation_3d_with_order(c, opts, InsertionOrder::Spatial).unwrap();
            let b = regular_triangulation_3d_with_order(c, opts, InsertionOrder::Brio).unwrap();
            assert_eq!(a.hidden, b.hidden, "{name}, det={det}");
            assert_eq!(cells(a.tets), cells(b.tets), "{name}, det={det}");
            eprintln!("equal: {name}, n={}, det={det}", c.len() / 4);
        }
    }
    if check_only {
        return;
    }
    if !wait_for_quiet() {
        println!("not measured: no three consecutive one-minute loads below 6 within two hours");
        return;
    }
    let mut output =
        String::from("input\tn\tmorton_priority\treps\tspatial_ms\tbrio_ms\tbrio/spatial\tload1\n");
    for (name, c) in &cases {
        for det in paths {
            let opts = Options3 {
                require_non_negative_weights: true,
                deterministic_order: det,
            };
            let call = |order| {
                black_box(regular_triangulation_3d_with_order(black_box(c), opts, order).unwrap());
            };
            let start = Instant::now();
            call(InsertionOrder::Spatial);
            let reps = (0.020 / start.elapsed().as_secs_f64()).clamp(1.0, 10_000.0) as usize;
            let mut times = [Vec::new(), Vec::new()];
            for round in 0..11 {
                for side in 0..2 {
                    let which = (round + side) % 2;
                    let order = [InsertionOrder::Spatial, InsertionOrder::Brio][which];
                    let start = Instant::now();
                    for _ in 0..reps {
                        call(order);
                    }
                    times[which].push(start.elapsed().as_secs_f64() * 1000.0 / reps as f64);
                }
            }
            let (load, line) = uptime();
            eprintln!("{:?}: {line}", SystemTime::now());
            if load >= 6.0 {
                println!("not measured: load exceeded the quiet threshold during the run; collected timings discarded");
                return;
            }
            let a = median(&mut times[0]);
            let b = median(&mut times[1]);
            output.push_str(&format!(
                "{name}\t{}\t{det}\t{reps}\t{a:.6}\t{b:.6}\t{:.4}\t{load:.2}\n",
                c.len() / 4,
                b / a
            ));
        }
    }
    print!("{output}");
}
