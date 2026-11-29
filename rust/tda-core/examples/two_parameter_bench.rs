//! Timing of the two-parameter engine on a function-Rips bifiltration:
//! `cargo run --release -p tda-core --example two_parameter_bench -- <points>
//! [degree] [threshold] [seed]`. Points on a noisy circle in the plane, the
//! function the distance to the 5th nearest neighbour (a codensity).

use std::time::Instant;
use topolab_tda::two_parameter::{function_rips_points, function_rips_presentation_points, Line};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let n: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(100);
    let degree: u32 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(1);
    let threshold: f64 = args
        .get(3)
        .and_then(|s| s.parse().ok())
        .unwrap_or(f64::INFINITY);
    let mut state: u64 = args.get(4).and_then(|s| s.parse().ok()).unwrap_or(1);
    let mut unit = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    // DIM > 2: uniform points in the unit cube of that dimension instead.
    let dim: usize = std::env::var("DIM")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(2);
    // LEVELS > 0: the function rounded to that many values (grades then tie).
    let levels: usize = std::env::var("LEVELS")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(0);
    let mut points = Vec::with_capacity(dim * n);
    for i in 0..n {
        if dim != 2 {
            for _ in 0..dim {
                points.push(unit());
            }
            continue;
        }
        if i % 5 == 0 {
            points.push(2.4 * unit() - 1.2);
            points.push(2.4 * unit() - 1.2);
        } else {
            let a = std::f64::consts::TAU * unit();
            let r = 1.0 + 0.1 * (unit() - 0.5);
            points.push(r * a.cos());
            points.push(r * a.sin());
        }
    }
    let mut function = Vec::with_capacity(n);
    for i in 0..n {
        let mut d: Vec<f64> = (0..n)
            .map(|j| {
                (0..dim)
                    .map(|c| (points[dim * i + c] - points[dim * j + c]).powi(2))
                    .sum::<f64>()
                    .sqrt()
            })
            .collect();
        d.sort_by(f64::total_cmp);
        function.push(d[5.min(n - 1)]);
    }
    if levels > 0 {
        let top = function.iter().cloned().fold(0.0, f64::max);
        for v in &mut function {
            *v = (*v / top * levels as f64).ceil();
        }
    }

    // DEGREE_RIPS=1: the degree-Rips bifiltration instead (no function).
    if std::env::var("DEGREE_RIPS").is_ok() {
        let t = Instant::now();
        let mut complex = topolab_tda::complex::Complex::flag_from_points(
            &points,
            dim,
            threshold,
            degree as usize + 1,
        )
        .unwrap();
        let b = topolab_tda::two_parameter::degree_rips(&mut complex).unwrap();
        let build = t.elapsed();
        let f = b.firep(degree);
        let t = Instant::now();
        let p = topolab_tda::two_parameter::minimal_presentation(&f).unwrap();
        println!(
            "degree-Rips n={n} degree={degree} cells={} high={} mid={} build={build:.3?} \
             presentation={:.3?} gens={} rels={}",
            b.len(),
            f.high.len(),
            f.low.len(),
            t.elapsed(),
            p.num_generators(),
            p.num_relations()
        );
        return;
    }
    if let Ok(path) = std::env::var("POINTS") {
        use std::io::Write;
        let mut w = std::io::BufWriter::new(std::fs::File::create(&path).unwrap());
        for i in 0..n {
            for c in 0..dim {
                write!(w, "{:?} ", points[dim * i + c]).unwrap();
            }
            writeln!(w, "{:?}", function[i]).unwrap();
        }
    }
    let full = std::env::var("FULL").is_ok() || std::env::var("SCC").is_ok();
    let mut counts = [0usize; 4];
    let mut build = std::time::Duration::ZERO;
    let p = if full {
        let t = Instant::now();
        let b =
            function_rips_points(&points, dim, &function, threshold, degree as usize + 1).unwrap();
        build = t.elapsed();
        for &d in b.dims() {
            counts[d as usize] += 1;
        }
        // SCC=path: the chain complex around `degree` in scc2020 format (the
        // input of mpfree and 2pac), then exit.
        if let Ok(path) = std::env::var("SCC") {
            use std::io::Write;
            let f = b.firep(degree);
            let mut w = std::io::BufWriter::new(std::fs::File::create(&path).unwrap());
            writeln!(
                w,
                "scc2020\n2\n{} {} {}",
                f.high.len(),
                f.low.len(),
                f.low_rank
            )
            .unwrap();
            for m in [&f.high, &f.low] {
                for j in 0..m.len() {
                    write!(w, "{:?} {:?} ;", m.grades[j][0], m.grades[j][1]).unwrap();
                    let mut rows = m.column(j).to_vec();
                    rows.sort_unstable();
                    for r in rows {
                        write!(w, " {r}").unwrap();
                    }
                    writeln!(w).unwrap();
                }
            }
            // The grades of the lowest module: the vertices (or nothing).
            let below = degree.checked_sub(1);
            for (k, &d) in b.dims().iter().enumerate() {
                if Some(u32::from(d)) == below {
                    writeln!(w, "{:?} {:?}", b.grades()[k][0], b.grades()[k][1]).unwrap();
                }
            }
            return;
        }

        let t = Instant::now();
        let p = b.minimal_presentation(degree).unwrap();
        (p, t.elapsed())
    } else {
        let t = Instant::now();
        let p =
            function_rips_presentation_points(&points, dim, &function, threshold, degree).unwrap();
        (p, t.elapsed())
    };
    let (p, present) = p;
    // BETTI=path: the grades of the generators, then of the relations.
    if let Ok(path) = std::env::var("BETTI") {
        use std::io::Write;
        let mut w = std::io::BufWriter::new(std::fs::File::create(&path).unwrap());
        for (tag, grades) in [("g", p.generator_grades()), ("r", p.relation_grades())] {
            for g in grades {
                writeln!(w, "{tag} {:?} {:?}", g[0], g[1]).unwrap();
            }
        }
    }
    let t = Instant::now();
    let betti = p.betti();
    let h = p.hilbert_function();
    let invariants = t.elapsed();
    let t = Instant::now();
    let mut bars = 0;
    let slices = 200;
    for k in 0..slices {
        let line = Line::from_angle([0.0, 0.0], 1.0 + 88.0 * k as f64 / slices as f64).unwrap();
        bars += p.slice(&line).len();
    }
    let slice = t.elapsed() / slices;
    println!(
        "n={n} degree={degree} cells={:?} build={build:.3?} presentation={present:.3?} \
         gens={} rels={} xi2={} hilbert={}x{} invariants={invariants:.3?} slice={slice:.3?} bars/slice={}",
        &counts[..degree as usize + 2],
        p.num_generators(),
        p.num_relations(),
        betti.b2.len(),
        h.xs.len(),
        h.ys.len(),
        bars / slices as usize
    );
}
