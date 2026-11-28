//! Barcodes along lines from the augmented arrangement, for comparisons
//! with other programs (`benchmarks/two_parameter/rivet_fibered.py`):
//! `cargo run --release -p tda-core --example fibered_barcodes < input`.
//!
//! The input is whitespace-separated numbers: `n degree`, then the `n`
//! function values, then the `n x n` distance matrix, then `m`, then `m`
//! lines `px py dx dy` (a point and a direction). For each line the output
//! is one text line of `birth death` pairs (`inf` for a death that never
//! comes), from the arrangement; the program stops with an error if the
//! reduction along the line ([`Presentation::slice`]) disagrees.

use std::io::Read;
use tda_core::two_parameter::{function_rips_presentation_matrix, Line};

fn main() {
    let mut text = String::new();
    std::io::stdin()
        .read_to_string(&mut text)
        .expect("read stdin");
    let mut numbers = text.split_whitespace().map(|t| {
        t.parse::<f64>()
            .unwrap_or_else(|_| panic!("not a number: {t}"))
    });
    let mut next = || numbers.next().expect("more numbers");
    let n = next() as usize;
    let degree = next() as u32;
    let function: Vec<f64> = (0..n).map(|_| next()).collect();
    let matrix: Vec<f64> = (0..n * n).map(|_| next()).collect();
    let p = function_rips_presentation_matrix(&matrix, n, &function, f64::INFINITY, degree)
        .expect("presentation");
    let a = p.arrangement().expect("arrangement");
    eprintln!(
        "{} generators, {} relations, {:?}",
        p.num_generators(),
        p.num_relations(),
        a.stats()
    );
    let m = next() as usize;
    for _ in 0..m {
        let line = Line::new([next(), next()], [next(), next()]).expect("line");
        let bars = a.barcode(&line);
        assert_eq!(
            bars,
            p.slice(&line),
            "arrangement and reduction differ on {line:?}"
        );
        let text: Vec<String> = bars
            .iter()
            .map(|b| {
                if b[1] == f64::INFINITY {
                    format!("{} inf", b[0])
                } else {
                    format!("{} {}", b[0], b[1])
                }
            })
            .collect();
        println!("{}", text.join(" "));
    }
}
