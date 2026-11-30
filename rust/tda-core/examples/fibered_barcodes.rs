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
//!
//! `XBINS` and `YBINS` (environment, default 0: none) coarsen the module
//! first, onto RIVET's grids of that many bins over the range of the
//! function values and over `[0, largest distance]`; as in RIVET, an axis
//! whose bifiltration has at most that many distinct grades is left as it
//! is.

use std::io::Read;
use topolab_tda::two_parameter::{function_rips_presentation_matrix, uniform_grid, Line};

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
    let bins = |name: &str| -> usize {
        std::env::var(name)
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(0)
    };
    let (xbins, ybins) = (bins("XBINS"), bins("YBINS"));
    let distinct = |v: &[f64]| {
        let mut v = v.to_vec();
        v.sort_by(f64::total_cmp);
        v.dedup();
        v.len()
    };
    let (nfx, ndy) = (distinct(&function), distinct(&matrix));
    let grid = |lo: f64, hi: f64, bins: usize, values: usize| {
        if bins == 0 || values <= bins {
            Vec::new()
        } else {
            uniform_grid(lo, hi, bins).expect("grid")
        }
    };
    let fmin = function.iter().copied().fold(f64::INFINITY, f64::min);
    let fmax = function.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let dmax = matrix.iter().copied().fold(0.0, f64::max);
    let p = p
        .coarsen(&grid(fmin, fmax, xbins, nfx), &grid(0.0, dmax, ybins, ndy))
        .expect("coarsen");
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
