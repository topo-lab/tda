//! Writes the corpus for `emscripten/musl_eval.c` and turns its results into
//! the fixtures (`emscripten/record.sh` runs both steps). Both C-side files
//! are on the branch `archive/cpp` since 2026-10-16
//! (`archive/cpp:rust/musl-math-oracle/emscripten/`); re-recording needs a
//! checkout of it.
//!
//!   record corpus <dir>   writes <dir>/<name>.args: the edge cases, then each
//!                         random range, f64 little-endian, arity per case
//!   record fixtures <dir> reads <dir>/<name>.musl (one u64 per case, same
//!                         order) and <dir>/provenance.txt, writes fixtures/

use musl_math_oracle::{canonical, edges, fnv1a, random_args, ranges, Func, CHUNK, RANGE_CASES};
use std::fmt::Write as _;
use std::fs;
use std::path::Path;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let (mode, dir) = match args.as_slice() {
        [_, mode, dir] => (mode.as_str(), Path::new(dir)),
        _ => panic!("usage: record corpus|fixtures <dir>"),
    };
    match mode {
        "corpus" => corpus(dir),
        "fixtures" => fixtures(dir),
        _ => panic!("unknown mode {mode}"),
    }
}

fn all_args(func: Func) -> (Vec<f64>, Vec<Vec<f64>>) {
    let e = edges(func);
    let r = (0..ranges(func).len())
        .map(|r| random_args(func, r))
        .collect();
    (e, r)
}

fn corpus(dir: &Path) {
    fs::create_dir_all(dir).unwrap();
    for func in Func::ALL {
        let (e, r) = all_args(func);
        let mut bytes = Vec::new();
        for v in e.iter().chain(r.iter().flatten()) {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        fs::write(dir.join(format!("{}.args", func.name())), bytes).unwrap();
        println!(
            "{}: {} edge cases, {} random cases",
            func.name(),
            e.len() / func.arity(),
            r.len() * RANGE_CASES
        );
    }
}

fn fmt_case(func: Func, case: &[f64], result: u64) -> String {
    let args: Vec<String> = case
        .iter()
        .map(|a| format!("0x{:016x} ({a:?})", a.to_bits()))
        .collect();
    format!(
        "{} {} -> 0x{result:016x} ({:?})",
        func.name(),
        args.join(" "),
        f64::from_bits(result)
    )
}

fn fixtures(dir: &Path) {
    let out = Path::new(env!("CARGO_MANIFEST_DIR")).join("fixtures");
    fs::create_dir_all(&out).unwrap();
    let provenance = fs::read_to_string(dir.join("provenance.txt")).unwrap();
    let mut random = String::new();
    let mut sample = String::new();
    for text in [&mut random, &mut sample] {
        for line in provenance.lines() {
            writeln!(text, "# {line}").unwrap();
        }
    }
    writeln!(random, "# range <func> <index> <generators>; chunk <func> <range> <chunk> <FNV-1a 64 of {CHUNK} results>").unwrap();
    writeln!(sample, "# every 97th edge case and the first 4 cases of each random range: arguments -> musl's result").unwrap();
    for func in Func::ALL {
        let a = func.arity();
        let (e, r) = all_args(func);
        let raw = fs::read(dir.join(format!("{}.musl", func.name()))).unwrap();
        let results: Vec<u64> = raw
            .chunks_exact(8)
            .map(|w| canonical(f64::from_bits(u64::from_le_bytes(w.try_into().unwrap()))))
            .collect();
        let n_edges = e.len() / a;
        assert_eq!(
            results.len(),
            n_edges + r.len() * RANGE_CASES,
            "{}: result count",
            func.name()
        );
        let mut bin = Vec::new();
        for &b in &results[..n_edges] {
            bin.extend_from_slice(&b.to_le_bytes());
        }
        fs::write(out.join(format!("{}.edges.bin", func.name())), bin).unwrap();
        for (i, case) in e.chunks_exact(a).enumerate().step_by(97) {
            writeln!(sample, "{}", fmt_case(func, case, results[i])).unwrap();
        }
        for (ri, range) in ranges(func).iter().enumerate() {
            writeln!(random, "range {} {ri} {}", func.name(), range.describe()).unwrap();
            let base = n_edges + ri * RANGE_CASES;
            let res = &results[base..base + RANGE_CASES];
            for (c, chunk) in res.chunks(CHUNK).enumerate() {
                writeln!(
                    random,
                    "chunk {} {ri} {c} {:016x}",
                    func.name(),
                    fnv1a(chunk)
                )
                .unwrap();
            }
            for (i, case) in r[ri].chunks_exact(a).take(4).enumerate() {
                writeln!(sample, "{}", fmt_case(func, case, res[i])).unwrap();
            }
        }
        println!(
            "{}: {} edge cases, {} random cases",
            func.name(),
            n_edges,
            r.len() * RANGE_CASES
        );
    }
    fs::write(out.join("random.txt"), random).unwrap();
    fs::write(out.join("sample.txt"), sample).unwrap();
}
