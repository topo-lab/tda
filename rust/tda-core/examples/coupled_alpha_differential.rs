//! Differential driver for the coupled alpha port against the C++ builder it
//! replaces, compiled with Emscripten (binary128 `long double`) and run under
//! Node. Used by `archive/cpp:test/native/coupled_alpha_oracle/run.sh`, which
//! with the Emscripten drivers it pairs with is on the branch `archive/cpp`
//! since 2026-10-16 (`archive/cpp:test/native/coupled_alpha_oracle/`); the
//! ops-* modes need a checkout of it. Not part of CI (it needs Emscripten and
//! minutes of CPU). Main keeps samples of its runs as fixtures
//! (`tests/fixtures/coupled_alpha/`).
//!
//! ```text
//! coupled_alpha_differential ops-gen <ops.bin> <per-op> <seed>
//! coupled_alpha_differential ops-check <ops.bin> <oracle-results.bin>
//! coupled_alpha_differential ops-sample <ops.bin> <oracle-results.bin> <out.txt> <per-class>
//! coupled_alpha_differential complex <corpus.bin> <out.bin>
//! coupled_alpha_differential compare <corpus.bin> <a.out> <b.out>
//! coupled_alpha_differential complex-sample <corpus.bin> <oracle.out> <out.txt> <count>
//! coupled_alpha_differential corpus <corpus.bin> <records> <seed>
//! ```
//!
//! * `ops-gen` writes operand records (`u8` op, two little-endian `u128`
//!   binary128 bit patterns) for every operation the port uses; the oracle
//!   (`ops_driver.c`) writes one `u128` result per record; `ops-check`
//!   recomputes each with `tda_core::coupled_alpha::binary128` and counts
//!   the results that differ in any bit, per operation and operand class;
//!   `ops-sample` keeps the first records of each class with their oracle
//!   results as text (tests/fixtures/coupled_alpha/binary128_ops.txt).
//! * `complex` runs the port on a corpus in the C++ driver's format (`u32 n`,
//!   `u32 max_dim`, `f64 cutoff`, `2n f64` coordinates, `n u8` colours per
//!   record) and writes its output format (`i32` status; then `u32` count and
//!   `count × (u32 vertex mask, f64 value)`, or `u32` length and the
//!   message); `compare` compares two outputs record by record, bit for bit;
//!   `complex-sample` keeps the first records with a hash of the oracle's
//!   output (tests/fixtures/coupled_alpha/differential.txt).
//! * `corpus` writes a seeded random corpus: uniform, scaled and translated,
//!   integer grids, near-collinear, near-cocircular, near-duplicate,
//!   parallel rows, clusters with far points, and huge coordinates.

use std::collections::BTreeMap;
use std::fs;
use std::process::ExitCode;

use tda_core::coupled_alpha::binary128::F128;
use tda_core::coupled_alpha::{coupled_alpha_complex_2d, CoupledAlphaError};

// ---- operations -------------------------------------------------------------

const OPS: [&str; 11] = [
    "add", "sub", "mul", "div", "sqrt", "hypot", "from_f64", "to_f64", "compare", "fabs",
    "isfinite",
];

const SIGN: u128 = 1 << 127;
const BIAS: u128 = 16383;

fn apply(op: u8, a: u128, b: u128) -> u128 {
    let (x, y) = (F128::from_bits(a), F128::from_bits(b));
    match op {
        0 => (x + y).to_bits(),
        1 => (x - y).to_bits(),
        2 => (x * y).to_bits(),
        3 => (x / y).to_bits(),
        4 => x.sqrt().to_bits(),
        5 => x.hypot(y).to_bits(),
        6 => F128::from_f64(f64::from_bits(a as u64)).to_bits(),
        7 => u128::from(x.to_f64().to_bits()),
        8 => {
            u128::from(x.lt(y))
                | u128::from(x.equals(y)) << 1
                | u128::from(x.gt(y)) << 2
                | u128::from(x.lt(y) || x.equals(y)) << 3
                | u128::from(x.ge(y)) << 4
                | u128::from(x.compare(y).is_none()) << 5
        }
        9 => x.abs().to_bits(),
        10 => u128::from(x.is_finite()),
        _ => unreachable!(),
    }
}

/// splitmix64.
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
    fn wide(&mut self) -> u128 {
        u128::from(self.next()) << 64 | u128::from(self.next())
    }
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}

const SIG_MASK: u128 = (1 << 112) - 1;

fn pack(sign: bool, exp: u128, sig: u128) -> u128 {
    (u128::from(sign) << 127) | (exp << 112) | (sig & SIG_MASK)
}

/// A significand with only its top `k` bits random (k in 0..=112).
fn short_sig(r: &mut Rng, k: u32) -> u128 {
    if k == 0 {
        0
    } else {
        (r.wide() & SIG_MASK) >> (112 - k) << (112 - k)
    }
}

const SPECIALS: [u128; 18] = [
    0,
    SIGN,
    0x7fff << 112,
    SIGN | 0x7fff << 112,
    0x7fff_8000_0000_0000_0000_0000_0000_0000, // quiet NaN
    0xffff_8000_0000_0000_0000_0000_0000_0001, // negative quiet NaN with payload
    0x7fff_0000_0000_0000_0000_0000_0000_0001, // signalling NaN
    0x7fff_4000_0000_0000_0000_0000_dead_beef,
    1,                                         // smallest subnormal
    SIG_MASK,                                  // largest subnormal
    1 << 112,                                  // smallest normal
    0x7ffe_ffff_ffff_ffff_ffff_ffff_ffff_ffff, // largest finite
    BIAS << 112,                               // 1
    SIGN | BIAS << 112,                        // -1
    (BIAS + 1) << 112,                         // 2
    (BIAS - 1) << 112,                         // 0.5
    0x3fff_0000_0000_0000_0000_0000_0000_0001, // 1 + ulp
    0x3ffe_ffff_ffff_ffff_ffff_ffff_ffff_ffff, // 1 - ulp/2
];

/// One operand of a class; returns the class name for the report.
fn operand(r: &mut Rng, class: u64, exp_lo: u128, exp_hi: u128) -> u128 {
    let sign = r.below(2) == 1;
    match class {
        0 => r.wide(),                                              // any bit pattern
        1 => pack(sign, 1 + u128::from(r.below(0x7ffe)), r.wide()), // any finite normal
        2 => pack(
            sign,
            exp_lo + u128::from(r.below((exp_hi - exp_lo) as u64 + 1)),
            r.wide(),
        ), // moderate
        3 => {
            let k = r.below(113) as u32;
            pack(
                sign,
                exp_lo + u128::from(r.below((exp_hi - exp_lo) as u64 + 1)),
                short_sig(r, k),
            )
        }
        4 => {
            let sig = r.wide() & SIG_MASK;
            pack(sign, 0, sig >> r.below(112)) // subnormal (or zero)
        }
        _ => {
            SPECIALS[r.below(SPECIALS.len() as u64) as usize]
                ^ if r.below(4) == 0 { SIGN } else { 0 }
        }
    }
}

fn exp_of(x: u128) -> u128 {
    (x >> 112) & 0x7fff
}

/// Operand pairs for `op`, with the class name. Classes target rounding
/// ties, cancellation, alignment beyond the significand, subnormal and
/// overflowing results and special values, on top of uniform random input.
fn pair(r: &mut Rng, op: u8) -> (u128, u128, &'static str) {
    let lo = BIAS - 140;
    let hi = BIAS + 140;
    let pick = r.below(100);
    let sign = r.below(2) == 1;
    match op {
        // from_f64: any double bit pattern, subnormal doubles, specials.
        6 => {
            let d = match pick {
                0..=59 => r.next(),
                60..=79 => (r.next() & ((1 << 52) - 1)) >> r.below(52) | (u64::from(sign) << 63),
                80..=89 => [
                    0u64,
                    1 << 63,
                    0x7ff0 << 48,
                    0xfff0 << 48,
                    0x7ff8 << 48,
                    0x7ff0_0000_0000_0001,
                    1,
                    0x000f_ffff_ffff_ffff,
                    0x7fef_ffff_ffff_ffff,
                ][r.below(9) as usize],
                _ => f64::to_bits((r.unit() - 0.5) * 1e6),
            };
            return (
                u128::from(d),
                0,
                ["any", "subnormal", "special", "moderate"][match pick {
                    0..=59 => 0,
                    60..=79 => 1,
                    80..=89 => 2,
                    _ => 3,
                }],
            );
        }
        // to_f64: around the double range's edges, rounding halfway cases.
        7 => {
            let (a, class) = match pick {
                0..=24 => (operand(r, 1, 0, 0), "any normal"),
                25..=39 => (
                    pack(sign, BIAS - 1022 - 60 + u128::from(r.below(64)), r.wide()),
                    "subnormal double",
                ),
                40..=49 => (
                    pack(sign, BIAS + 1023 - 2 + u128::from(r.below(4)), r.wide()),
                    "overflow edge",
                ),
                50..=74 => {
                    // halfway (±1) in the low 60 bits, normal double range.
                    let tail: u128 = match r.below(3) {
                        0 => 1 << 59,
                        1 => (1 << 59) + 1,
                        _ => (1 << 59) - 1,
                    };
                    let sig = (r.wide() & SIG_MASK) >> 60 << 60 | tail;
                    (
                        pack(sign, BIAS - 1022 + u128::from(r.below(2046)), sig),
                        "halfway",
                    )
                }
                75..=89 => {
                    let k = r.below(113) as u32;
                    (
                        pack(
                            sign,
                            BIAS - 1022 - 56 + u128::from(r.below(60)),
                            short_sig(r, k),
                        ),
                        "short subnormal double",
                    )
                }
                90..=94 => (operand(r, 4, 0, 0), "subnormal"),
                _ => (operand(r, 5, 0, 0), "special"),
            };
            return (a, 0, class);
        }
        // sqrt: positives, squares (exact and ±1 ulp), subnormals, specials.
        4 => {
            let (a, class) = match pick {
                0..=29 => (operand(r, 1, 0, 0) & !SIGN, "any positive"),
                30..=49 => (operand(r, 2, lo, hi) & !SIGN, "moderate"),
                50..=69 => {
                    let c = operand(r, 3, BIAS - 2000, BIAS + 2000) & !SIGN;
                    let sq = (F128::from_bits(c) * F128::from_bits(c)).to_bits();
                    (
                        sq.wrapping_add(r.below(3) as u128).wrapping_sub(1),
                        "square ±1 ulp",
                    )
                }
                70..=84 => (operand(r, 4, 0, 0) & !SIGN, "subnormal"),
                85..=92 => (operand(r, 0, 0, 0), "any bits"),
                _ => (operand(r, 5, 0, 0), "special"),
            };
            return (a, 0, class);
        }
        9 | 10 => {
            let class = [0, 1, 4, 5][r.below(4) as usize];
            return (operand(r, class, 0, 0), 0, "mixed");
        }
        _ => {}
    }
    // Binary operations: add, sub, mul, div, hypot, compare.
    match pick {
        0..=14 => (operand(r, 1, 0, 0), operand(r, 1, 0, 0), "any finite"),
        15..=29 => (operand(r, 2, lo, hi), operand(r, 2, lo, hi), "moderate"),
        30..=41 => {
            // Short significands: exact results and rounding ties.
            let k = r.below(113) as u32;
            let a = pack(sign, lo + u128::from(r.below(280)), short_sig(r, k));
            let k2 = if op == 2 {
                (115u32.saturating_sub(k)).min(112)
            } else {
                r.below(113) as u32
            };
            let b = pack(
                r.below(2) == 1,
                lo + u128::from(r.below(280)),
                short_sig(r, k2),
            );
            (a, b, "short significands")
        }
        42..=51 => {
            // b near ±a: cancellation, equality, ulp neighbours.
            let a = operand(r, 2, lo, hi);
            let delta = r.below(5) as u128;
            let b = (if r.below(2) == 0 {
                a.wrapping_add(delta)
            } else {
                a.wrapping_sub(delta)
            }) ^ if r.below(2) == 0 { SIGN } else { 0 };
            (a, b, "near ±a")
        }
        52..=61 => {
            // Exponent difference 0..=130 (alignment, sticky, half ulp).
            let a = operand(r, 2, lo, hi);
            let d = u128::from(r.below(131));
            let e = exp_of(a).saturating_sub(d).max(1);
            let k = r.below(113) as u32;
            let sig = if r.below(2) == 0 {
                r.wide()
            } else {
                short_sig(r, k)
            };
            (a, pack(r.below(2) == 1, e, sig), "exponent gap")
        }
        62..=71 => {
            // Results near or below the subnormal range.
            let ea = u128::from(r.below(BIAS as u64)) + 1;
            let target = match op {
                3 => ea + BIAS - 1 + u128::from(r.below(240)), // a/b around 2^-16382..2^-16622
                _ => (BIAS + u128::from(r.below(240))).saturating_sub(ea + 120), // a*b near 2^-16382
            };
            let eb = target.clamp(1, 0x7ffe);
            let a = pack(sign, ea, r.wide());
            let b = pack(r.below(2) == 1, eb, r.wide());
            match op {
                2 | 3 => (a, b, "subnormal result"),
                _ => {
                    let class = [1, 2, 4][r.below(3) as usize];
                    (
                        operand(r, 4, 0, 0),
                        operand(r, class, lo, hi),
                        "subnormal operand",
                    )
                }
            }
        }
        72..=79 => {
            // Results near overflow.
            let a = pack(sign, 0x7ffe - u128::from(r.below(8)), r.wide());
            let b = match op {
                2 => pack(r.below(2) == 1, BIAS + u128::from(r.below(8)), r.wide()),
                3 => pack(r.below(2) == 1, BIAS - u128::from(r.below(8)), r.wide()),
                _ => pack(sign, 0x7ffe - u128::from(r.below(8)), r.wide()),
            };
            (a, b, "overflow edge")
        }
        80..=84 => (operand(r, 4, 0, 0), operand(r, 4, 0, 0), "both subnormal"),
        85..=91 => {
            let class = [0, 1, 2, 4, 5][r.below(5) as usize];
            (operand(r, 5, 0, 0), operand(r, class, lo, hi), "special")
        }
        92..=95 => {
            if op == 5 {
                // hypot's scaling branches and the 113-exponent shortcut.
                let ea = [
                    BIAS + 8001 + u128::from(r.below(8000)),
                    u128::from(r.below(8380)) + 1,
                    BIAS + u128::from(r.below(200)),
                ][r.below(3) as usize];
                let eb = (ea + u128::from(r.below(240)))
                    .saturating_sub(120)
                    .clamp(1, 0x7ffe);
                (
                    pack(sign, ea, r.wide()),
                    pack(r.below(2) == 1, eb, r.wide()),
                    "hypot ranges",
                )
            } else if op == 0 || op == 1 {
                // A carry out of the significand with a sticky bit: a just
                // below a power of two, b 3 to 12 binades lower, the same
                // effective sign.
                let e = 20 + u128::from(r.below(0x7f00));
                let a = pack(sign, e, SIG_MASK ^ (r.wide() & 0xff));
                let b_sign = if op == 0 { sign } else { !sign };
                // Aligned by d, b's bit d − 2 lands next to the sticky bit
                // that bit 0 makes: the carry's shift must keep both.
                let d = 3 + u128::from(r.below(10));
                let b_sig = r.wide() | 1 << (d - 2) | 1;
                let b = pack(b_sign, e - d, b_sig);
                (a, b, "carry with sticky")
            } else if op == 2 {
                // Subnormal products near a halfway point: one significand
                // 1.1000…0k (k small), the other short, the product 1 to 116
                // binades below the smallest normal.
                let ea = 1 + u128::from(r.below(BIAS as u64));
                let s = u128::from(r.below(116));
                let eb = (2 * BIAS).saturating_sub(ea + BIAS + s).max(1);
                let k = r.below(4) as u32;
                let a_sig = (1u128 << 111) | u128::from(r.below(4)) | (short_sig(r, k) >> 2);
                let kb = r.below(6) as u32;
                let b_sig = short_sig(r, kb);
                (
                    pack(sign, ea, a_sig),
                    pack(r.below(2) == 1, eb, b_sig),
                    "subnormal near halfway",
                )
            } else if op == 3 {
                // Exact quotients and their neighbours: a = b * c with c short.
                let b = operand(r, 2, lo, hi);
                let k = r.below(60) as u32;
                let c = pack(
                    r.below(2) == 1,
                    lo + u128::from(r.below(280)),
                    short_sig(r, k),
                );
                let a = (F128::from_bits(b) * F128::from_bits(c)).to_bits();
                (
                    a.wrapping_add(r.below(3) as u128).wrapping_sub(1),
                    b,
                    "exact quotient ±1 ulp",
                )
            } else {
                (
                    operand(r, 3, lo, hi),
                    operand(r, 3, lo, hi),
                    "short significands",
                )
            }
        }
        _ => (r.wide(), r.wide(), "any bits"),
    }
}

fn read_u128(b: &[u8]) -> u128 {
    u128::from_le_bytes(b[..16].try_into().unwrap())
}

fn ops_gen(path: &str, per_op: usize, seed: u64) {
    let mut r = Rng(seed);
    let mut out = Vec::with_capacity(OPS.len() * per_op * 33);
    let mut classes = Vec::new();
    for op in 0..OPS.len() as u8 {
        for _ in 0..per_op {
            let (a, b, class) = pair(&mut r, op);
            out.push(op);
            out.extend_from_slice(&a.to_le_bytes());
            out.extend_from_slice(&b.to_le_bytes());
            classes.push(class);
        }
    }
    fs::write(path, &out).unwrap();
    let names: Vec<&str> = classes;
    fs::write(format!("{path}.classes"), names.join("\n")).unwrap();
    eprintln!("{} records", out.len() / 33);
}

fn ops_check(path: &str, oracle: &str) -> bool {
    let input = fs::read(path).unwrap();
    let results = fs::read(oracle).unwrap();
    let classes = fs::read_to_string(format!("{path}.classes")).unwrap();
    let classes: Vec<&str> = classes.split('\n').collect();
    let n = input.len() / 33;
    assert_eq!(results.len(), n * 16, "oracle output length");
    let mut table: BTreeMap<(u8, &str), (usize, usize)> = BTreeMap::new();
    let mut shown = 0;
    for k in 0..n {
        let rec = &input[k * 33..k * 33 + 33];
        let (op, a, b) = (rec[0], read_u128(&rec[1..]), read_u128(&rec[17..]));
        let want = read_u128(&results[k * 16..]);
        let got = apply(op, a, b);
        let e = table.entry((op, classes[k])).or_default();
        e.0 += 1;
        if got != want {
            e.1 += 1;
            if shown < 20 {
                shown += 1;
                println!(
                    "MISMATCH {} a={a:032x} b={b:032x} oracle={want:032x} rust={got:032x}",
                    OPS[op as usize]
                );
            }
        }
    }
    let mut ok = true;
    let mut per_op: BTreeMap<u8, (usize, usize)> = BTreeMap::new();
    println!("| operation | operand class | operands | results differing |");
    println!("|---|---|---:|---:|");
    for ((op, class), (count, bad)) in &table {
        println!(
            "| {} | {} | {} | {} |",
            OPS[*op as usize], class, count, bad
        );
        let e = per_op.entry(*op).or_default();
        e.0 += count;
        e.1 += bad;
        ok &= *bad == 0;
    }
    println!();
    println!("| operation | operands | results differing |");
    println!("|---|---:|---:|");
    for (op, (count, bad)) in &per_op {
        println!("| {} | {} | {} |", OPS[*op as usize], count, bad);
    }
    ok
}

/// Writes the first `per_class` records of every (operation, operand class)
/// with the oracle's result, as text: `op a b result`, hexadecimal.
fn ops_sample(path: &str, oracle: &str, out_path: &str, per_class: usize) {
    let input = fs::read(path).unwrap();
    let results = fs::read(oracle).unwrap();
    let classes = fs::read_to_string(format!("{path}.classes")).unwrap();
    let classes: Vec<&str> = classes.split('\n').collect();
    let mut taken: BTreeMap<(u8, &str), usize> = BTreeMap::new();
    let mut out = String::new();
    for k in 0..input.len() / 33 {
        let rec = &input[k * 33..k * 33 + 33];
        let n = taken.entry((rec[0], classes[k])).or_default();
        if *n == per_class {
            continue;
        }
        *n += 1;
        let (a, b, want) = (
            read_u128(&rec[1..]),
            read_u128(&rec[17..]),
            read_u128(&results[k * 16..]),
        );
        out.push_str(&format!(
            "{} {a:032x} {b:032x} {want:032x}\n",
            OPS[rec[0] as usize]
        ));
    }
    fs::write(out_path, out).unwrap();
}

// ---- complexes ----------------------------------------------------------------

struct Record {
    n: usize,
    max_dim: u32,
    cutoff: f64,
    coords: Vec<f64>,
    colors: Vec<f64>,
}

fn read_corpus(path: &str) -> Vec<Record> {
    let data = fs::read(path).unwrap();
    let total = data.len();
    let mut at = 0;
    let mut take = |len: usize| {
        let s = &data[at..at + len];
        at += len;
        s.to_vec()
    };
    let mut records = Vec::new();
    let mut read = 0;
    while read < total {
        let n = u32::from_le_bytes(take(4).try_into().unwrap()) as usize;
        let max_dim = u32::from_le_bytes(take(4).try_into().unwrap());
        let cutoff = f64::from_le_bytes(take(8).try_into().unwrap());
        let coords = (0..2 * n)
            .map(|_| f64::from_le_bytes(take(8).try_into().unwrap()))
            .collect();
        let colors = take(n).iter().map(|&c| f64::from(c)).collect();
        read += 16 + 17 * n;
        records.push(Record {
            n,
            max_dim,
            cutoff,
            coords,
            colors,
        });
    }
    records
}

fn run_complex(corpus: &str, out_path: &str) {
    let mut out = Vec::new();
    let mut simplices = 0usize;
    let records = read_corpus(corpus);
    for rec in &records {
        match coupled_alpha_complex_2d(&rec.coords, &rec.colors, rec.cutoff, rec.max_dim as i32) {
            Ok(s) => {
                out.extend_from_slice(&0i32.to_le_bytes());
                let count = s.values.len();
                simplices += count;
                out.extend_from_slice(&(count as u32).to_le_bytes());
                for k in 0..count {
                    let mask = s.vertices[s.offsets[k] as usize..s.offsets[k + 1] as usize]
                        .iter()
                        .fold(0u32, |m, &v| m | 1 << v);
                    out.extend_from_slice(&mask.to_le_bytes());
                    out.extend_from_slice(&s.values[k].to_le_bytes());
                }
            }
            Err(e) => {
                let status: i32 = match e {
                    CoupledAlphaError::InvalidArgument(_) => 1,
                    CoupledAlphaError::Overflow(_) => 2,
                };
                let m = e.to_string();
                out.extend_from_slice(&status.to_le_bytes());
                out.extend_from_slice(&(m.len() as u32).to_le_bytes());
                out.extend_from_slice(m.as_bytes());
            }
        }
    }
    fs::write(out_path, &out).unwrap();
    eprintln!("{} records, {simplices} simplices", records.len());
}

/// One record of a driver output: the status and the body bytes.
fn split_outputs(data: &[u8], records: usize) -> Vec<(i32, Vec<u8>)> {
    let mut at = 0;
    let mut out = Vec::with_capacity(records);
    for _ in 0..records {
        let status = i32::from_le_bytes(data[at..at + 4].try_into().unwrap());
        let len = u32::from_le_bytes(data[at + 4..at + 8].try_into().unwrap()) as usize;
        let body_len = if status == 0 { len * 12 } else { len };
        out.push((status, data[at + 8..at + 8 + body_len].to_vec()));
        at += 8 + body_len;
    }
    assert_eq!(at, data.len(), "trailing bytes");
    out
}

fn compare(corpus: &str, a: &str, b: &str) -> bool {
    let records = read_corpus(corpus);
    let (da, db) = (fs::read(a).unwrap(), fs::read(b).unwrap());
    let (ra, rb) = (
        split_outputs(&da, records.len()),
        split_outputs(&db, records.len()),
    );
    let (mut same, mut simplices, mut refusals) = (0usize, 0usize, 0usize);
    let mut shown = 0;
    for (k, (x, y)) in ra.iter().zip(&rb).enumerate() {
        if x.0 == 0 {
            simplices += x.1.len() / 12;
        } else {
            refusals += 1;
        }
        if x == y {
            same += 1;
        } else if shown < 10 {
            shown += 1;
            println!(
                "record {k} (n = {}) differs: status {} vs {}, {} vs {} bytes",
                records[k].n,
                x.0,
                y.0,
                x.1.len(),
                y.1.len()
            );
        }
    }
    println!(
        "{same} of {} records identical ({simplices} simplices and {refusals} refusals in the first output)",
        records.len()
    );
    same == records.len()
}

/// FNV-1a, 64 bits.
fn fnv1a(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0xcbf2_9ce4_8422_2325, |h, &b| {
        (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3)
    })
}

/// Writes the first `count` records of a corpus as text with the FNV-1a hash
/// of the oracle's output record (status, length and body bytes):
/// `n max_dim cutoff x y ... colours ... hash`, doubles as hexadecimal bits.
fn complex_sample(corpus_path: &str, oracle: &str, out_path: &str, count: usize) {
    let records = read_corpus(corpus_path);
    let data = fs::read(oracle).unwrap();
    let outputs = split_outputs(&data, records.len());
    let mut out = String::new();
    for (rec, (status, body)) in records.iter().zip(&outputs).take(count) {
        let mut bytes = status.to_le_bytes().to_vec();
        let len = if *status == 0 {
            body.len() / 12
        } else {
            body.len()
        };
        bytes.extend_from_slice(&(len as u32).to_le_bytes());
        bytes.extend_from_slice(body);
        let mut line = format!("{} {} {:016x}", rec.n, rec.max_dim, rec.cutoff.to_bits());
        for x in &rec.coords {
            line.push_str(&format!(" {:016x}", x.to_bits()));
        }
        for c in &rec.colors {
            line.push_str(&format!(" {c}"));
        }
        line.push_str(&format!(" {:016x}\n", fnv1a(&bytes)));
        out.push_str(&line);
    }
    fs::write(out_path, out).unwrap();
}

// ---- a seeded corpus ------------------------------------------------------------

fn corpus(path: &str, count: usize, seed: u64) {
    let mut r = Rng(seed);
    let mut out = Vec::new();
    for k in 0..count {
        let n = 3 + r.below(11) as usize; // 3..=13
        let max_dim: u32 = if n <= 7 { 3 } else { 2 };
        let class = k % 10;
        let mut pts: Vec<(f64, f64)> = Vec::with_capacity(n);
        for i in 0..n {
            let (u, v) = (r.unit(), r.unit());
            pts.push(match class {
                0 => (u, v),
                1 => {
                    let s = 10f64.powi(r.below(201) as i32 - 100);
                    (u * s + 3.0 * s, v * s - 7.0 * s)
                }
                2 => ((u * 5.0).floor(), (v * 5.0).floor()),
                3 => (
                    u,
                    0.5 * u + 10f64.powi(-(4 + r.below(13) as i32)) * (v - 0.5),
                ),
                4 => {
                    let t = u * std::f64::consts::TAU;
                    let rr = 1.0 + 10f64.powi(-(6 + r.below(10) as i32)) * (v - 0.5);
                    (rr * t.cos(), rr * t.sin())
                }
                5 => {
                    if i > 0 && r.below(2) == 0 {
                        let (x, y) = pts[r.below(i as u64) as usize];
                        let ulps = r.below(5) as i64 - 2;
                        (f64::from_bits((x.to_bits() as i64 + ulps) as u64), y)
                    } else {
                        (u, v)
                    }
                }
                6 => ((u * 6.0).floor() * 0.25 + 1e-9 * v, (i % 3) as f64),
                7 => {
                    if i < n / 2 {
                        let s = 10f64.powi(-(6 + r.below(7) as i32));
                        (0.3 + s * u, 0.6 + s * v)
                    } else {
                        (u * 100.0, v * 100.0)
                    }
                }
                8 => {
                    let s = 10f64.powi(150 + r.below(5) as i32);
                    ((u - 0.5) * s, (v - 0.5) * s)
                }
                _ => {
                    // Hexagon pairs, as the research configuration.
                    let t = (i % 6) as f64 * std::f64::consts::FRAC_PI_3
                        + if i >= 6 { 0.5 } else { 0.0 };
                    let rr = if i >= 6 { 2.0 } else { 1.0 };
                    (rr * t.cos() + 1e-12 * u, rr * t.sin())
                }
            });
        }
        let cutoff = if r.below(5) == 0 {
            r.unit() * 2.0
        } else {
            f64::INFINITY
        };
        out.extend_from_slice(&(n as u32).to_le_bytes());
        out.extend_from_slice(&max_dim.to_le_bytes());
        out.extend_from_slice(&cutoff.to_le_bytes());
        for (x, y) in &pts {
            out.extend_from_slice(&x.to_le_bytes());
            out.extend_from_slice(&y.to_le_bytes());
        }
        for _ in 0..n {
            out.push(r.below(2) as u8);
        }
    }
    fs::write(path, out).unwrap();
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().collect();
    let arg = |i: usize| {
        args.get(i)
            .map(String::as_str)
            .unwrap_or_else(|| panic!("missing argument {i}"))
    };
    let ok = match arg(1) {
        "ops-gen" => {
            ops_gen(arg(2), arg(3).parse().unwrap(), arg(4).parse().unwrap());
            true
        }
        "ops-check" => ops_check(arg(2), arg(3)),
        "ops-sample" => {
            ops_sample(arg(2), arg(3), arg(4), arg(5).parse().unwrap());
            true
        }
        "complex" => {
            run_complex(arg(2), arg(3));
            true
        }
        "compare" => compare(arg(2), arg(3), arg(4)),
        "complex-sample" => {
            complex_sample(arg(2), arg(3), arg(4), arg(5).parse().unwrap());
            true
        }
        "corpus" => {
            corpus(arg(2), arg(3).parse().unwrap(), arg(4).parse().unwrap());
            true
        }
        other => panic!("unknown command {other}"),
    };
    if ok {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    }
}
