//! Landscape and image (`topolab_tda::representations`) checks against
//! `fixtures/representations_recorded/cases.txt`. The input kinds: pairs plain, on a tie grid, signed zeros,
//! +-1e300, +-1e-300, +-1e3, essential and of length zero; grids sorted or
//! not, on the pairs' own ends; levels 1 to 69; images of 1x1 to 65x65 pixels
//! with explicit bounds, sigma from 5e-324 to 1e150 and weight powers from
//! -40 to 40 (NaN pixels included: an infinite weight times an underflowed
//! Gaussian).
//!
//! The generator below mirrors the recorder statement for statement (integer
//! splitmix64, + - * / and exact powers of two only), and per case the test
//! requires the input's digest (the generators agree), the number of values,
//! the number of NaN values and the digest of every value's bits (NaN folded
//! to one pattern, since wasm leaves a NaN's sign to the host).

use topolab_tda::representations::image::{image, Bounds};
use topolab_tda::representations::landscape::landscape;

const FIXTURE: &str = include_str!("fixtures/representations_recorded/cases.txt");

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / 9_007_199_254_740_992.0
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

struct Digest(u64);

impl Digest {
    fn new() -> Self {
        Digest(0xcbf2_9ce4_8422_2325)
    }
    fn word(&mut self, x: u64) {
        self.0 ^= x;
        self.0 = self.0.wrapping_mul(0x0000_0100_0000_01b3);
        self.0 ^= self.0 >> 29;
    }
    fn value(&mut self, x: f64) {
        self.word(if x.is_nan() {
            0x7ff8_0000_0000_0000
        } else {
            x.to_bits()
        });
    }
}

/// 2^-k, exactly (0 <= k < 1023).
fn two_to_minus(k: usize) -> f64 {
    f64::from_bits(((1023 - k) as u64) << 52)
}

fn value(r: &mut Rng, style: usize) -> f64 {
    match style {
        0 => {
            let u = r.unit();
            u * 1.2 - 0.1
        }
        1 => r.below(17) as f64 / 16.0,
        2 => {
            if r.below(2) != 0 {
                -0.0
            } else {
                0.0
            }
        }
        3 => {
            let u = r.unit();
            (u * 2.0 - 1.0) * 1e300
        }
        4 => {
            let u = r.unit();
            (u * 2.0 - 1.0) * 1e-300
        }
        _ => {
            let u = r.unit();
            (u * 2.0 - 1.0) * 1e3
        }
    }
}

fn pairs_of(r: &mut Rng, n: usize) -> Vec<f64> {
    let style = r.below(6);
    let mut bd = Vec::with_capacity(2 * n);
    for _ in 0..n {
        let b = if r.below(10) == 0 {
            let s = r.below(6);
            value(r, s)
        } else {
            value(r, style)
        };
        let d = match r.below(12) {
            0 => f64::INFINITY,
            1 => b,
            _ => {
                let e = value(r, style);
                let mut d = if e >= b { e } else { b + (b - e) };
                if d.is_nan() || d < b {
                    d = f64::INFINITY;
                }
                d
            }
        };
        bd.push(b);
        bd.push(d);
    }
    bd
}

/// One recorded line: kind, case, input digest, values, NaNs, output digest.
struct Recorded {
    kind: char,
    case: usize,
    input: u64,
    values: usize,
    nans: usize,
    output: u64,
}

fn recorded() -> (usize, Vec<Recorded>) {
    let mut cases = None;
    let mut out = Vec::new();
    for line in FIXTURE.lines() {
        if line.starts_with('#') || line.starts_with("tda-wasm ") {
            continue;
        }
        let t: Vec<&str> = line.split_whitespace().collect();
        if t[0] == "cases" {
            cases = Some(t[1].parse().unwrap());
            continue;
        }
        out.push(Recorded {
            kind: t[0].chars().next().unwrap(),
            case: t[1].parse().unwrap(),
            input: u64::from_str_radix(t[2], 16).unwrap(),
            values: t[3].parse().unwrap(),
            nans: t[4].parse().unwrap(),
            output: u64::from_str_radix(t[5], 16).unwrap(),
        });
    }
    (cases.expect("a cases line"), out)
}

fn check(want: &Recorded, kind: char, case: usize, input: u64, out: &[f64]) {
    assert_eq!((want.kind, want.case), (kind, case), "fixture order");
    assert_eq!(want.input, input, "{kind} {case}: the generators disagree");
    let mut d = Digest::new();
    for &x in out {
        d.value(x);
    }
    let nans = out.iter().filter(|x| x.is_nan()).count();
    assert_eq!(
        (want.values, want.nans, want.output),
        (out.len(), nans, d.0),
        "{kind} {case}: values, NaNs, digest"
    );
}

#[test]
fn landscapes_and_image_inputs_match_the_recording() {
    let (cases, lines) = recorded();
    assert_eq!(lines.len(), 2 * cases);
    let mut lines = lines.iter();
    let mut r = Rng(0x7e9a11);
    let (mut nan_images, mut values) = (0usize, 0usize);
    for c in 0..cases {
        // ---- landscape
        {
            let n = if r.below(8) == 0 {
                r.below(400)
            } else {
                r.below(40)
            };
            let bd = pairs_of(&mut r, n);
            let g = if r.below(6) == 0 {
                r.below(300)
            } else {
                r.below(24)
            };
            let mut grid = vec![0.0; g];
            let gs = r.below(6);
            for x in grid.iter_mut() {
                *x = if r.below(4) == 0 {
                    if n == 0 {
                        0.0
                    } else {
                        bd[2 * r.below(n)]
                    }
                } else {
                    value(&mut r, gs)
                };
            }
            for x in grid.iter_mut() {
                if !x.is_finite() {
                    *x = 0.5;
                }
            }
            if r.below(3) == 0 {
                grid.sort_by(f64::total_cmp);
            }
            let span = if r.below(4) == 0 { 40 } else { 5 };
            let first = 1 + r.below(span);
            let span = if r.below(4) == 0 { 30 } else { 4 };
            let last = first + r.below(span);
            let mut input = Digest::new();
            input.word(n as u64);
            for &x in &bd {
                input.value(x);
            }
            input.word(g as u64);
            for &x in &grid {
                input.value(x);
            }
            input.word(first as u64);
            input.word(last as u64);
            let out = landscape(&bd, first, last, &grid)
                .unwrap_or_else(|e| panic!("landscape case {c} refused: {e}"));
            values += out.len();
            check(lines.next().unwrap(), 'L', c, input.0, &out);
        }
        // ---- image (explicit bounds)
        {
            let n = if r.below(10) == 0 {
                r.below(300)
            } else {
                r.below(30)
            };
            let bd = pairs_of(&mut r, n);
            let span = if r.below(8) == 0 { 65 } else { 9 };
            let rows = 1 + r.below(span);
            let span = if r.below(8) == 0 { 65 } else { 9 };
            let cols = 1 + r.below(span);
            let s = r.below(6);
            let b0 = value(&mut r, s);
            let s = r.below(6);
            let p0 = value(&mut r, s);
            let mut b1 = if r.below(2) != 0 {
                let u = r.unit();
                b0 + (u * 2.0 + 1e-9)
            } else {
                let u = r.unit();
                let k = r.below(60);
                b0 + (1.0 + u) * two_to_minus(k)
            };
            let mut p1 = if r.below(2) != 0 {
                let u = r.unit();
                p0 + (u * 2.0 + 1e-9)
            } else {
                let u = r.unit();
                let k = r.below(60);
                p0 + (1.0 + u) * two_to_minus(k)
            };
            if b1 <= b0 || b1.is_nan() {
                b1 = b0 + b0.abs() + 1.0;
            }
            if p1 <= p0 || p1.is_nan() {
                p1 = p0 + p0.abs() + 1.0;
            }
            const SIGMAS: [f64; 10] = [
                0.1, 0.05, 0.01, 1.0, 10.0, 1e-3, 1e-150, 1e-300, 5e-324, 1e150,
            ];
            let sigma = if r.below(2) != 0 {
                SIGMAS[r.below(10)]
            } else {
                let u = r.unit();
                let k = r.below(40);
                if k <= 30 {
                    (1.0 + u) * two_to_minus(30 - k)
                } else {
                    (1.0 + u) * f64::from(1u32 << (k - 30))
                }
            };
            const POWERS: [f64; 8] = [1.0, 0.0, 2.0, 0.5, -1.0, 3.0, 40.0, -40.0];
            let wp = if r.below(2) != 0 {
                POWERS[r.below(8)]
            } else {
                let u = r.unit();
                u * 6.0 - 3.0
            };
            let mut input = Digest::new();
            input.word(n as u64);
            for &x in &bd {
                input.value(x);
            }
            input.word(rows as u64);
            input.word(cols as u64);
            for x in [b0, b1, p0, p1, sigma, wp] {
                input.value(x);
            }
            let bounds = Bounds {
                birth_min: b0,
                birth_max: b1,
                pers_min: p0,
                pers_max: p1,
            };
            let out = image(&bd, rows, cols, bounds, sigma, wp)
                .unwrap_or_else(|e| panic!("image case {c} refused: {e}"));
            if out.iter().any(|x| x.is_nan()) {
                nan_images += 1;
            }
            values += out.len();
            // The archived C++ digest describes unnormalized centre samples.
            // Reproduce that convention independently of the new integral.
            let mut before = vec![0.; rows * cols];
            let mut integral = vec![0.; rows * cols];
            let dx = (b1 - b0) / cols as f64;
            let dy = (p1 - p0) / rows as f64;
            let scale = 1. / (2. * sigma * sigma);
            for pair in bd.chunks_exact(2) {
                let (birth, p) = (pair[0], pair[1] - pair[0]);
                if !pair[1].is_finite() || p <= 0. {
                    continue;
                }
                let weight = musl_math::pow(p, wp);
                let axis = |a: f64, step: f64, n: usize, centre: f64| {
                    let z = |i: usize| (a + i as f64 * step - centre) / sigma;
                    (0..n)
                        .map(|i| {
                            let offset = a + (i as f64 + 0.5) * step - centre;
                            let (l, h) = (z(i), z(i + 1));
                            // Simpson quadrature avoids subtracting nearly equal tails.
                            if l == h {
                                return (offset * offset, 0.);
                            }
                            if (h - l).abs() * (1. + l.abs()) < 2e-3 {
                                let pdf = |t: f64| {
                                    (-0.5 * t * t).exp() / (2. * std::f64::consts::PI).sqrt()
                                };
                                return (
                                    offset * offset,
                                    (h - l) * (pdf(l) + 4. * pdf((l + h) / 2.) + pdf(h)) / 6.,
                                );
                            }
                            let (l, h) = (l / 2_f64.sqrt(), h / 2_f64.sqrt());
                            let area = if l >= 0. {
                                libm::erfc(l) - libm::erfc(h)
                            } else {
                                libm::erfc(-h) - libm::erfc(-l)
                            };
                            (offset * offset, area * 0.5)
                        })
                        .collect::<Vec<_>>()
                };
                let xs = axis(b0, dx, cols, birth);
                let ys = axis(p0, dy, rows, p);
                for (j, (yy, y)) in ys.iter().enumerate() {
                    for (i, (xx, x)) in xs.iter().enumerate() {
                        before[j * cols + i] += weight * musl_math::exp(-(xx + yy) * scale);
                        integral[j * cols + i] += weight * (x * y);
                    }
                }
            }
            check(lines.next().unwrap(), 'I', c, input.0, &before);
            for (&actual, &expected) in out.iter().zip(&integral) {
                assert!(
                    actual == expected
                        || (actual.is_nan() && expected.is_nan())
                        || (actual.is_finite()
                            && expected.is_finite()
                            && (actual - expected).abs() <= 1e-11 * expected.abs().max(1.)),
                    "case {c}, {actual} vs {expected}"
                );
            }
        }
    }
    // The recording's reach, so a shrunken generator cannot pass quietly.
    assert!(nan_images >= 500, "{nan_images} images with NaN pixels");
    assert!(values >= 1_000_000, "{values} values compared");
}
