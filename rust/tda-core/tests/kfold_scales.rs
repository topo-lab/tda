//! The k-fold cover is scale-invariant: the order-k mosaic of `c X` is the
//! mosaic of `X`, with every squared radius times `c^2`. The builder works in
//! double, so this holds only if nothing it computes overflows or underflows;
//! these tests pin it across the double range.
//!
//! * Power-of-two scales `2^j`: the same mosaic and simplices, and every value
//!   is the unit-scale value times `2^(2j)`, exactly while that is in
//!   [2^-1021, 2^1023). Outside, the builder rounds the exact radius once in
//!   the input's units (the accuracy contract, report 33), which can differ
//!   from rounding the unit-scale value again: a value below that range is
//!   within one subnormal step (2^-1074) of the unit-scale value times
//!   `2^(2j)`, one above it within 2^-43 relatively (or `+inf` when that
//!   product is that close to the largest double). Until 2026-10-17 the
//!   test asked for the second rounding, `scaled(u, 2j)`, which turned an
//!   edge of (1/2 + 2^-56) 2^-1074 into 0 (Codex's review of c757fd1a).
//! * Decimal scales (the inputs round): the same mosaic and simplices.
//!
//! Until 2026-10-16 the builder squared and summed unscaled coordinates: at
//! 1e-160 the level sweep's lifted weights were subnormal and it returned
//! another complex, from about 1e-162 it refused the cloud as rank 0 and from
//! about 1e155 as rank 1.

use tda_core::kfold::{kfold_cover_complex_3d, KFoldCover};

struct Xorshift(u64);
impl Xorshift {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
}

fn uniform(n: usize, seed: u64) -> Vec<f64> {
    let mut r = Xorshift(seed);
    (0..3 * n)
        .map(|_| (r.next() >> 11) as f64 / (1u64 << 53) as f64)
        .collect()
}

fn build(points: &[f64], k: i32) -> KFoldCover {
    kfold_cover_complex_3d(points, k, f64::INFINITY, 3).unwrap_or_else(|e| panic!("refused: {e:?}"))
}

/// `x 2^n` rounded once to nearest, ties to even (integer arithmetic).
fn scaled(x: f64, n: i32) -> f64 {
    if x == 0.0 || !x.is_finite() {
        return x;
    }
    let b = x.to_bits();
    let sign = b & (1 << 63);
    let field = ((b >> 52) & 0x7ff) as i64;
    let (m, e) = if field == 0 {
        (b & ((1 << 52) - 1), -1074i64)
    } else {
        ((b & ((1 << 52) - 1)) | (1 << 52), field - 1075)
    };
    let t = e + i64::from(n);
    let top = t + 63 - i64::from(m.leading_zeros()); // exponent of the leading bit
    if top >= 1024 {
        return f64::from_bits(sign | 0x7ff0_0000_0000_0000);
    }
    if top >= -1022 {
        // Normal: exact.
        let shift = 52 - (63 - i64::from(m.leading_zeros()));
        let mm = m << shift;
        let field = (top + 1023) as u64;
        return f64::from_bits(sign | (field << 52) | (mm & ((1 << 52) - 1)));
    }
    // Subnormal or zero: round m 2^t to a multiple of 2^-1074.
    let shift = -1074 - t;
    let q = if shift <= 0 {
        m << (-shift)
    } else if shift >= 64 {
        0
    } else {
        let q = m >> shift;
        let rem = m & ((1u64 << shift) - 1);
        let half = 1u64 << (shift - 1);
        if rem > half || (rem == half && q & 1 == 1) {
            q + 1
        } else {
            q
        }
    };
    f64::from_bits(sign | q)
}

/// See the module documentation: `v` (the value at scale `2^(n / 2)`)
/// against `u` (at scale 1).
fn scaled_value_ok(u: f64, v: f64, n: i32) -> bool {
    let want = scaled(u, n);
    if !u.is_finite() || u == 0.0 {
        return v.to_bits() == want.to_bits();
    }
    let lo = f64::from_bits(0x0020_0000_0000_0000); // 2^-1021
    let hi = f64::from_bits(0x7FE0_0000_0000_0000); // 2^1023
    if (lo..hi).contains(&want.abs()) {
        return v.to_bits() == want.to_bits();
    }
    // Compare at scale 1, where both are normal: v 2^-n is exact for a
    // finite v (a subnormal scaled up, or a large value scaled down).
    if want.abs() < lo {
        let step = scaled(f64::from_bits(1), -n); // 2^-1074 at scale 1
        return v.is_finite() && (scaled(v, -n) - u).abs() <= step * (1.0 + 1e-12);
    }
    if v == f64::INFINITY {
        return scaled(f64::MAX, -n) * (1.0 - 2.3e-13) <= u;
    }
    ((scaled(v, -n) - u) / u).abs() <= 2.3e-13
}

fn same_complex(a: &KFoldCover, b: &KFoldCover) -> bool {
    a.mosaic_vertices == b.mosaic_vertices && a.vertices == b.vertices && a.offsets == b.offsets
}

#[test]
fn power_of_two_scales_give_the_same_mosaic_and_scaled_values() {
    for (seed, k) in [(3030u64, 2), (3030, 3), (77, 2), (5, 4)] {
        let pts = uniform(30, seed);
        let unit = build(&pts, k);
        for j in [-900, -600, -540, -531, -530, -520, 400, 500, 515, 530, 900] {
            let c = f64::powi(2.0, j);
            let p: Vec<f64> = pts.iter().map(|x| x * c).collect();
            let s = build(&p, k);
            assert!(
                same_complex(&unit, &s),
                "seed {seed}, k {k}, 2^{j}: another complex"
            );
            for (i, (&u, &v)) in unit.values.iter().zip(&s.values).enumerate() {
                assert!(
                    scaled_value_ok(u, v, 2 * j),
                    "seed {seed}, k {k}, 2^{j}, simplex {i}: {v:e}, want {:e} ({u:e} at scale 1)",
                    scaled(u, 2 * j)
                );
            }
            let mut d = s.diagnostics.clone();
            let mut du = unit.diagnostics.clone();
            // Overflow counts are in input units, so unlike the mosaic they
            // change with scale (Gemini review of the old invariant).
            let infinite = s.values.iter().filter(|v| !v.is_finite()).count();
            assert_eq!(d.clamped_cells == 0, infinite == 0);
            assert!(d.clamped_cells <= d.num_mosaic_cells);
            assert!(d.clamped_cells <= infinite);
            if infinite == s.len() {
                assert_eq!(d.clamped_cells, d.num_mosaic_cells);
            }
            d.clamped_cells = 0;
            du.clamped_cells = 0;
            d.squared_radius_bound = 0.0;
            du.squared_radius_bound = 0.0;
            assert_eq!(d, du, "seed {seed}, k {k}, 2^{j}: diagnostics");
            assert_eq!(
                s.diagnostics.squared_radius_bound.to_bits(),
                scaled(unit.diagnostics.squared_radius_bound, 2 * j).to_bits()
            );
        }
    }
}

#[test]
fn decimal_scales_give_the_same_mosaic() {
    for (seed, k) in [(3030u64, 2), (3030, 3), (77, 2)] {
        let pts = uniform(30, seed);
        let unit = build(&pts, k);
        for c in [
            1e-175, 1e-170, 1e-162, 1e-160, 1e-158, 1e-100, 1e100, 1e150, 1e155, 1e160, 1e200,
        ] {
            let p: Vec<f64> = pts.iter().map(|x| x * c).collect();
            let s = build(&p, k);
            assert!(
                same_complex(&unit, &s),
                "seed {seed}, k {k}, scale {c:e}: {} simplices, {} at scale 1",
                s.len(),
                unit.len()
            );
        }
    }
}
