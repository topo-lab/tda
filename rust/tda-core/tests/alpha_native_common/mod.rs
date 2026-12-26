//! Shared by `alpha_native_recorded.rs`, `alpha_native_gudhi.rs`,
//! `spheres_native.rs` and `examples/tetrahedra_order.rs`: the input
//! generators, digests and fixture reader.
//!
//! The fixture inputs use `std::mt19937_64` through
//! `std::uniform_real_distribution<double>(0, 1)`; with libc++ (the
//! recorders' standard library) that is one 64-bit draw divided by 2^64
//! (`generate_canonical<double, 53>` with one word). Every
//! recorded input carries its digest, so a generator that drifts fails as
//! such.

#![allow(dead_code)]

use std::collections::BTreeMap;

use topolab_tda::alpha::faces::Cells;
use topolab_tda::alpha::weighted::alpha_cells;
use topolab_tda::alpha::Filtration;
use topolab_tda::alpha::FiltrationOrder;
use topolab_tda::Error;

/// FNV-1a 64 over little-endian u64 words; a double as its bits, every NaN
/// as `0x7ff8000000000000` (the recorders' digest).
pub struct Fnv(pub u64);

impl Fnv {
    pub fn new() -> Fnv {
        Fnv(0xcbf2_9ce4_8422_2325)
    }
    pub fn u64(&mut self, v: u64) {
        for k in 0..8 {
            self.0 = (self.0 ^ ((v >> (8 * k)) & 0xff)).wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    pub fn f64(&mut self, x: f64) {
        self.u64(if x.is_nan() {
            0x7ff8_0000_0000_0000
        } else {
            x.to_bits()
        });
    }
}

/// `std::mt19937_64`.
pub struct Mt64 {
    mt: [u64; 312],
    i: usize,
}

impl Mt64 {
    pub fn new(seed: u64) -> Mt64 {
        let mut mt = [0u64; 312];
        mt[0] = seed;
        for i in 1..312 {
            mt[i] = 6_364_136_223_846_793_005u64
                .wrapping_mul(mt[i - 1] ^ (mt[i - 1] >> 62))
                .wrapping_add(i as u64);
        }
        Mt64 { mt, i: 312 }
    }

    pub fn next_u64(&mut self) -> u64 {
        if self.i >= 312 {
            const UPPER: u64 = 0xFFFF_FFFF_8000_0000;
            const LOWER: u64 = 0x7FFF_FFFF;
            for k in 0..312 {
                let x = (self.mt[k] & UPPER) | (self.mt[(k + 1) % 312] & LOWER);
                let mut xa = x >> 1;
                if x & 1 != 0 {
                    xa ^= 0xB502_6F5A_A966_19E9;
                }
                self.mt[k] = self.mt[(k + 156) % 312] ^ xa;
            }
            self.i = 0;
        }
        let mut y = self.mt[self.i];
        self.i += 1;
        y ^= (y >> 29) & 0x5555_5555_5555_5555;
        y ^= (y << 17) & 0x71D6_7FFF_EDA6_0000;
        y ^= (y << 37) & 0xFFF7_EEE0_0000_0000;
        y ^= y >> 43;
        y
    }

    /// `std::uniform_real_distribution<double>(0, 1)(rng)` as libc++ computes it.
    pub fn unit(&mut self) -> f64 {
        (self.next_u64() as f64) / 18_446_744_073_709_551_616.0
    }
}

/// Xorshift generator: a value in [-1, 1].
pub struct Xorshift(pub u64);

impl Xorshift {
    pub fn next(&mut self) -> f64 {
        let mut st = self.0;
        st ^= st << 13;
        st ^= st >> 7;
        st ^= st << 17;
        self.0 = st;
        (st as i64) as f64 / i64::MAX as f64
    }
}

/// SplitMix generator.
pub struct SplitMix(pub u64);

impl SplitMix {
    pub fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((z ^ (z >> 31)) >> 11) as f64 / 9_007_199_254_740_992.0
    }
}

pub fn coords_digest(c: &[f64]) -> u64 {
    let mut h = Fnv::new();
    h.u64(c.len() as u64);
    for &x in c {
        h.f64(x);
    }
    h.0
}

/// The recorders' filtration digest: dimension, then per dimension 0..4 the
/// simplices, the facets and the values.
pub fn filtration_digest(f: &Filtration) -> u64 {
    let mut h = Fnv::new();
    h.u64(f.dimension as i64 as u64);
    for d in 0..4 {
        h.u64(f.simplices[d].len() as u64);
        for &v in &f.simplices[d] {
            h.u64(u64::from(v));
        }
        h.u64(f.facets[d].len() as u64);
        for &x in &f.facets[d] {
            h.u64(u64::from(x));
        }
        h.u64(f.values[d].len() as u64);
        for &x in &f.values[d] {
            h.f64(x);
        }
    }
    h.0
}

/// The recorder's two cells digests: rank, surviving point, hidden flags,
/// then the cells as returned (raw) or sorted.
pub fn cells_digests(c: &Cells) -> (u64, u64) {
    let mut raw = Fnv::new();
    let mut sorted = Fnv::new();
    for h in [&mut raw, &mut sorted] {
        h.u64(u64::from(c.rank));
        h.u64(u64::from(c.best));
        h.u64(c.hidden.len() as u64);
        for &x in &c.hidden {
            h.u64(u64::from(x));
        }
    }
    raw.u64(c.cells.len() as u64);
    for &v in &c.cells {
        raw.u64(u64::from(v));
    }
    let m = c.rank as usize + 1;
    let mut cells: Vec<Vec<u32>> = if c.rank > 0 {
        c.cells
            .chunks_exact(m)
            .map(|x| {
                let mut x = x.to_vec();
                x.sort_unstable();
                x
            })
            .collect()
    } else {
        Vec::new()
    };
    cells.sort();
    sorted.u64(cells.len() as u64);
    for cell in &cells {
        for &v in cell {
            sorted.u64(u64::from(v));
        }
    }
    (raw.0, sorted.0)
}

pub fn simplex_count(f: &Filtration) -> usize {
    (0..4).map(|d| f.count(d)).sum()
}

/// The recorders' order digest: the bases, the order and the ranks.
pub fn order_digest(o: &FiltrationOrder) -> u64 {
    let mut h = Fnv::new();
    for &b in &o.base {
        h.u64(u64::from(b));
    }
    h.u64(o.order.len() as u64);
    for &x in &o.order {
        h.u64(u64::from(x));
    }
    h.u64(o.rank.len() as u64);
    for &x in &o.rank {
        h.u64(u64::from(x));
    }
    h.0
}

pub fn message(e: &Error) -> &str {
    match e {
        Error::InvalidInput(m) | Error::TooLarge(m) => m,
        _ => unreachable!("an error this test does not know: {e:?}"),
    }
}

pub fn hex64(s: &str) -> u64 {
    u64::from_str_radix(s, 16).unwrap_or_else(|_| panic!("not a hex word: {s}"))
}

pub fn bits_f64(s: &str) -> f64 {
    f64::from_bits(hex64(s))
}

pub fn bits_list(s: &str) -> Vec<f64> {
    if s.is_empty() {
        return Vec::new();
    }
    s.split(',').map(bits_f64).collect()
}

/// The non-comment lines of a fixture, split on tabs.
pub fn rows(text: &str) -> Vec<Vec<&str>> {
    text.lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| l.split('\t').collect())
        .collect()
}

// ---- the inputs ----

pub fn cube(n: usize, seed: u64, wmax: f64, scale: f64, offset: f64) -> Vec<f64> {
    let mut rng = Mt64::new(seed);
    let mut c = Vec::with_capacity(4 * n);
    for _ in 0..n {
        let x = offset + scale * rng.unit();
        let y = offset + scale * rng.unit();
        let z = offset + scale * rng.unit();
        let w = wmax * rng.unit();
        c.extend_from_slice(&[x, y, z, w]);
    }
    c
}

/// 0 cubic, 1 fcc, 2 bcc, 3 weighted cubic.
pub fn lattice(k: i32, kind: i32) -> Vec<f64> {
    let mut c = Vec::new();
    for x in 0..k {
        for y in 0..k {
            for z in 0..k {
                if kind == 1 && (x + y + z) % 2 != 0 {
                    continue;
                }
                let w = if kind == 3 {
                    if (x + y + z) % 2 == 0 {
                        0.0
                    } else {
                        0.1
                    }
                } else {
                    0.0
                };
                c.extend_from_slice(&[x as f64, y as f64, z as f64, w]);
            }
        }
    }
    if kind == 2 {
        for x in 0..k - 1 {
            for y in 0..k - 1 {
                for z in 0..k - 1 {
                    c.extend_from_slice(&[x as f64 + 0.5, y as f64 + 0.5, z as f64 + 0.5, 0.0]);
                }
            }
        }
    }
    c
}

/// How an input is treated.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Kind {
    Reproducible,
    Varies,
    Duplicates,
}

pub struct Input {
    pub name: &'static str,
    pub coords: Vec<f64>,
    pub kind: Kind,
}

/// Input clouds; `sphere` is recorded in the fixture.
pub fn fast_inputs(sphere: &[f64]) -> Vec<Input> {
    let r = Kind::Reproducible;
    let mut v: Vec<Input> = Vec::new();
    let mut add = |name, coords: Vec<f64>, kind| v.push(Input { name, coords, kind });
    add("one_point", vec![0.5, -1.0, 2.0, 0.0], r);
    add(
        "coincident_weighted",
        vec![1., 1., 1., 0.1, 1., 1., 1., 0.3, 1., 1., 1., 0.2],
        r,
    );
    add(
        "coincident_tied",
        vec![2., 2., 2., 0.2, 2., 2., 2., 0.2, 2., 2., 2., 0.1],
        r,
    );
    add("two_points", vec![0., 0., 0., 0., 1., 0., 0., 0.], r);
    add(
        "collinear_middle_hidden",
        vec![0., 0., 0., 3., 1., 0., 0., 0., 2., 0., 0., 3.],
        r,
    );
    add(
        "triangle",
        vec![0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0., 0.],
        r,
    );
    add(
        "square_cocircular",
        vec![
            0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0., 0., 1., 1., 0., 0.,
        ],
        r,
    );
    add(
        "tetra",
        vec![
            0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.,
        ],
        r,
    );
    add(
        "six_points_one_hidden",
        vec![
            0., 0., 0., 0., 4., 0., 0., 0., 0., 4., 0., 0., 0., 0., 4., 0., 1., 1., 1., 2., 1.1,
            1., 1., 0.,
        ],
        r,
    );
    {
        let mut rng = Mt64::new(8);
        let mut c = Vec::new();
        for _ in 0..30 {
            let t = 3.0 * rng.unit() - 1.0;
            let w = 0.05 * rng.unit();
            c.extend_from_slice(&[t, 2.0 * t, -t, w]);
        }
        add("collinear_weighted_30", c, r);
    }
    {
        let mut rng = Mt64::new(20);
        let mut c = Vec::new();
        for _ in 0..200 {
            let s = 4.0 * rng.unit() - 2.0;
            let t = 4.0 * rng.unit() - 2.0;
            let w = 0.05 * rng.unit();
            c.extend_from_slice(&[s, t, s + 0.5 * t, w]);
        }
        add("coplanar_weighted_200", c, r);
        let mut g = Vec::new();
        for x in 0..9 {
            for y in 0..9 {
                g.extend_from_slice(&[x as f64, y as f64, 0.0, 0.0]);
            }
        }
        add("coplanar_grid_9x9", g, Kind::Varies);
    }
    add("uniform_500", cube(500, 1, 0.0, 1.0, 0.0), r);
    add("uniform_weighted_500", cube(500, 2, 0.002, 1.0, 0.0), r);
    add("uniform_hidden_heavy_500", cube(500, 3, 0.05, 1.0, 0.0), r);
    add("sphere_fixture", sphere.to_vec(), r);
    {
        let mut a = cube(150, 4, 0.0, 1.0, 0.0);
        a.extend(cube(150, 5, 0.0, 1.0, 1000.0));
        add("two_clusters", a, r);
        let mut slab = cube(300, 6, 0.0, 1.0, 0.0);
        for i in (0..slab.len()).step_by(4) {
            slab[i + 2] *= 1e-7;
        }
        add("thin_slab", slab, r);
        add("offset_1e5", cube(300, 7, 0.001, 1.0, 1e5), r);
    }
    add("cubic_6", lattice(6, 0), r);
    add("fcc_7", lattice(7, 1), r);
    add("bcc_5", lattice(5, 2), r);
    add("cubic_weighted_6", lattice(6, 3), r);
    add("huge_weights_inf", cube(30, 30, 1e200, 1.0, 0.0), r);
    add("huge_weights_nan", cube(30, 31, 1e200, 1e-100, 0.0), r);
    {
        let mut c = cube(200, 9, 0.0, 1.0, 0.0);
        for i in 0..40 {
            let row = [c[20 * i], c[20 * i + 1], c[20 * i + 2], c[20 * i + 3]];
            c.extend_from_slice(&row);
        }
        add("uniform_with_duplicates", c, Kind::Duplicates);
        let mut g = lattice(4, 0);
        let copy = g.clone();
        g.extend_from_slice(&copy[..40]);
        add("cubic_with_duplicates", g, Kind::Duplicates);
    }
    add("uniform_20000", cube(20000, 10, 0.0, 1.0, 0.0), r);
    {
        let mut rng = Mt64::new(66);
        let mut c = Vec::with_capacity(4 * 70000);
        for _ in 0..70000 {
            let s = rng.unit();
            let t = rng.unit();
            c.extend_from_slice(&[s, t, 0.25 * s - 0.5 * t, 0.0]);
        }
        add("coplanar_70000", c, r);
    }
    v
}

/// Xorshift clouds.
pub fn xorshift_cloud(seed: u64, n: usize, scale: f64, wscale: f64) -> Vec<f64> {
    let mut rng = Xorshift(seed);
    let mut c = Vec::with_capacity(4 * n);
    for _ in 0..n {
        let x = rng.next() * scale;
        let y = rng.next() * scale;
        let z = rng.next() * scale;
        let w = rng.next().abs() * wscale;
        c.extend_from_slice(&[x, y, z, w]);
    }
    c
}

/// Shared triangulation of input with exact duplicates: the distinct points triangulated, each group
/// of coincident points represented by its first copy (even groups) or its
/// last (odd ones), the other copies hidden.
pub fn duplicate_cells(coords: &[f64]) -> Cells {
    let n = coords.len() / 4;
    let mut groups: BTreeMap<[u64; 4], Vec<u32>> = BTreeMap::new();
    let mut order: Vec<[u64; 4]> = Vec::new();
    for i in 0..n {
        let key = [
            coords[4 * i].to_bits(),
            coords[4 * i + 1].to_bits(),
            coords[4 * i + 2].to_bits(),
            coords[4 * i + 3].to_bits(),
        ];
        let g = groups.entry(key).or_default();
        if g.is_empty() {
            order.push(key);
        }
        g.push(i as u32);
    }
    let mut distinct = Vec::new();
    let mut representative = Vec::new();
    for (k, key) in order.iter().enumerate() {
        let g = &groups[key];
        distinct.extend(key.iter().map(|&b| f64::from_bits(b)));
        representative.push(if k % 2 == 0 { g[0] } else { g[g.len() - 1] });
    }
    let base = alpha_cells(&distinct).unwrap();
    let mut out = Cells {
        rank: base.rank,
        best: representative[base.best as usize],
        cells: base
            .cells
            .iter()
            .map(|&v| representative[v as usize])
            .collect(),
        hidden: vec![true; n],
    };
    for (k, &s) in representative.iter().enumerate() {
        if base.rank == 0 || !base.hidden[k] {
            out.hidden[s as usize] = false;
        }
    }
    out
}

pub fn grid_3x3() -> Vec<f64> {
    let mut g = Vec::new();
    for x in 0..3 {
        for y in 0..3 {
            g.extend_from_slice(&[x as f64, y as f64, 0.0, 0.0]);
        }
    }
    g
}

/// The clouds of the `props` lines.
pub fn clouds() -> [(&'static str, Vec<f64>); 6] {
    let gabriel = [
        0., 0., 0., 0.1, 1., 0., 0., 0.0, 0., 1., 0., 0.2, 0., 0., 1., 0.05,
    ];
    [
        ("gabriel_tetra", gabriel.to_vec()),
        ("xorshift_999983", xorshift_cloud(999983, 30, 3.0, 0.2)),
        ("xorshift_5550123", xorshift_cloud(5550123, 35, 2.0, 0.25)),
        ("xorshift_778899", xorshift_cloud(778899, 30, 2.0, 0.2)),
        ("grid_3x3", grid_3x3()),
        (
            "coincident_three",
            vec![1., 1., 1., 0.1, 1., 1., 1., 0.3, 1., 1., 1., 0.2],
        ),
    ]
}

/// Groups recorded lines by their first two columns.
pub fn by_tag_and_name<'a>(
    rows: &[Vec<&'a str>],
) -> BTreeMap<(&'a str, &'a str), Vec<Vec<&'a str>>> {
    let mut m: BTreeMap<(&str, &str), Vec<Vec<&str>>> = BTreeMap::new();
    for r in rows {
        if r.len() >= 2 {
            m.entry((r[0], r[1])).or_default().push(r.clone());
        }
    }
    m
}
