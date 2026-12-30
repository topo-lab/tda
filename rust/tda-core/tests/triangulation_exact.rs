//! The triangulations are regular triangulations of their input in exact
//! arithmetic, on degenerate and near-degenerate input: every cell's orthogonal sphere has no site at negative power
//! distance, the cells cover the convex hull, and the hidden sites are
//! exactly the redundant ones (`exact_reference::check_regular`, rationals
//! from the definition).
//!
//! The families: lattice subsets (integer, spaced 0.1, far from the
//! origin, with quarter weights), face-centred cubic subsets, integer
//! points on concentric spheres, points on a sphere (normalised, so
//! rounded), jittered lattices, uniform clouds far from the origin and with
//! negative weights (the order-k mosaic's), and their planar counterparts;
//! each through the three option sets the builders use. The generators use
//! integer arithmetic, `+ - * /` and `sqrt` only, so every platform gets
//! the same bits.
//!
//! One test takes small clouds whose coordinates and weights have exponents
//! from the whole range of the doubles.

mod exact_reference;

use topolab_tda::triangulation::{
    regular_triangulation_2d, regular_triangulation_3d, Options2, Options3,
};

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    fn below(&mut self, n: usize) -> usize {
        ((self.next() * n as f64) as usize) % n
    }
}

/// `count` distinct cells of an `m`-grid in `dim` dimensions, as `[coords,
/// w]` rows: coordinate `k * step + offset`, weight a quarter in 0..3 when
/// `weights`.
fn lattice(
    r: &mut Rng,
    dim: usize,
    m: usize,
    count: usize,
    step: f64,
    offset: f64,
    weights: bool,
) -> Vec<f64> {
    let total = m.pow(dim as u32);
    let mut cells: Vec<usize> = (0..total).collect();
    for i in (1..total).rev() {
        cells.swap(i, r.below(i + 1));
    }
    let mut out = Vec::new();
    for &c in cells.iter().take(count.min(total)) {
        let mut k = c;
        for _ in 0..dim {
            out.push((k % m) as f64 * step + offset);
            k /= m;
        }
        out.push(if weights {
            r.below(4) as f64 * 0.25
        } else {
            0.0
        });
    }
    out
}

/// A subset of the face-centred cubic lattice with `cells` cubic cells per
/// axis (corners and face centres, spacing 1/2).
fn fcc(r: &mut Rng, cells: i32, keep: f64) -> Vec<f64> {
    let mut out = Vec::new();
    for x in 0..=2 * cells {
        for y in 0..=2 * cells {
            for z in 0..=2 * cells {
                if (x + y + z) % 2 == 0 && r.next() < keep {
                    out.extend_from_slice(&[x as f64 * 0.5, y as f64 * 0.5, z as f64 * 0.5, 0.0]);
                }
            }
        }
    }
    out
}

/// Integer points on the spheres of squared radii `radii2` about the
/// origin (in 2D circles), each kept with probability `keep`, and the
/// origin.
fn cospherical(r: &mut Rng, dim: usize, radii2: &[i64], keep: f64) -> Vec<f64> {
    let mut out = vec![0.0; dim + 1];
    for &r2 in radii2 {
        let m = (r2 as f64).sqrt() as i64 + 1;
        for x in -m..=m {
            for y in -m..=m {
                if dim == 2 {
                    if x * x + y * y == r2 && r.next() < keep {
                        out.extend_from_slice(&[x as f64, y as f64, 0.0]);
                    }
                    continue;
                }
                for z in -m..=m {
                    if x * x + y * y + z * z == r2 && r.next() < keep {
                        out.extend_from_slice(&[x as f64, y as f64, z as f64, 0.0]);
                    }
                }
            }
        }
    }
    out
}

/// `n` points on the sphere (circle) of radius `radius`: random directions
/// normalised, so on it up to rounding.
fn sphere(r: &mut Rng, dim: usize, n: usize, radius: f64) -> Vec<f64> {
    let mut out = Vec::new();
    while out.len() < n * (dim + 1) {
        let v: Vec<f64> = (0..dim).map(|_| 2.0 * r.next() - 1.0).collect();
        let s = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if s > 0.1 && s <= 1.0 {
            out.extend(v.iter().map(|x| radius * x / s));
            out.push(0.0);
        }
    }
    out
}

fn uniform(r: &mut Rng, dim: usize, n: usize, offset: f64, wmin: f64, wmax: f64) -> Vec<f64> {
    let mut out = Vec::new();
    for _ in 0..n {
        for _ in 0..dim {
            out.push(offset + r.next());
        }
        out.push(wmin + (wmax - wmin) * r.next());
    }
    out
}

fn jitter(r: &mut Rng, rows: &mut [f64], dim: usize, eps: f64) {
    for row in rows.chunks_exact_mut(dim + 1) {
        for x in &mut row[..dim] {
            *x += (r.next() - 0.5) * eps;
        }
    }
}

type Gen = fn(&mut Rng, usize) -> Vec<f64>;

fn families_3d() -> Vec<(&'static str, Gen)> {
    vec![
        ("lattice 4^3 subsets", |r, i| {
            lattice(r, 3, 4, 8 + i % 50, 1.0, 0.0, false)
        }),
        ("lattice 5^3 subsets, quarter weights", |r, i| {
            lattice(r, 3, 5, 10 + i % 100, 1.0, 0.0, true)
        }),
        ("lattice 5^3 subsets, spacing 0.1", |r, i| {
            lattice(r, 3, 5, 10 + i % 100, 0.1, 0.0, false)
        }),
        ("lattice 4^3 subsets at 1000.3", |r, i| {
            lattice(r, 3, 4, 10 + i % 50, 1.0, 1000.3, false)
        }),
        ("lattice 5^3 subsets, 1e-13 jitter", |r, i| {
            let mut p = lattice(r, 3, 5, 20 + i % 100, 1.0, 0.0, false);
            jitter(r, &mut p, 3, 1e-13);
            p
        }),
        ("fcc subsets", |r, i| {
            fcc(r, 2, 0.5 + 0.5 * (i % 5) as f64 / 5.0)
        }),
        ("integer spheres", |r, i| {
            cospherical(r, 3, &[9, 17, 25, 50][..1 + i % 4], 0.8)
        }),
        ("sphere, 100 to 250 points", |r, i| {
            sphere(r, 3, 100 + 30 * (i % 6), 1.0 + (i % 3) as f64)
        }),
        ("uniform at 1e6", |r, i| {
            uniform(r, 3, 50 + i % 100, 1e6, 0.0, 0.0)
        }),
        ("uniform, weights in [-0.05, 0]", |r, i| {
            uniform(r, 3, 50 + i % 100, 0.0, -0.05, 0.0)
        }),
    ]
}

fn families_2d() -> Vec<(&'static str, Gen)> {
    vec![
        ("grid 6^2 subsets", |r, i| {
            lattice(r, 2, 6, 6 + i % 30, 1.0, 0.0, false)
        }),
        ("grid 7^2 subsets, quarter weights", |r, i| {
            lattice(r, 2, 7, 8 + i % 40, 1.0, 0.0, true)
        }),
        ("grid 7^2 subsets, spacing 0.1 at 3.3", |r, i| {
            lattice(r, 2, 7, 8 + i % 40, 0.1, 3.3, false)
        }),
        ("integer circles", |r, i| {
            cospherical(r, 2, &[25, 50, 65, 85][..1 + i % 4], 0.9)
        }),
        ("circle, 50 to 200 points", |r, i| {
            sphere(r, 2, 50 + 30 * (i % 6), 1.0 + (i % 3) as f64)
        }),
        ("uniform at 1e6", |r, i| {
            uniform(r, 2, 30 + i % 100, 1e6, 0.0, 0.0)
        }),
    ]
}

const OPTIONS_3D: [(&str, Options3); 3] = [
    (
        "alpha",
        Options3 {
            require_non_negative_weights: true,
            deterministic_order: false,
        },
    ),
    (
        "dcech",
        Options3 {
            require_non_negative_weights: true,
            deterministic_order: true,
        },
    ),
    (
        "kfold",
        Options3 {
            require_non_negative_weights: false,
            deterministic_order: true,
        },
    ),
];

#[test]
fn triangulations_3d_are_regular_on_degenerate_input() {
    let mut checked = 0;
    let mut irregular = Vec::new();
    for (name, gen) in families_3d() {
        let mut r = Rng(0x5eed_0034 ^ (name.len() as u64 * 0x9e37_79b9));
        for i in 0..12 {
            let rows = gen(&mut r, i);
            for (path, opts) in OPTIONS_3D {
                let negative = rows.iter().skip(3).step_by(4).any(|&w| w < 0.0);
                if negative && opts.require_non_negative_weights {
                    continue;
                }
                let t = regular_triangulation_3d(&rows, opts).unwrap();
                let cells: Vec<u32> = t.tets.iter().flatten().copied().collect();
                if let Err(e) = exact_reference::check_regular(&rows, 3, &cells, &t.hidden) {
                    irregular.push(format!("{name} #{i} ({path}): {e}"));
                }
                checked += 1;
            }
        }
    }
    assert!(checked > 250);
    assert!(
        irregular.is_empty(),
        "{} of {checked} are not regular:\n{}",
        irregular.len(),
        irregular.join("\n")
    );
}

#[test]
fn triangulations_2d_are_regular_on_degenerate_input() {
    let mut checked = 0;
    let mut irregular = Vec::new();
    for (name, gen) in families_2d() {
        let mut r = Rng(0x5eed_0002 ^ (name.len() as u64 * 0x9e37_79b9));
        for i in 0..12 {
            let rows = gen(&mut r, i);
            for det in [false, true] {
                let t = regular_triangulation_2d(
                    &rows,
                    Options2 {
                        deterministic_order: det,
                    },
                )
                .unwrap();
                let cells: Vec<u32> = t.tris.iter().flatten().copied().collect();
                if let Err(e) = exact_reference::check_regular(&rows, 2, &cells, &t.hidden) {
                    irregular.push(format!("{name} #{i} (deterministic {det}): {e}"));
                }
                checked += 1;
            }
        }
    }
    assert!(checked > 100);
    assert!(
        irregular.is_empty(),
        "{} of {checked} are not regular:\n{}",
        irregular.len(),
        irregular.join("\n")
    );
}

/// `2^e`.
fn pow2(e: i32) -> f64 {
    2f64.powi(e / 2) * 2f64.powi(e - e / 2)
}

/// 4 to 12 points with coordinates that are small integers times one power
/// of two, whatever it is, some of them times another one, or the corners of a
/// cube, all orthogonal to one sphere but for the weight of the first. The
/// weights are of the squares' size or of any other, down to the smallest
/// double.
fn any_scale(r: &mut Rng, dim: usize) -> Vec<f64> {
    // (Squares of the coordinates are finite.)
    let unit = [r.below(1574) as i32 - 1074, r.below(1040) as i32 - 540][r.below(2)];
    let other = r.below(1574) as i32 - 1074;
    let weight = [r.below(2074) as i32 - 1074, 2 * unit - r.below(300) as i32][r.below(2)];
    let (weight, square) = (pow2(weight.max(-1074)), pow2(2 * unit));
    let corners = r.below(2) == 0;
    let mut rows = Vec::new();
    for i in 0..4 + r.below(9) {
        for d in 0..dim {
            rows.push(match i >> d & 1 {
                1 if corners => -pow2(unit),
                _ if corners => pow2(unit),
                _ => {
                    let unit = [unit, other][usize::from(r.below(8) == 0)];
                    (r.below(4) as f64 - 1.0) * pow2(unit)
                }
            });
        }
        let up = (i % (1 << dim)).count_ones() as f64;
        rows.push(match r.below(3) {
            _ if corners => 4.0 * square * up + if i == 0 { weight } else { 0.0 },
            0 => r.below(4) as f64 * weight,
            1 => r.below(4) as f64 * square,
            _ => 0.0,
        });
    }
    rows
}

#[test]
fn triangulations_at_every_scale_are_regular() {
    let mut r = Rng(0x5eed_1074);
    let mut checked = [0; 4];
    for i in 0..6_000 {
        let rows = any_scale(&mut r, 2 + i % 2);
        let (cells, hidden) = if i % 2 == 0 {
            let deterministic_order = i / 2 % 2 == 1;
            let options = Options2 {
                deterministic_order,
            };
            match regular_triangulation_2d(&rows, options) {
                Ok(t) => (t.tris.into_flattened(), t.hidden),
                Err(_) => continue,
            }
        } else {
            match regular_triangulation_3d(&rows, OPTIONS_3D[i / 2 % 2].1) {
                Ok(t) => (t.tets.into_flattened(), t.hidden),
                Err(_) => continue,
            }
        };
        if cells.is_empty() {
            // Points of a lower rank.
            assert!(hidden.iter().all(|&h| h), "#{i} {rows:?}");
            continue;
        }
        if let Err(e) = exact_reference::check_regular(&rows, 2 + i % 2, &cells, &hidden) {
            panic!("#{i} {rows:?}: {e}");
        }
        checked[i % 4] += 1;
    }
    assert!(checked.iter().all(|&n| n > 500), "{checked:?}");
}
