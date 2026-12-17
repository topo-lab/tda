//! Native runner of the vineyard benchmark (benchmarks/vineyards/README.md):
//! generates inputs, runs the common harness contract with the Rust core,
//! and times the from-scratch reducer on orders along a schedule.
//!
//!   native gen-rips  <out_dir> <points> <dim> <threshold> <max_dim> <move> <seed>
//!   native gen-grid  <out_dir> <side> <move> <seed>
//!   native gen-random <out_dir> <points> <dim> <threshold> <max_dim> <swaps> <seed>
//!   native gen-strict <out_dir> <points> <dim> <threshold> <max_dim> <mix> <seed>
//!   native run       <complex.txt> <swaps.bin> <pairs_out.txt> [reps]
//!   native homotopy  <complex.txt> <f0.bin> <f1.bin> <pairs_out.txt> [reps]
//!   native scratch   <complex.txt> <swaps.bin> [samples] [reps]
use std::fmt::Write as _;
use std::time::Instant;

use tda_core::complex::{Complex, Monotonicity};
use tda_core::persistence::{persistence_diagram_auto, FlatComplex};
use tda_core::vineyard::{vineyard_with, Decomposition, Role, Transposition};

/// Retired instructions and CPU cycles of this process so far (Darwin
/// `rusage_info_v4`); zeros elsewhere.
#[cfg(target_os = "macos")]
fn counters() -> (u64, u64) {
    unsafe extern "C" {
        fn proc_pid_rusage(pid: i32, flavor: i32, buffer: *mut std::ffi::c_void) -> i32;
    }
    let mut info = [0u64; 38];
    let status = unsafe { proc_pid_rusage(std::process::id() as i32, 4, info.as_mut_ptr().cast()) };
    if status != 0 {
        return (0, 0);
    }
    (info[31], info[32])
}
#[cfg(not(target_os = "macos"))]
fn counters() -> (u64, u64) {
    (0, 0)
}

struct Rng(u64);
impl Rng {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// A complex in a filtration order: dimensions, values, CSR facets and
/// vertex lists.
struct Cells {
    dims: Vec<u8>,
    values: Vec<f64>,
    offsets: Vec<u32>,
    facets: Vec<u32>,
    vertices: Vec<i32>,
    starts: Vec<u32>,
}

impl Cells {
    fn view(&self) -> FlatComplex<'_> {
        FlatComplex::simplicial(&self.dims, &self.values, &self.offsets, &self.facets).unwrap()
    }
    fn len(&self) -> usize {
        self.dims.len()
    }
    fn row(&self, k: usize) -> &[i32] {
        &self.vertices[self.starts[k] as usize..self.starts[k + 1] as usize]
    }
    /// The simplices `(vertices, offsets)` valued by `values`, in the
    /// documented order of those values.
    fn ordered(vertices: &[i32], offsets: &[u32], values: &[f64]) -> Cells {
        let mut c = Complex::from_flat_with(vertices, offsets, values, Monotonicity::Require).unwrap();
        c.prepare(true, true).unwrap();
        let n = c.len();
        let starts = c.offsets().to_vec();
        let mut cells = Cells {
            dims: c.dims().to_vec(),
            values: c.values().to_vec(),
            offsets: vec![0],
            facets: Vec::new(),
            vertices: c.vertices().to_vec(),
            starts,
        };
        for k in 0..n {
            if cells.dims[k] > 0 {
                let (a, b) = (cells.starts[k] as usize, cells.starts[k + 1] as usize);
                cells.facets.extend_from_slice(&c.facets()[a..b]);
            }
            cells.offsets.push(cells.facets.len() as u32);
        }
        cells
    }
    /// `complex.txt` of the harness contract: the simplices in the order
    /// listed.
    fn read(path: &str) -> Cells {
        let text = std::fs::read_to_string(path).unwrap();
        let mut lines = text.lines();
        let n: usize = lines.next().unwrap().trim().parse().unwrap();
        let (mut vertices, mut offsets) = (Vec::new(), vec![0u32]);
        for line in lines.take(n) {
            let mut it = line.split_ascii_whitespace();
            let d: usize = it.next().unwrap().parse().unwrap();
            for _ in 0..=d {
                vertices.push(it.next().unwrap().parse::<i32>().unwrap());
            }
            offsets.push(vertices.len() as u32);
        }
        assert_eq!(offsets.len(), n + 1);
        // Valued by position, the complex comes back in the file's order.
        let index: Vec<f64> = (0..n).map(|k| k as f64).collect();
        Cells::ordered(&vertices, &offsets, &index)
    }
    fn write(&self, path: &str) {
        let mut text = format!("{}\n", self.len());
        for k in 0..self.len() {
            write!(text, "{}", self.dims[k]).unwrap();
            for v in self.row(k) {
                write!(text, " {v}").unwrap();
            }
            text.push('\n');
        }
        std::fs::write(path, text).unwrap();
    }
}

fn write_f64(path: &str, v: &[f64]) {
    let bytes: Vec<u8> = v.iter().flat_map(|x| x.to_le_bytes()).collect();
    std::fs::write(path, bytes).unwrap();
}
fn read_f64(path: &str) -> Vec<f64> {
    let bytes = std::fs::read(path).unwrap();
    bytes.chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().unwrap())).collect()
}
fn write_u32(path: &str, v: &[u32]) {
    let bytes: Vec<u8> = v.iter().flat_map(|x| x.to_le_bytes()).collect();
    std::fs::write(path, bytes).unwrap();
}
fn read_u32(path: &str) -> Vec<u32> {
    let bytes = std::fs::read(path).unwrap();
    bytes.chunks_exact(4).map(|b| u32::from_le_bytes(b.try_into().unwrap())).collect()
}

/// The Rips value of every simplex of `cells` on `points`: 0 for a vertex,
/// the largest distance between two of its vertices otherwise.
fn rips_values(cells: &Cells, points: &[f64], dim: usize) -> Vec<f64> {
    (0..cells.len())
        .map(|k| {
            let row = cells.row(k);
            let mut v = 0.0f64;
            for (i, &a) in row.iter().enumerate() {
                for &b in &row[i + 1..] {
                    let (p, q) = (&points[a as usize * dim..][..dim], &points[b as usize * dim..][..dim]);
                    let d2: f64 = p.iter().zip(q).map(|(x, y)| (x - y) * (x - y)).sum();
                    v = v.max(d2.sqrt());
                }
            }
            v
        })
        .collect()
}

/// The simplices of the Rips complex of `points` as input arrays.
fn rips_simplices(points: &[f64], dim: usize, threshold: f64, max_dim: usize) -> (Vec<i32>, Vec<u32>) {
    let mut c = Complex::flag_from_points(points, dim, threshold, max_dim).unwrap();
    c.prepare(true, false).unwrap();
    let total = c.offsets()[c.len()] as usize;
    (c.vertices()[..total].to_vec(), c.offsets().to_vec())
}

/// Writes complex.txt, f0.bin, f1.bin and the schedule swaps.bin of the
/// straight-line homotopy from `f0` to `f1` (given per input simplex).
fn emit(out: &str, vertices: &[i32], offsets: &[u32], f0: &[f64], f1_of: &dyn Fn(&Cells) -> Vec<f64>) {
    std::fs::create_dir_all(out).unwrap();
    let cells = Cells::ordered(vertices, offsets, f0);
    let f1 = f1_of(&cells);
    let mut swaps: Vec<u32> = Vec::new();
    let vines = vineyard_with(&cells.view(), &[&f1], 0.0, 2, None, |_, i, _, _| swaps.push(i)).unwrap();
    cells.write(&format!("{out}/complex.txt"));
    write_f64(&format!("{out}/f0.bin"), &cells.values);
    write_f64(&format!("{out}/f1.bin"), &f1);
    write_u32(&format!("{out}/swaps.bin"), &swaps);
    println!(
        "{{\"dir\":\"{out}\",\"n\":{},\"swaps\":{},\"switches\":{},\"vines\":{}}}",
        cells.len(),
        swaps.len(),
        vines.switches,
        vines.len()
    );
}

fn pairs_text(dec: &Decomposition) -> String {
    let mut text = String::new();
    for c in 0..dec.num_cells() {
        if let Role::Creator { death } = dec.role(c) {
            writeln!(text, "{c} {}", death.map_or(-1, i64::from)).unwrap();
        }
    }
    text
}

fn json_list(v: &[u128]) -> String {
    let items: Vec<String> = v.iter().map(|x| x.to_string()).collect();
    format!("[{}]", items.join(","))
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let arg = |i: usize| args.get(i).unwrap_or_else(|| panic!("argument {i} missing")).as_str();
    let num = |i: usize| arg(i).parse::<f64>().unwrap();
    match arg(1) {
        "gen-rips" | "gen-random" => {
            let (n, dim, threshold, max_dim) = (num(3) as usize, num(4) as usize, num(5), num(6) as usize);
            let mut rng = Rng(num(8) as u64);
            let points: Vec<f64> = (0..n * dim).map(|_| rng.f64()).collect();
            let (vertices, offsets) = rips_simplices(&points, dim, threshold, max_dim);
            let cells = Cells::ordered(&vertices, &offsets, &vec![0.0; offsets.len() - 1]);
            let f0 = rips_values(&cells, &points, dim);
            if arg(1) == "gen-rips" {
                // Every point moves by at most `move` per coordinate.
                let step = num(7);
                let moved: Vec<f64> = points.iter().map(|x| x + step * (2.0 * rng.f64() - 1.0)).collect();
                emit(arg(2), &cells.vertices, &cells.starts, &f0, &|c| rips_values(c, &moved, dim));
            } else {
                // Uniformly random valid transpositions.
                let out = arg(2);
                std::fs::create_dir_all(out).unwrap();
                let cells = Cells::ordered(&cells.vertices, &cells.starts, &f0);
                let mut dec = Decomposition::new(&cells.view(), 2).unwrap();
                let (want, mut swaps) = (num(7) as usize, Vec::new());
                let mut switches = 0u64;
                while swaps.len() < want {
                    let i = (rng.next_u64() % (cells.len() as u64 - 1)) as u32;
                    if let Ok(t) = dec.transpose(i) {
                        swaps.push(i);
                        switches += u64::from(t == Transposition::Switched);
                    }
                }
                cells.write(&format!("{out}/complex.txt"));
                write_u32(&format!("{out}/swaps.bin"), &swaps);
                println!("{{\"dir\":\"{out}\",\"n\":{},\"swaps\":{},\"switches\":{switches}}}", cells.len(), swaps.len());
            }
        }
        "gen-strict" => {
            // Two strict filtration functions on one Rips complex (every
            // value distinct, every face strictly below its cofaces): g0
            // and (1 - mix) g0 + mix g1, each of g0, g1 the largest value
            // of a simplex's facets plus a positive random step.
            let (n, dim, threshold, max_dim, mix) = (num(3) as usize, num(4) as usize, num(5), num(6) as usize, num(7));
            let mut rng = Rng(num(8) as u64);
            let points: Vec<f64> = (0..n * dim).map(|_| rng.f64()).collect();
            let (vertices, offsets) = rips_simplices(&points, dim, threshold, max_dim);
            // Valued 0 everywhere, the simplices come by dimension.
            let cells = Cells::ordered(&vertices, &offsets, &vec![0.0; offsets.len() - 1]);
            let mut strict = |c: &Cells| -> Vec<f64> {
                let mut g = vec![0.0f64; c.len()];
                for k in 0..c.len() {
                    let (a, b) = (c.offsets[k] as usize, c.offsets[k + 1] as usize);
                    let below = c.facets[a..b].iter().map(|&f| g[f as usize]).fold(0.0, f64::max);
                    g[k] = below + 0.01 + rng.f64();
                }
                g
            };
            let (g0, g1) = (strict(&cells), strict(&cells));
            let by_row: std::collections::HashMap<Vec<i32>, usize> =
                (0..cells.len()).map(|k| (cells.row(k).to_vec(), k)).collect();
            emit(arg(2), &cells.vertices, &cells.starts, &g0, &|c| {
                (0..c.len())
                    .map(|k| {
                        let i = by_row[c.row(k)];
                        (1.0 - mix) * g0[i] + mix * g1[i]
                    })
                    .collect()
            });
        }
        "gen-grid" => {
            // The lower-star filtration of a function on the vertices of a
            // triangulated side x side grid; the function moves by `move`.
            let (side, step) = (num(3) as usize, num(4));
            let mut rng = Rng(num(5) as u64);
            let at = |x: usize, y: usize| (y * side + x) as i32;
            let (mut vertices, mut offsets) = (Vec::new(), vec![0u32]);
            let mut push = |s: &[i32]| {
                vertices.extend_from_slice(s);
                offsets.push(vertices.len() as u32);
            };
            for y in 0..side {
                for x in 0..side {
                    push(&[at(x, y)]);
                    if x + 1 < side {
                        push(&[at(x, y), at(x + 1, y)]);
                    }
                    if y + 1 < side {
                        push(&[at(x, y), at(x, y + 1)]);
                    }
                    if x + 1 < side && y + 1 < side {
                        push(&[at(x, y), at(x + 1, y + 1)]);
                        push(&[at(x, y), at(x + 1, y), at(x + 1, y + 1)]);
                        push(&[at(x, y), at(x, y + 1), at(x + 1, y + 1)]);
                    }
                }
            }
            let g0: Vec<f64> = (0..side * side).map(|_| rng.f64()).collect();
            let g1: Vec<f64> = g0.iter().map(|x| x + step * (2.0 * rng.f64() - 1.0)).collect();
            let lower_star = |c: &Cells, g: &[f64]| -> Vec<f64> {
                (0..c.len())
                    .map(|k| c.row(k).iter().map(|&v| g[v as usize]).fold(f64::NEG_INFINITY, f64::max))
                    .collect()
            };
            let cells = Cells::ordered(&vertices, &offsets, &vec![0.0; offsets.len() - 1]);
            let f0 = lower_star(&cells, &g0);
            emit(arg(2), &cells.vertices, &cells.starts, &f0, &|c| lower_star(c, &g1));
        }
        "run" => {
            let cells = Cells::read(arg(2));
            let swaps = read_u32(arg(3));
            let reps = args.get(5).map_or(1, |r| r.parse::<usize>().unwrap());
            let view = cells.view();
            let (mut init, mut update, mut switches, mut text) = (Vec::new(), Vec::new(), 0u64, String::new());
            let (mut instructions, mut cycles, mut init_instructions) = (Vec::new(), Vec::new(), Vec::new());
            for _ in 0..reps {
                let c = counters();
                let t0 = Instant::now();
                let mut dec = Decomposition::new(&view, 2).unwrap();
                init.push(t0.elapsed().as_nanos());
                switches = 0;
                let c0 = counters();
                init_instructions.push(u128::from(c0.0 - c.0));
                let t1 = Instant::now();
                for &i in &swaps {
                    switches += u64::from(dec.transpose_valid(i) == Transposition::Switched);
                }
                update.push(t1.elapsed().as_nanos());
                let c1 = counters();
                instructions.push(u128::from(c1.0 - c0.0));
                cycles.push(u128::from(c1.1 - c0.1));
                text = pairs_text(&dec);
            }
            std::fs::write(arg(4), text).unwrap();
            println!(
                "{{\"impl\":\"tda-core\",\"n\":{},\"swaps\":{},\"init_ns\":{},\"update_ns\":{},\"switches\":{switches},\"update_instructions\":{},\"update_cycles\":{},\"init_instructions\":{}}}",
                cells.len(),
                swaps.len(),
                json_list(&init),
                json_list(&update),
                json_list(&instructions),
                json_list(&cycles),
                json_list(&init_instructions)
            );
        }
        "homotopy" => {
            // The whole driver: decomposition, kinetic sort, vines.
            let cells = Cells::read(arg(2));
            let (f0, f1) = (read_f64(arg(3)), read_f64(arg(4)));
            let reps = args.get(6).map_or(1, |r| r.parse::<usize>().unwrap());
            let view = FlatComplex::simplicial(&cells.dims, &f0, &cells.offsets, &cells.facets).unwrap();
            let (mut total, mut swaps, mut switches, mut vines) = (Vec::new(), 0, 0, 0);
            let (mut instructions, mut cycles) = (Vec::new(), Vec::new());
            for _ in 0..reps {
                let c0 = counters();
                let t0 = Instant::now();
                let out = tda_core::vineyard::vineyard(&view, &[&f1], 0.0, 2, None).unwrap();
                total.push(t0.elapsed().as_nanos());
                let c1 = counters();
                instructions.push(u128::from(c1.0 - c0.0));
                cycles.push(u128::from(c1.1 - c0.1));
                (swaps, switches, vines) = (out.transpositions, out.switches, out.len());
            }
            // The final pairing, from the last breakpoint of every vine (not timed).
            let all = tda_core::vineyard::vineyard(&view, &[&f1], -1.0, 2, None).unwrap();
            let mut pairs: Vec<(u32, i64)> = (0..all.len())
                .map(|v| {
                    let k = all.offsets[v + 1] as usize - 1;
                    let d = all.death_cells[k];
                    (all.birth_cells[k], if d == u32::MAX { -1 } else { i64::from(d) })
                })
                .collect();
            pairs.sort_unstable();
            let text: String = pairs.iter().map(|(b, d)| format!("{b} {d}\n")).collect();
            std::fs::write(arg(5), text).unwrap();
            println!(
                "{{\"impl\":\"tda-core homotopy\",\"n\":{},\"swaps\":{swaps},\"total_ns\":{},\"switches\":{switches},\"vines\":{vines},\"instructions\":{},\"cycles\":{}}}",
                cells.len(),
                json_list(&total),
                json_list(&instructions),
                json_list(&cycles)
            );
        }
        "scratch" => {
            // The from-scratch reducer on the orders reached at evenly
            // spaced points of the schedule, each checked against the
            // maintained pairing.
            let cells = Cells::read(arg(2));
            let swaps = read_u32(arg(3));
            let samples = args.get(4).map_or(9, |r| r.parse::<usize>().unwrap());
            let reps = args.get(5).map_or(3, |r| r.parse::<usize>().unwrap());
            let mut dec = Decomposition::new(&cells.view(), 2).unwrap();
            let mut times = Vec::new();
            let n = cells.len();
            for s in 0..samples {
                let (from, to) = (swaps.len() * s / samples, swaps.len() * (s + 1) / samples);
                for &i in &swaps[from..to] {
                    dec.transpose_valid(i);
                }
                let (mut dims, mut offsets, mut facets) = (Vec::new(), vec![0u32], Vec::new());
                let values: Vec<f64> = (0..n).map(|k| k as f64).collect();
                for p in 0..n as u32 {
                    let c = dec.cell_at(p);
                    dims.push(cells.dims[c as usize]);
                    let (a, b) = (cells.offsets[c as usize] as usize, cells.offsets[c as usize + 1] as usize);
                    facets.extend(cells.facets[a..b].iter().map(|&f| dec.position(f)));
                    offsets.push(facets.len() as u32);
                }
                let view = FlatComplex::simplicial(&dims, &values, &offsets, &facets).unwrap();
                let mut best = u128::MAX;
                for _ in 0..reps {
                    let t0 = Instant::now();
                    let dg = persistence_diagram_auto(&view, 2).unwrap();
                    best = best.min(t0.elapsed().as_nanos());
                    for p in dg.pairs() {
                        let want = Role::Creator { death: p.death_cell.map(|d| dec.cell_at(d)) };
                        assert_eq!(dec.role(dec.cell_at(p.birth_cell)), want, "pairing differs from the reducer's");
                    }
                    assert_eq!(dg.len(), (0..n as u32).filter(|&c| matches!(dec.role(c), Role::Creator { .. })).count());
                }
                times.push(best);
            }
            println!(
                "{{\"impl\":\"tda-core reducer from scratch\",\"n\":{n},\"swaps\":{},\"scratch_ns\":{}}}",
                swaps.len(),
                json_list(&times)
            );
        }
        other => panic!("unknown command {other}"),
    }
}
