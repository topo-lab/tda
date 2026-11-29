//! Darwin instruction counts for complex construction and facet preparation; no wall-clock timing.
#[cfg(target_os = "macos")]
fn instructions() -> u64 {
    unsafe extern "C" {
        fn proc_pid_rusage(pid: i32, flavor: i32, buffer: *mut std::ffi::c_void) -> i32;
    }
    // Darwin rusage_info_v4: UUID followed by u64 fields; ri_instructions
    // is u64 number 31 (including the two UUID words).
    let mut info = [0u64; 38];
    let status = unsafe { proc_pid_rusage(std::process::id() as i32, 4, info.as_mut_ptr().cast()) };
    assert_eq!(
        status,
        0,
        "proc_pid_rusage: {}",
        std::io::Error::last_os_error()
    );
    assert!(info[31] > 0, "retired instruction counter unavailable");
    info[31]
}
#[cfg(not(target_os = "macos"))]
fn instructions() -> u64 {
    panic!("this probe requires Darwin rusage_info_v4");
}

use topolab_tda::complex::Complex;

struct Input {
    name: String,
    n: usize,
    edges: Vec<(u32, u32, f64)>,
    vertices: Vec<i32>,
    offsets: Vec<u32>,
    values: Vec<f64>,
}

fn input(n: usize, percent: usize, triangles: bool) -> Input {
    let mut out = Input {
        name: format!("n{n}-p{percent}-tri{triangles}"),
        n,
        edges: Vec::new(),
        vertices: Vec::new(),
        offsets: vec![0],
        values: Vec::new(),
    };
    let mut present = vec![false; n * n];
    let mut add = |row: &[i32], value| {
        out.vertices.extend_from_slice(row);
        out.offsets.push(out.vertices.len() as u32);
        out.values.push(value);
    };
    for i in 0..n {
        add(&[i as i32], 0.);
    }
    for hi in 1..n {
        for lo in 0..hi {
            let hash = ((hi as u64 * 73856093) ^ (lo as u64 * 19349663)) % 100;
            if hash < percent as u64 {
                present[hi * n + lo] = true;
                out.edges.push((hi as u32, lo as u32, 1.));
                add(&[hi as i32, lo as i32], 1.);
            }
        }
    }
    if triangles {
        // Bound large explicit fixtures without dropping any required edge.
        let stride = (n * n * n / 6 / 20000).max(1);
        let mut ordinal = 0;
        for hi in 2..n {
            for mid in 1..hi {
                for lo in 0..mid {
                    if present[hi * n + mid] && present[hi * n + lo] && present[mid * n + lo] {
                        if ordinal % stride == 0 {
                            add(&[hi as i32, mid as i32, lo as i32], 2.);
                        }
                        ordinal += 1;
                    }
                }
            }
        }
    }
    out
}

fn build(input: &Input, flag: bool) -> Complex {
    let mut c = if flag {
        Complex::flag_from_edges(input.n, &input.edges, 2).unwrap()
    } else {
        Complex::from_flat(&input.vertices, &input.offsets, &input.values).unwrap()
    };
    c.prepare(true, true).unwrap();
    c
}

fn main() {
    use std::io::Write;
    let dump_path = std::env::args().nth(1);
    let mut dump = dump_path.map(|p| std::fs::File::create(p).unwrap());
    for n in [10, 32, 100, 200, 362, 363] {
        for percent in [20, 25, 33, 100] {
            for triangles in [false, true] {
                let input = input(n, percent, triangles);
                // Flag enumeration at the smaller sizes also checks shared callers.
                for flag in [false, true] {
                    if flag && (!triangles || n > 100) {
                        continue;
                    }
                    let c = build(&input, flag);
                    if let Some(file) = dump.as_mut() {
                        file.write_all(format!("{}-flag{flag}\n", input.name).as_bytes())
                            .unwrap();
                        for &x in c.dims() {
                            file.write_all(&[x]).unwrap();
                        }
                        for &x in c.values() {
                            file.write_all(&x.to_bits().to_le_bytes()).unwrap();
                        }
                        for &x in c.vertices() {
                            file.write_all(&x.to_le_bytes()).unwrap();
                        }
                        for &x in c.offsets() {
                            file.write_all(&x.to_le_bytes()).unwrap();
                        }
                        for &x in c.facets() {
                            file.write_all(&x.to_le_bytes()).unwrap();
                        }
                        continue;
                    }
                    let cells = c.len();
                    let repeats = (100000 / cells.max(1)).clamp(3, 200);
                    for _ in 0..3 {
                        std::hint::black_box(build(&input, flag));
                    }
                    let before = instructions();
                    for _ in 0..repeats {
                        std::hint::black_box(build(&input, flag));
                    }
                    let count = instructions() - before;
                    println!(
                        "{}-flag{flag}\t{cells}\t{repeats}\t{:.1}",
                        input.name,
                        count as f64 / repeats as f64
                    );
                }
            }
        }
    }
}
