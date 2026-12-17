//! Native retired-instruction probe; input generation and output hashing
//! are outside the measured span. Usage: kfold_instructions N K [REPEATS].
use std::hint::black_box;
use topolab_tda::kfold::order_k_delaunay_mosaic_3d;
#[cfg(target_os = "macos")]
fn instructions() -> u64 {
    unsafe extern "C" {
        fn proc_pid_rusage(pid: i32, flavor: i32, buffer: *mut std::ffi::c_void) -> i32;
    }
    let mut info = [0u64; 38];
    let status = unsafe { proc_pid_rusage(std::process::id() as i32, 4, info.as_mut_ptr().cast()) };
    assert_eq!(status, 0);
    info[31]
}
#[cfg(not(target_os = "macos"))]
fn instructions() -> u64 {
    panic!("Darwin only");
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let n: usize = args[1].parse().unwrap();
    let k: i32 = args[2].parse().unwrap();
    let repeats: usize = args.get(3).map_or(3, |x| x.parse().unwrap());
    let mut state = 0x20261017u64;
    let coords: Vec<f64> = (0..3 * n)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 53) as f64
        })
        .collect();
    for _ in 0..repeats {
        let start = instructions();
        let c =
            black_box(order_k_delaunay_mosaic_3d(black_box(&coords), k, f64::INFINITY, 3).unwrap());
        let count = instructions() - start;
        let mut hash = 0xcbf29ce484222325u64;
        let mut feed = |x: u64| {
            for b in x.to_le_bytes() {
                hash ^= u64::from(b);
                hash = hash.wrapping_mul(0x100000001b3);
            }
        };
        for &x in &c.mosaic_vertices {
            feed(x as u64)
        }
        for &x in &c.offsets {
            feed(x as u64)
        }
        for &x in &c.vertices {
            feed(x as u64)
        }
        for &x in &c.values {
            feed(x.to_bits())
        }
        let d = &c.diagnostics;
        for x in [
            d.num_points,
            d.k,
            d.num_mosaic_vertices,
            d.num_mosaic_cells,
            d.num_octahedra,
            d.num_top_rhomboids,
            d.cells_with_nonfinite_squared_radius,
            d.exact_sign_fallbacks,
            d.incomplete_rhomboid_intervals,
            d.hidden_level_vertices,
            d.duplicate_simplices,
        ] {
            feed(x as u64)
        }
        for x in d.mosaic_cells_by_dim {
            feed(x as u64)
        }
        feed(d.used_exact_fallback as u64);
        feed(d.squared_radius_reference.to_bits());
        println!("{n} {k} {count} {} {hash:016x}", c.len());
    }
}
