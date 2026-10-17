//! Retired instructions of the weighted alpha filtration and of its 3D
//! triangulation on the clouds of report 34 (native, in process, Darwin
//! rusage_info_v4; input generation outside the measured span). Usage:
//! `alpha_instructions <workload> [repeats]`; prints
//! `workload filtration_instructions triangulation_instructions simplices`.
use std::hint::black_box;
use tda_core::alpha::weighted::weighted_alpha_filtration;
use tda_core::triangulation::{regular_triangulation_3d, Options3};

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

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn cloud(name: &str) -> Vec<f64> {
    let mut r = Rng(0x2026_1017 ^ name.len() as u64);
    let uniform = |r: &mut Rng, n: usize, wmax: f64| -> Vec<f64> {
        (0..n)
            .flat_map(|_| [r.next(), r.next(), r.next(), wmax * r.next()])
            .collect()
    };
    match name {
        "uniform_1k" => uniform(&mut r, 1_000, 0.0),
        "uniform_10k" => uniform(&mut r, 10_000, 0.0),
        "uniform_100k" => uniform(&mut r, 100_000, 0.0),
        "weighted_10k" => uniform(&mut r, 10_000, 1e-3),
        "grid_20" => {
            let mut v = Vec::new();
            for x in 0..20 {
                for y in 0..20 {
                    for z in 0..20 {
                        v.extend_from_slice(&[x as f64, y as f64, z as f64, 0.0]);
                    }
                }
            }
            v
        }
        "sphere_2000" => {
            let mut v = Vec::new();
            while v.len() < 4 * 2000 {
                let p = [
                    2.0 * r.next() - 1.0,
                    2.0 * r.next() - 1.0,
                    2.0 * r.next() - 1.0,
                ];
                let s = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
                if s > 0.1 && s <= 1.0 {
                    v.extend_from_slice(&[p[0] / s, p[1] / s, p[2] / s, 0.0]);
                }
            }
            v
        }
        "coplanar_20000" => {
            // o + s a + t b with a, b orthonormal decimals (rounded, so not
            // exactly coplanar), as the benchmark of report 33.
            let (o, a, b) = ([0.3, -0.2, 0.5], [0.6, 0.48, 0.0], [-0.36, 0.48, 0.8]);
            let mut v = Vec::new();
            for _ in 0..20_000 {
                let (s, t) = (r.next(), r.next());
                for d in 0..3 {
                    v.push(o[d] + s * a[d] + t * b[d]);
                }
                v.push(0.0);
            }
            v
        }
        "plane_20000" => {
            // Exactly coplanar: z = 0.25 x - 0.5 y on dyadic x, y.
            let mut v = Vec::new();
            for _ in 0..20_000 {
                let x = (r.next() * 1048576.0).floor() / 1048576.0;
                let y = (r.next() * 1048576.0).floor() / 1048576.0;
                v.extend_from_slice(&[x, y, 0.25 * x - 0.5 * y, 0.0]);
            }
            v
        }
        _ => panic!("unknown workload {name}"),
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let name = &args[1];
    let repeats: usize = args.get(2).map_or(3, |s| s.parse().unwrap());
    let c = cloud(name);
    let (mut best_f, mut best_t, mut size) = (u64::MAX, u64::MAX, 0);
    for _ in 0..repeats {
        let a = instructions();
        let f = black_box(weighted_alpha_filtration(black_box(&c)).unwrap());
        let b = instructions();
        size = f
            .simplices
            .iter()
            .enumerate()
            .map(|(d, s)| s.len() / (d + 1))
            .sum::<usize>();
        drop(f);
        let opts = Options3 {
            require_non_negative_weights: true,
            deterministic_order: false,
        };
        let a2 = instructions();
        let t = black_box(regular_triangulation_3d(black_box(&c), opts).unwrap());
        let b2 = instructions();
        drop(t);
        best_f = best_f.min(b - a);
        best_t = best_t.min(b2 - a2);
    }
    println!("{name} {best_f} {best_t} {size}");
}
