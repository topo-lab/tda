//! Native retired-instruction probe on macOS (no wall-clock timing).
//! `triangulation_small --snapshot` emits the pre-optimization test corpus.
#[path = "../tests/support/small_inputs.rs"]
mod small_inputs;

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

fn main() {
    if std::env::args().any(|a| a == "--snapshot") {
        print!("{}", small_inputs::snapshot());
        return;
    }
    use std::hint::black_box;
    use topolab_tda::triangulation::{regular_triangulation_3d, Options3};
    let opts = Options3 {
        require_non_negative_weights: true,
        deterministic_order: false,
    };
    for n in [10, 30, 100, 300] {
        let c = small_inputs::uniform(n);
        let call = || {
            black_box(regular_triangulation_3d(black_box(&c), opts).unwrap());
        };
        for _ in 0..100 {
            call();
        }
        let mut samples = Vec::new();
        for _ in 0..7 {
            let start = instructions();
            for _ in 0..2000 {
                call();
            }
            samples.push((instructions() - start) as f64 / 2000.0);
        }
        samples.sort_by(f64::total_cmp);
        println!(
            "{n}: {:.1} [{:.1}, {:.1}] instructions/call",
            samples[3], samples[0], samples[6]
        );
    }
}
