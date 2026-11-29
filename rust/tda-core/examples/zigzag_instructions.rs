//! Darwin instruction counts for flat zigzag records; no wall-clock timing.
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
    let bytes = std::fs::read(std::env::args().nth(1).expect("records.bin")).unwrap();
    let mut records: Vec<f64> = bytes
        .chunks_exact(8)
        .map(|b| f64::from_le_bytes(b.try_into().unwrap()))
        .collect();
    let (mut i, mut previous, mut step) = (0, 0., 0.);
    while i < records.len() {
        if records[i] != previous {
            previous = records[i];
            step += 1.;
        }
        records[i + 3] = step;
        i += 5 + records[i + 4] as usize;
    }
    for values in [false, true] {
        for _ in 0..100 {
            std::hint::black_box(
                topolab_tda::zigzag::zigzag_persistence(&records, values).unwrap(),
            );
        }
        let mut samples = Vec::new();
        for _ in 0..7 {
            let before = instructions();
            for _ in 0..2000 {
                std::hint::black_box(
                    topolab_tda::zigzag::zigzag_persistence(&records, values).unwrap(),
                );
            }
            samples.push((instructions() - before) as f64 / 2000.);
        }
        samples.sort_by(f64::total_cmp);
        println!(
            "values={values}: {:.1} [{:.1}, {:.1}] instructions/call",
            samples[3], samples[0], samples[6]
        );
    }
}
