// Native parity/timing runner. The binary protocol is documented in README.md.
use std::fmt::Write;
use std::time::Instant;
use tda_core::zigzag::zigzag_persistence;
use tda_core::Error;

/// `struct rusage_info_v4` of <libproc.h>: a 16-byte UUID, then 64-bit
/// fields, `ri_instructions` and `ri_cycles` the 30th and 31st. Room is left
/// for later versions' fields.
#[cfg(target_os = "macos")]
#[repr(C)]
struct RusageInfo {
    uuid: [u8; 16],
    fields: [u64; 64],
}

#[cfg(target_os = "macos")]
extern "C" {
    fn proc_pid_rusage(pid: i32, flavor: i32, buffer: *mut RusageInfo) -> i32;
}

#[cfg(not(target_os = "macos"))]
fn cpu_counters() -> (u64, u64) {
    (0, 0)
}

/// This process's CPU cycles and retired instructions so far, which time
/// spent waiting for a core does not count.
#[cfg(target_os = "macos")]
fn cpu_counters() -> (u64, u64) {
    const RUSAGE_INFO_V4: i32 = 4;
    let mut info = RusageInfo {
        uuid: [0; 16],
        fields: [0; 64],
    };
    // SAFETY: the buffer is larger than rusage_info_v4.
    let status = unsafe { proc_pid_rusage(std::process::id() as i32, RUSAGE_INFO_V4, &mut info) };
    assert_eq!(status, 0, "proc_pid_rusage failed");
    (info.fields[30], info.fields[29])
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let bytes = std::fs::read(&args[1]).unwrap();
    let repetitions: usize = args.get(2).map_or(0, |s| s.parse().unwrap());
    let mut offset = 0;
    while offset < bytes.len() {
        let values = u64::from_le_bytes(bytes[offset..offset + 8].try_into().unwrap()) != 0;
        let n = u64::from_le_bytes(bytes[offset + 8..offset + 16].try_into().unwrap()) as usize;
        offset += 16;
        let records: Vec<f64> = bytes[offset..offset + n * 8]
            .chunks_exact(8)
            .map(|b| f64::from_le_bytes(b.try_into().unwrap()))
            .collect();
        offset += n * 8;
        match zigzag_persistence(&records, values) {
            Ok(mut result) => {
                if repetitions != 0 {
                    let counters = cpu_counters();
                    let start = Instant::now();
                    for _ in 0..repetitions {
                        result = std::hint::black_box(zigzag_persistence(
                            std::hint::black_box(&records),
                            values,
                        ))
                        .unwrap();
                    }
                    let elapsed = start.elapsed();
                    let (cycles, instructions) = cpu_counters();
                    std::hint::black_box(result);
                    let per = |x: u64, y: u64| (x - y) as f64 / repetitions as f64;
                    println!(
                        "{} {} {}",
                        elapsed.as_secs_f64() * 1000.0 / repetitions as f64,
                        per(cycles, counters.0),
                        per(instructions, counters.1)
                    );
                } else {
                    let bits = |v: &[f64]| {
                        let mut s = String::new();
                        for x in v {
                            write!(&mut s, "{:016x}", x.to_bits()).unwrap();
                        }
                        s
                    };
                    println!(
                        "ok {} {}",
                        bits(&result.indices),
                        bits(result.values.as_deref().unwrap_or(&[]))
                    );
                }
            }
            Err(e) => {
                let text = match e {
                    Error::InvalidInput(s) => s,
                    other => other.to_string(),
                };
                let mut s = String::new();
                for b in text.bytes() {
                    write!(&mut s, "{b:02x}").unwrap();
                }
                println!("error {s}");
            }
        }
    }
}
