// Node reads the counters directly from linear memory. The LLVM linker
// still requires the profiling runtime marker in each instrumented module.
#![no_std]
#[no_mangle]
pub static __llvm_profile_runtime: i32 = 0;
