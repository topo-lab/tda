#[no_mangle]
pub extern "C" fn square(x: u32) -> u32 { x * x }
#[no_mangle]
pub extern "C" fn uncalled(x: u32) -> u32 { x * 3 }
