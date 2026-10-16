//! Prints tda-core-c's js_number for the inputs of tda-wasm's
//! `js_number_is_tda_core_c_s` test, one per line (the recorder of
//! rust/tda-wasm/tests/fixtures/js_number.txt).
fn main() {
    let mut values = vec![
        0.0,
        -0.0,
        1.0,
        -1.0,
        0.5,
        1e-7,
        1e-6,
        123456789.0,
        1e21,
        1e20,
        1.5e300,
        f64::MIN_POSITIVE,
        5e-324,
        f64::MAX,
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
        0.1 + 0.2,
    ];
    let mut x = 0x2545_f491_4f6c_dd1d_u64;
    for _ in 0..20_000 {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        values.push(f64::from_bits(x));
    }
    for v in values {
        println!("{}", tda_core_c::js_number(v));
    }
}
