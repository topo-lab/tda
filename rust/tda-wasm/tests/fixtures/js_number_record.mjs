// Records JavaScript's own String(x) (Node 24.4.0, 2026-10-16) for the inputs
// of api.rs's js_number tests: 18 named values, then 20,000 xorshift64 draws
// read as IEEE bits. One string per line, in that order.
//
//   node rust/tda-wasm/tests/fixtures/js_number_record.mjs > rust/tda-wasm/tests/fixtures/js_number_javascript.txt
//
// js_number.txt beside it holds archive/cpp:rust/tda-core-c's js_number on
// the same inputs, recorded by
// archive/cpp:rust/tda-core-c/examples/record_js_number.rs before that crate
// left main (branch archive/cpp, tag archive/cpp-2026-10-16). The two differ
// on 4 of the 20,018 inputs, all ties at the 17th significant digit
// (ECMAScript takes the even digit; the Rust spelling does not); api.rs lists
// them.
const named = [
  0.0, -0.0, 1.0, -1.0, 0.5, 1e-7, 1e-6, 123456789.0, 1e21, 1e20, 1.5e300,
  2.2250738585072014e-308, 5e-324, Number.MAX_VALUE, NaN, Infinity, -Infinity, 0.1 + 0.2,
];
const out = named.map((v) => String(v));
const mask = (1n << 64n) - 1n;
let x = 0x2545f4914f6cdd1dn;
const view = new DataView(new ArrayBuffer(8));
for (let i = 0; i < 20000; i++) {
  x ^= (x << 13n) & mask;
  x ^= x >> 7n;
  x ^= (x << 17n) & mask;
  view.setBigUint64(0, x);
  out.push(String(view.getFloat64(0)));
}
process.stdout.write(out.join('\n') + '\n');
