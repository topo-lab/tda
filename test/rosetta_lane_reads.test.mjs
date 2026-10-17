/**
 * Rosetta for Linux and the module's f64x2 lane reads
 * (research/rust-port-2026-10/30-rosetta-simd.md).
 *
 * On Rosetta for Linux (Docker Desktop's linux/amd64 containers and other
 * Linux VMs on Apple silicon), a scalar floating-point instruction that reads
 * a register last written by `movhlps`/`vmovhlps` or by a VEX vector load
 * (`vmovdqu`) gets the value the register held before. V8 emits those two for
 * `f64x2.extract_lane` (lane 1, and a lane-0 read of a loaded or reloaded
 * v128), so tda-wasm 4D Čech radii came out wrong there without an error.
 * scripts/build_wasm.sh now rewrites every `f64x2.extract_lane k` of
 * dist/tda.wasm into `i64x2.extract_lane k; f64.reinterpret_i64`
 * (scripts/f64_lane_reads.mjs), which V8 moves through a general-purpose
 * register; Rosetta executes that correctly, and the bits are the same.
 *
 * This file checks, on any machine: the shipped module has no floating-point
 * lane read left; the rewrite keeps every bit (NaN payloads included); the
 * smallest 4D Čech inputs that went wrong give their recorded values. On
 * Rosetta for Linux it also checks the module end to end
 * (scripts/rosetta_check.sh runs it there in Docker).
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import * as tda from '@topolab/tda-wasm';
import { countLaneReads, rewriteLaneReads } from '../scripts/f64_lane_reads.mjs';
import { laneCopyModule, probeModule, runProbe } from './fixtures/rosetta_probe.mjs';

const shipped = new Uint8Array(readFileSync(new URL('../dist/tda.wasm', import.meta.url)));
await tda.load();

const hex = (x) => {
  const v = new DataView(new ArrayBuffer(8));
  v.setFloat64(0, x);
  return v.getBigUint64(0).toString(16).padStart(16, '0');
};

test('dist/tda.wasm reads no floating-point lane of a v128 (f64x2 and f32x4 extract_lane)', () => {
  const n = countLaneReads(shipped);
  assert.ok(n.functions > 0, 'no function body decoded');
  assert.deepEqual(n.f64x2, [0, 0], `f64x2.extract_lane left (lane 0, lane 1): ${n.f64x2}`);
  assert.deepEqual(n.f32x4, [0, 0, 0, 0], `f32x4.extract_lane left: ${n.f32x4}`);
});

test('the rewrite of dist/tda.wasm is a fixed point (nothing left to rewrite)', () => {
  const { bytes, count } = rewriteLaneReads(shipped);
  assert.equal(count, 0);
  assert.deepEqual(bytes, shipped);
});

test('the rewrite turns each lane read into an integer lane read and a reinterpretation, nothing else', async () => {
  const probe = probeModule();
  const before = countLaneReads(probe);
  assert.deepEqual(before.f64x2, [5, 4]);
  const { bytes, count } = rewriteLaneReads(probe);
  assert.equal(count, 9);
  assert.ok(WebAssembly.validate(bytes));
  const after = countLaneReads(bytes);
  assert.deepEqual(after.f64x2, [0, 0]);
  assert.deepEqual(after.i64x2, [5, 4]);
  assert.equal(bytes.length, probe.length + count); // one byte (f64.reinterpret_i64) per read
  // The probe's patterns, rewritten, are exact here and on Rosetta for Linux.
  const { got, want } = await runProbe(bytes);
  for (const v of got.dist2) assert.equal(v, want.dist2);
  for (const v of got.lane0) assert.equal(v, want.lane0);
});

test('the rewrite keeps every bit of a lane: NaN payloads, signed zeros, subnormals, infinities', async () => {
  const original = laneCopyModule();
  const rewritten = rewriteLaneReads(original).bytes;
  assert.deepEqual(countLaneReads(rewritten).f64x2, [0, 0]);
  const run = async (bytes) => {
    const { instance } = await WebAssembly.instantiate(bytes);
    const words = new BigUint64Array(instance.exports.memory.buffer);
    return (a, b) => {
      words[0] = a;
      words[1] = b;
      instance.exports.copy0(0, 16);
      instance.exports.copy1(0, 24);
      return [words[2], words[3]];
    };
  };
  const [a, b] = [await run(original), await run(rewritten)];
  const patterns = [
    0x0000000000000000n, 0x8000000000000000n, 0x0000000000000001n, 0x800fffffffffffffn,
    0x7ff0000000000000n, 0xfff0000000000000n, 0x7ff0000000000001n, 0x7ff8000000000000n,
    0xfff8000000000123n, 0x7ff4000000abcdefn, 0x3fd916be12cb4066n, 0xffffffffffffffffn,
  ];
  for (const x of patterns) {
    for (const y of patterns) {
      const want = [x, y];
      assert.deepEqual(b(x, y), want, `rewritten ${x.toString(16)} ${y.toString(16)}`);
      assert.deepEqual(a(x, y), b(x, y));
    }
  }
});

test('the walker stops on an opcode it does not know rather than skip it', () => {
  const probe = probeModule();
  const bad = probe.slice();
  // The last function body ends with `f64.add; end`; replace f64.add (0xa0)
  // by 0xfe (the threads prefix, not enabled for this module).
  bad[bad.length - 2] = 0xfe;
  assert.throws(() => countLaneReads(bad), /f64_lane_reads: (unknown opcode|read past the end)/);
});

// The smallest inputs found that went wrong on Rosetta for Linux
// (Docker Desktop 4.x, Node 22 and 24): the triangle came out 0.43350958119006666
// (bits 3fdbbe9ef86db210) before the fix; the tetrahedron 1.0152577460727936
// (3ff03e7ee8064b0b) before it, and 0.6668706629508114 (3fe557012501236c)
// with only the lane-1 reads rewritten. These are the values of every other
// engine, which the cech_witness fixtures also hold.
const KNOWN = [
  {
    name: 'a triangle in 4D',
    coords: [0, 0.625, 0.5, 0.875, 0.125, 0.375, 1, 1, 0, 0.125, 0.375, 0.625],
    bits: ['0000000000000000', '0000000000000000', '0000000000000000', '3fd2548eb9151e85', '3fd2c2fc595456a7',
      '3fd8fae0c15ad38a', '3fd916be12cb4067'],
    // Re-recorded 2026-10-17 (research/rust-port-2026-10, report 35, the
    // smallest-ball accuracy contract): the triangle's radius is now the
    // nearest double of the exact one (tests/exact_ball), one ulp above the
    // value recorded before.
    before: ['0000000000000000', '0000000000000000', '0000000000000000', '3fd2548eb9151e85', '3fd2c2fc595456a7',
      '3fd8fae0c15ad38a', '3fd916be12cb4066'],
  },
  {
    name: 'a tetrahedron in 4D',
    coords: [0.625, 0.75, 0.875, 0, 0.375, 0.25, 0.75, 0.875, 0.5, 0.25, 0.25, 0.125, 0.875, 0.25, 0.25, 0.625],
    bits: ['0000000000000000', '0000000000000000', '0000000000000000', '0000000000000000', '3fd4000000000000',
      '3fd8000000000000', '3fda3ad12a1da160', '3fdd1ed52076fbe9', '3fdd61fe99f4d2f5', '3fe0bbb307acafdb',
      '3fe0bbb307acafdb', '3fe0bbb307acafdb', '3fe163f23fe0ae47', '3fe1ecd77eaf1d05', '3fe1ed651659fe7b'],
    // Re-recorded 2026-10-17 (report 35): the triangles [1, 2, 3] and
    // [0, 1, 2] are now the nearest doubles of their exact radii, one ulp
    // above the values recorded before.
    before: ['0000000000000000', '0000000000000000', '0000000000000000', '0000000000000000', '3fd4000000000000',
      '3fd8000000000000', '3fda3ad12a1da160', '3fdd1ed52076fbe9', '3fdd61fe99f4d2f4', '3fe0bbb307acafdb',
      '3fe0bbb307acafdb', '3fe0bbb307acafdb', '3fe163f23fe0ae46', '3fe1ecd77eaf1d05', '3fe1ed651659fe7b'],
  },
];

for (const k of KNOWN) {
  test(`cechComplex of ${k.name}: the recorded radii, bit for bit`, () => {
    const n = k.coords.length / 4;
    // Several calls: Liftoff's code first, TurboFan's after tier-up.
    for (let i = 0; i < 50; i++) {
      const c = tda.cechComplex({ coords: Float64Array.from(k.coords), d: 4 }, { maxRadius: Infinity, maxSimplexDim: n - 1 });
      assert.deepEqual(Array.from(c.filtrations, hex), k.bits);
    }
  });
}
