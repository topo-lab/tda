/**
 * kFoldCoverComplex and kFoldCoverPersistence, end to end through the built
 * wasm, against a recording of the engine before the k-fold cover builder
 * moved from C++ (archive/cpp:test/native/kfold_cover.hpp) to Rust
 * (2026-10-15).
 *
 * Oracle: test/fixtures/kfold_port/oracle.json, written by record.mjs from a
 * build of the Geogram-free stack at 0cc7cf3e (Rust triangulation and exact
 * signs, C++ builder), cases added later with record.mjs --add from the same
 * build (`addedFrom`), and four raw non-finite cases recorded again from a
 * build of main 16a43eb0 after #50 moved the C++ builder's range check before
 * its rank check (`rerecorded`, the old entry under `before`), and one case,
 * `uniform 30 scaled 1e-160 k=2`, recorded again from the Rust builder after
 * the 2026-10-16 fix of degenerate levels at k >= 2, then with the other
 * extreme-scale cases again after the builder began to build at unit scale
 * (2026-10-16, docs/DEVELOPMENT_HISTORY.md); inputs from inputs.mjs (174 cases: k = 1 to 6, n = 4
 * to 500, general position, input order, anisotropic axes, cutoffs and
 * dimension caps, lattices, exactly and nearly cospherical input through the
 * exact fallback, tied coordinates, coplanar quadruples, coincident and flat
 * input, extreme scales and offsets, and 27 calls of the module's own entry
 * points below the TypeScript checks). Per case it holds the sha256 of the
 * complex (every simplex, its position, every value bit, -0 included), of
 * the mosaic's k-subsets, the diagnostics, and the diagram over Z/2 (and Z/3
 * for n = 40, k <= 3), or the error class and text.
 *
 * FAILURE LIST, written before the port:
 *  K1  another simplex, vertex id, value bit or simplex order ........ complex digest
 *  K2  another mosaic labelling or diagnostic (fallback path, exact-sign
 *      count, clamped cells, bound) ................................... mosaic, diagnostics
 *  K3  another diagram, over Z/2 or Z/3 .............................. pairs digests
 *  K4  an error where there was a result, another error class or text,
 *      or the checks in another order ................................. errors
 *  K5  a result that moves between calls ............................. repeats
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import * as api from '@topolab/tda-wasm';
import { call } from '../dist/load.js';
import { cases } from './fixtures/kfold_port/inputs.mjs';
import { run, ORACLE } from './fixtures/kfold_port/record.mjs';

const oracle = JSON.parse(readFileSync(ORACLE, 'utf8'));

await api.load();

const all = cases();

test('the oracle covers every case of inputs.mjs, and nothing else', () => {
  assert.deepEqual(all.map((c) => c.name).sort(), Object.keys(oracle.cases).sort());
});

for (const c of all) {
  const want = oracle.cases[c.name];
  test(`${c.name} (${want.covers})`, () => {
    assert.ok(want.stable, 'every recorded case was stable');
    const got = run(api, call, c);
    // The recording called every case twice; here the smaller ones only.
    if ((want.complex?.count ?? 0) <= 20000 && !(want.complex?.diagnostics?.usedExactFallback)) {
      assert.deepEqual(run(api, call, c), got, 'K5: the result moved between calls');
    }
    const { kind, covers, n, opts, stable, addedFrom, rerecorded, before, ...recorded } = want;
    assert.deepEqual(got, recorded, 'K1-K4');
  });
}
