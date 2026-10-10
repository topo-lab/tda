/**
 * computePersistenceLandscape, end to end through the public API, against the
 * oracle recorded from the engine BEFORE its rewrite
 * (test/fixtures/landscape/oracle.json, written by record.mjs from a build of
 * feat/no-gudhi at a0addb98; inputs from inputs.mjs).
 *
 * The definition: lambda_k(t) = the k-th largest of max(0, min(t - b, d - t))
 * over the finite pairs (b, d) of the diagram, 0 when fewer than k pairs have
 * t strictly inside (b, d); essential pairs (d = Infinity) and the dimension
 * play no part. The recorded engine evaluated it point by point (every pair's
 * tent, sorted); the new one must return the same values, bit for bit, the
 * same refusals and the same plain number[].
 *
 * FAILURE LIST, written before the code (each line names its cases in
 * inputs.mjs, all compared bit for bit with the recording):
 *  L1  support not strictly open: a tent counted at x = b or x = d, or a
 *      grid point inside missed (binary search off by one) .. "one pair,
 *      grid through b, mid, d", "grid between supports", "zero-length pairs"
 *  L2  the tent's two sides combined differently from min(x - b, d - x)
 *      (a midpoint split, (d - b) / 2 - |x - m|): another bit at and next to
 *      the midpoint ............ "midpoint and its neighbours", "midpoints of
 *      awkward pairs", "huge values (d - b overflows)", "subnormal gaps"
 *  L3  the wrong order statistic: level k not the k-th largest counted with
 *      multiplicity, ties dropped, fewer than k tents not giving 0 ... "two
 *      identical pairs", "100 tied pairs, level *", "300 pairs, level *"
 *  L4  the paths for k = 1, k = 2, small k and large k disagreeing with each
 *      other ................................ "300 pairs, level 1 .. 2^31-1"
 *  L5  essential or zero-length pairs counted, or the dimension used ..
 *      "essential only", "essential mixed in", "zero-length only",
 *      "mixed dimensions"
 *  L6  the grid assumed sorted or distinct: unsorted, descending, repeated
 *      and single points; results written to the wrong index .. "unsorted
 *      grid", "descending grid", "duplicate grid points", "one grid point",
 *      random unsorted grids
 *  L7  -0 returned where the recording has +0 (no tent at that point), or a
 *      signed zero compared differently ... "signed zeros" and every 0 value
 *  L8  the two diagram forms (PersistencePair[], Float64Array) disagreeing ..
 *      every case is recorded in both forms
 *  L9  the large inputs: buffers sized from the wrong count, overflow of the
 *      per-point state ............. random cases up to 10,000 pairs x 1,000
 *  L10 refusals: another message, or another check winning when two inputs
 *      are wrong (level before points before pairs before an empty grid) ...
 *      landscapeErrorCases, message by message
 *  L11 the module no longer required: a call before initialize() returning
 *      values instead of the same error ......................... notInitialized
 *  L12 the caller's arrays reordered or written (the engine sorts the grid)
 *      ............................................. checked live below
 *  L13 the result not a plain number[] of the grid's length ..... isArray, length
 *  L14 the module's own vector export (computePersistenceLandscape on a
 *      VectorPersistencePair, which the wrapper called before) diverging from
 *      its recorded values, or leaking its vectors ....... rawExportCases
 *
 * Writes a report (cases, refusals, digests) to
 * $TDA_WASM_LANDSCAPE_REPORT or <tmpdir>/tda-wasm-landscape-report.json.
 */
import { describe, test, before, after } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { GudhiPersistentCohomology } from '../dist/persistent_cohomology.js';
import {
  GENERATOR_VERSION, landscapeCases, landscapeErrorCases, rawExportCases, argumentsOf, summary, rawExport,
} from './fixtures/landscape/inputs.mjs';
import { errorMessage } from './fixtures/alpha_oracle/digest.mjs';

const oracle = JSON.parse(readFileSync(new URL('./fixtures/landscape/oracle.json', import.meta.url), 'utf8'));
const REPORT_PATH = process.env.TDA_WASM_LANDSCAPE_REPORT ?? join(tmpdir(), 'tda-wasm-landscape-report.json');
const report = { oracle: oracle.builtFrom, generator: GENERATOR_VERSION, checks: 0, cases: [], errors: [] };
let g;

before(async () => {
  g = new GudhiPersistentCohomology();
  await g.initialize();
});
after(() => {
  writeFileSync(REPORT_PATH, `${JSON.stringify(report, null, 1)}\n`);
  console.log(`# landscape oracle report: ${REPORT_PATH} (${report.checks} checks)`);
});

describe('the oracle and the generators describe the same cases', () => {
  test('case lists and generator version', () => {
    assert.equal(oracle.generator, GENERATOR_VERSION);
    assert.deepEqual(oracle.cases.map((c) => c.name), landscapeCases().map((c) => c.name));
    assert.deepEqual(oracle.errors.map((c) => c.name), landscapeErrorCases().map((c) => c.name));
    assert.deepEqual(oracle.raw.map((c) => c.name), rawExportCases().map((c) => c.name));
  });
});

describe('values, bit for bit (L1-L9, L13)', () => {
  const cases = landscapeCases();
  for (let i = 0; i < cases.length; i++) {
    const c = cases[i];
    test(c.name, () => {
      const got = summary(g.computePersistenceLandscape(argumentsOf(c), c.level, c.points));
      const { name, ...want } = oracle.cases[i];
      assert.equal(name, c.name);
      assert.deepEqual(got, want);
      report.checks++;
      report.cases.push({ name: c.name, length: got.length, digest: got.sha256 ?? got.bits.join('') });
    });
  }
});

describe('refusals (L10, L11)', () => {
  const cases = landscapeErrorCases();
  for (let i = 0; i < cases.length; i++) {
    const c = cases[i];
    test(c.name, () => {
      const message = errorMessage(g.module, () => g.computePersistenceLandscape(argumentsOf(c), c.level, c.points));
      assert.equal(message, oracle.errors[i].message);
      report.checks++;
      report.errors.push({ name: c.name, message });
    });
  }
  test('before initialize()', () => {
    const fresh = new GudhiPersistentCohomology();
    assert.equal(errorMessage(null, () => fresh.computePersistenceLandscape([{ dimension: 0, birth: 0, death: 1 }], 1, [0.5])),
      oracle.notInitialized);
    report.checks++;
  });
});

describe("the module's vector export (L14)", () => {
  const cases = rawExportCases();
  for (let i = 0; i < cases.length; i++) {
    const c = cases[i];
    test(c.name, () => {
      const got = summary(rawExport(g.module, c));
      const { name, ...want } = oracle.raw[i];
      assert.equal(name, c.name);
      assert.deepEqual(got, want);
      report.checks++;
    });
  }
});

describe("the caller's arrays are left as they were (L12)", () => {
  test('an unsorted grid and both diagram forms', () => {
    const points = [0.9, 0.1, 0.5, 0.5, -3, 0.3, 0.75];
    const pointsCopy = points.slice();
    const pairs = [{ dimension: 0, birth: 0, death: 1 }, { dimension: 1, birth: 0.2, death: 0.6 }, { dimension: 0, birth: 0.4, death: Infinity }];
    const pairsCopy = JSON.stringify(pairs);
    const flat = Float64Array.from([0, 0, 1, 1, 0.2, 0.6, 0, 0.4, Infinity]);
    const flatCopy = flat.slice();
    const typedPoints = Float64Array.from(points);
    const a = g.computePersistenceLandscape(pairs, 2, points);
    const b = g.computePersistenceLandscape(flat, 2, typedPoints);
    assert.deepEqual(points, pointsCopy);
    assert.deepEqual(Array.from(typedPoints), pointsCopy);
    assert.equal(JSON.stringify(pairs), pairsCopy);
    assert.deepEqual(flat, flatCopy);
    assert.deepEqual(a, b);
    assert.ok(Array.isArray(a) && a.length === points.length);
    report.checks++;
  });
});
