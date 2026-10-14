/**
 * persistenceLandscape, end to end through the public API, against the
 * oracle recorded from the engine BEFORE its rewrite
 * (test/fixtures/landscape/oracle.json, written by record.mjs from a build of
 * feat/no-gudhi at a0addb98 through 0.2's computePersistenceLandscape; inputs
 * from inputs.mjs).
 *
 * The definition: lambda_k(t) = the k-th largest of max(0, min(t - b, d - t))
 * over the finite pairs (b, d) of the diagram, 0 when fewer than k pairs have
 * t strictly inside (b, d); essential pairs (d = Infinity) play no part. The
 * recorded engine evaluated it point by point (every pair's tent, sorted);
 * the new one must return the same values, bit for bit.
 *
 * 0.2 took every dimension's pairs as [dimension, birth, death] triples (the
 * dimension ignored) and one level; 0.3 takes one dimension's pairs
 * [birth, death, …] and returns layers 1 … `layers`. A recorded case is
 * replayed with its pairs as one list (the dimension dropped, which is what
 * the recorded engine did) and `layers` = the recorded level, whose last
 * layer is compared with the recording.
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
 *      other ................................ "300 pairs, level 1 .. 2^31-1";
 *      and every layer below the last of one call compared with the case
 *      recorded at that level on the same pairs and grid. persistenceLandscape
 *      returns every layer up to `layers`, so level 2^31 - 1 cannot go through
 *      it: that case runs the module's flat export (persistenceLandscapeFlat
 *      with levels first = last = 2^31 - 1; persistenceLandscape calls it
 *      with levels 1 .. layers)
 *  L5  essential or zero-length pairs counted, or the dimension used (the
 *      recorded diagrams mix dimensions; 0.3 never sees them) .. "essential
 *      only", "essential mixed in", "zero-length only", "mixed dimensions"
 *  L6  the grid assumed sorted or distinct: unsorted, descending, repeated
 *      and single points; results written to the wrong index .. "unsorted
 *      grid", "descending grid", "duplicate grid points", "one grid point",
 *      random unsorted grids
 *  L7  -0 returned where the recording has +0 (no tent at that point), or a
 *      signed zero compared differently ... "signed zeros" and every 0 value
 *  L8  the two forms of the pairs (number[], Float64Array) disagreeing ..
 *      every case is replayed in both forms ([objects] cases as number[],
 *      [flat] cases as Float64Array, 0.2's two diagram forms)
 *  L9  the large inputs: buffers sized from the wrong count, overflow of the
 *      per-point state ............. random cases up to 10,000 pairs x 1,000
 *  L10 refusals: another class or message, or another check winning when two
 *      inputs are wrong (the pairs before the grid before layers) ... the
 *      0.3 refusal table below, one row per recorded 0.2 refusal (the
 *      recorded messages are 0.2's and no longer apply)
 *  L11 the module no longer required: a call before load() returning values
 *      instead of the same error ............................. before load()
 *  L12 the caller's arrays reordered or written (the engine sorts the grid)
 *      ............................................. checked live below
 *  L13 a layer not a Float64Array of the grid's length, or not `layers` of
 *      them (0.2 returned one plain number[]) ......... every case
 *  L14 the module's flat export (persistenceLandscapeFlat on the pairs
 *      [birth, death, …] the wrapper hands it, one level per call) diverging
 *      from the values recorded from 0.2's vector export
 *      (computePersistenceLandscape on a VectorPersistencePair, removed in
 *      0.3) ................................................ rawExportCases
 *
 * Writes a report (cases, refusals, digests) to
 * $TDA_WASM_LANDSCAPE_REPORT or <tmpdir>/tda-wasm-landscape-report.json.
 */
import { describe, test, after } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { load, persistenceLandscape } from '@topolab/tda-wasm';
// The loaded Emscripten module, for the flat export (internal hook, oracle tests only).
import { module } from '../dist/load.js';
import {
  GENERATOR_VERSION, landscapeCases, landscapeErrorCases, rawExportCases, summary,
} from './fixtures/landscape/inputs.mjs';

const oracle = JSON.parse(readFileSync(new URL('./fixtures/landscape/oracle.json', import.meta.url), 'utf8'));
const REPORT_PATH = process.env.TDA_WASM_LANDSCAPE_REPORT ?? join(tmpdir(), 'tda-wasm-landscape-report.json');
const report = { oracle: oracle.builtFrom, generator: GENERATOR_VERSION, checks: 0, cases: [], errors: [] };

/** What a call throws, as { name, message }, or null. */
function outcome(f) {
  try {
    f();
    return null;
  } catch (e) {
    return { name: e.name, message: e.message };
  }
}

// L11: before load(), the same error as every other function.
const beforeLoad = outcome(() => persistenceLandscape([0, 1], { grid: [0.5] }));
await load();

after(() => {
  writeFileSync(REPORT_PATH, `${JSON.stringify(report, null, 1)}\n`);
  console.log(`# landscape oracle report: ${REPORT_PATH} (${report.checks} checks)`);
});

/** A recorded case's pairs as one 0.3 pairs list: number[] for [objects], Float64Array for [flat]. */
function pairsOf(c) {
  const flat = c.diagram.flatMap(([, birth, death]) => [birth, death]);
  return c.form === 'flat' ? Float64Array.from(flat) : flat;
}

/** The pairs persistenceLandscape hands the module: [birth, death, …], essential and zero-length ones included. */
function tentsOf(c) {
  return Float64Array.from(c.diagram.flatMap(([, birth, death]) => [birth, death]));
}

/** Level `level` alone through the flat export (levels first..last, one Float64Array level after level). */
function flatLevel(c) {
  const layer = module().persistenceLandscapeFlat(tentsOf(c), c.level, c.level, Float64Array.from(c.points));
  assert.equal(layer.length, c.points.length);
  return layer;
}

/** A summary without `isArray` (0.2 returned number[], 0.3 Float64Array: L13 checks the type itself). */
function bits(values) {
  assert.ok(values instanceof Float64Array, 'a layer is a Float64Array');
  const { isArray, ...rest } = summary(values);
  assert.equal(isArray, false);
  return rest;
}

/** The recording without its name and the 0.2 return type. */
function recorded(entry) {
  const { name, isArray, ...rest } = entry;
  assert.equal(isArray, true, `${name}: 0.2 returned a plain number[]`);
  return rest;
}

const sameNumbers = (a, b) => a.length === b.length && a.every((x, i) => Object.is(x, b[i]));

/** Above this level a case runs the flat export (persistenceLandscape would build every layer below it). */
const MAX_LAYERS = 512;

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
  // The cases recorded at a lower level on the same pairs, grid and form (L4).
  const lower = cases.map((c) => cases.flatMap((o, j) =>
    (o.diagram === c.diagram && o.form === c.form && o.level < c.level && sameNumbers(o.points, c.points) ? [j] : [])));
  for (let i = 0; i < cases.length; i++) {
    const c = cases[i];
    test(c.name, () => {
      assert.equal(oracle.cases[i].name, c.name);
      const want = recorded(oracle.cases[i]);
      let got;
      if (c.level <= MAX_LAYERS) {
        const layers = persistenceLandscape(pairsOf(c), { grid: c.points, layers: c.level });
        assert.ok(Array.isArray(layers) && layers.length === c.level, 'one array per layer');
        for (const layer of layers) assert.equal(layer.length, c.points.length);
        for (const j of lower[i]) {
          assert.deepEqual(bits(layers[cases[j].level - 1]), recorded(oracle.cases[j]), `layer ${cases[j].level} against "${cases[j].name}"`);
          report.checks++;
        }
        got = bits(layers[c.level - 1]);
      } else {
        got = bits(flatLevel(c));
      }
      assert.deepEqual(got, want);
      report.checks++;
      report.cases.push({ name: c.name, length: got.length, digest: got.sha256 ?? got.bits.join('') });
    });
  }
});

/**
 * The 0.3 call and refusal for each recorded 0.2 refusal (inputs.mjs
 * landscapeErrorCases, same names). The pairs are a recorded case's pairs as
 * [birth, death, …]; a bad pair recorded "at index 2" is the third pair,
 * entries 4 and 5. `null` marks a 0.2 refusal with no 0.3 counterpart (the
 * pairs carry no dimension), `accepted` one that 0.3 accepts, with its value.
 */
const OK = [0, 1, 0.2, 0.5];
const pairError = (i, b, d) => `pairs[${i}], pairs[${i + 1}] = (${b}, ${d}) is not a pair this function reads (need a finite birth and death >= birth or Infinity)`;
const typeError = (message) => ({ name: 'TypeError', message });
const rangeError = (message) => ({ name: 'RangeError', message });
const call = (pairs, grid, layers) => () => persistenceLandscape(pairs, layers === undefined ? { grid } : { grid, layers });
const both = (name, pairs, want) => [
  [`${name} [objects]`, call(pairs, [0.5]), want],
  [`${name} [flat]`, call(Float64Array.from(pairs), [0.5]), want],
];
const REFUSALS = new Map([
  ['diagram null', call(null, [0.5]), typeError('pairs must be a Float64Array or an array of numbers, got null')],
  ['diagram a string', call('pairs', [0.5]), typeError('pairs must be a Float64Array or an array of numbers, got string pairs')],
  ['diagram an object', call({ birth: 0, death: 1 }, [0.5]), typeError('pairs must be a Float64Array or an array of numbers, got an object')],
  // 0.2: a flat length not a multiple of 3; 0.3: an odd length.
  ['flat length not a multiple of 3', call(Float64Array.of(0, 0, 1), [0.5]), rangeError('pairs must hold [birth, death] pairs (an even length), got length 3')],
  ['Float32Array diagram', call(Float32Array.of(0, 1), [0.5]), typeError('pairs must be a Float64Array or an array of numbers, got a Float32Array')],
  ...[0, -1, 1.5, NaN, Infinity, 2147483648].map((l) => [`level ${String(l)}`, call(OK, [0.5], l), rangeError(`layers must be an integer from 1 to 2147483647, got ${l}`)]),
  ['level 2', call(OK, [0.5], '2'), typeError('layers must be a number, got string 2')],
  ['NaN point', call(OK, [0.1, NaN]), rangeError('grid[1] must be finite, got NaN')],
  ['Infinity point', call(OK, [Infinity]), rangeError('grid[0] must be finite, got Infinity')],
  ['-Infinity point', call(OK, [0, -Infinity]), rangeError('grid[1] must be finite, got -Infinity')],
  ['string point', call(OK, ['0.5']), typeError('grid[0] must be a number, got string 0.5')],
  ['null point', call(OK, [null]), typeError('grid[0] must be a number, got null')],
  ['no evaluation points', call(OK, []), { accepted: [new Float64Array(0)] }],
  ...['negative dimension', 'fractional dimension', 'NaN dimension'].flatMap((name) => [[`${name} at index 2 [objects]`, null, null], [`${name} at index 2 [flat]`, null, null]]),
  ...both('NaN birth at index 2', [...OK, NaN, 1, 0, 2], rangeError(pairError(4, NaN, 1))),
  ...both('Infinity birth at index 2', [...OK, Infinity, Infinity, 0, 2], rangeError(pairError(4, Infinity, Infinity))),
  // A tent needs a finite birth (0.2 refused a birth at -Infinity too).
  ...both('-Infinity birth at index 2', [...OK, -Infinity, 1, 0, 2], rangeError(pairError(4, -Infinity, 1))),
  ...both('death before birth at index 2', [...OK, 1, 0.5, 0, 2], rangeError(pairError(4, 1, 0.5))),
  ...both('NaN death at index 2', [...OK, 0, NaN, 0, 2], rangeError(pairError(4, 0, NaN))),
  ...both('-Infinity death at index 2', [...OK, 0, -Infinity, 0, 2], rangeError(pairError(4, 0, -Infinity))),
  // Precedence: 0.2 checked the level, then the points, then the pairs; 0.3
  // checks the pairs, then the grid, then layers.
  ['bad level and bad pair', call([1, 0], [0.5], 0), rangeError(pairError(0, 1, 0))],
  ['bad point and bad pair', call([1, 0], [NaN]), rangeError(pairError(0, 1, 0))],
  ['bad pair and no points', call([1, 0], []), rangeError(pairError(0, 1, 0))],
  ['bad level and bad flat length', call(Float64Array.of(0), [0.5], 0), rangeError('pairs must hold [birth, death] pairs (an even length), got length 1')],
  // Inputs outside the declared types.
  ['a null pair', call([null, 1], [0.5]), typeError('pairs[0] must be a number, got null')],
  ['a hole in the pair array', call([0, 1, , 2], [0.5]), typeError('pairs[2] must be a number, got undefined')], // eslint-disable-line no-sparse-arrays
  ['points a number', call(OK, 0.5), typeError('grid must be a Float64Array or an array of numbers, got number 0.5')],
  ['points an array-like object', call(OK, { length: 1, 0: 0.5 }), typeError('grid must be a Float64Array or an array of numbers, got an object')],
  ['points null', call(OK, null), typeError('grid must be a Float64Array or an array of numbers, got null')],
  ['points a string', call(OK, '0.5'), typeError('grid must be a Float64Array or an array of numbers, got string 0.5')],
  ['points with a hole', call(OK, [0.5, , 0.25]), typeError('grid[1] must be a number, got undefined')], // eslint-disable-line no-sparse-arrays
].map(([name, run, want]) => [name, { run, want }]));

describe('refusals (L10, L11)', () => {
  test('every recorded 0.2 refusal has its 0.3 row', () => {
    assert.deepEqual([...REFUSALS.keys()], landscapeErrorCases().map((c) => c.name));
  });
  test('the 0.2 refusals of a dimension have no 0.3 counterpart: the pairs carry none', () => {
    const none = [...REFUSALS].filter(([, { run }]) => run === null).map(([name]) => name);
    assert.deepEqual(none, ['negative', 'fractional', 'NaN'].flatMap((d) => [`${d} dimension at index 2 [objects]`, `${d} dimension at index 2 [flat]`]));
  });
  for (const [name, { run, want }] of REFUSALS) {
    if (run === null) continue;
    if ('accepted' in want) {
      test(`${name}: accepted in 0.3`, () => {
        assert.deepEqual(run(), want.accepted);
        report.checks++;
      });
      continue;
    }
    test(name, () => {
      const got = outcome(run);
      assert.deepEqual(got, want);
      report.checks++;
      report.errors.push({ name, message: got.message });
    });
  }
  test('more precedence: the grid before layers', () => {
    assert.throws(call(OK, [NaN], 0), rangeError('grid[0] must be finite, got NaN'));
  });
  test('options: an object with a grid', () => {
    assert.throws(() => persistenceLandscape(OK, null), typeError('opts must be an object, got null'));
    assert.throws(() => persistenceLandscape(OK), typeError('grid must be a Float64Array or an array of numbers, got undefined'));
    assert.throws(() => persistenceLandscape(OK, {}), typeError('grid must be a Float64Array or an array of numbers, got undefined'));
  });
  test('before load()', () => {
    assert.deepEqual(beforeLoad, { name: 'Error', message: '@topolab/tda-wasm is not loaded: await load() first' });
    assert.equal(oracle.notInitialized, 'Module not initialized. Call initialize() first.', "0.2's message, recorded");
    report.checks++;
  });
});

describe("the module's flat export (L14)", () => {
  const cases = rawExportCases();
  for (let i = 0; i < cases.length; i++) {
    const c = cases[i];
    test(c.name, () => {
      assert.equal(oracle.raw[i].name, c.name);
      const got = bits(flatLevel(c));
      assert.deepEqual(got, recorded(oracle.raw[i]));
      report.checks++;
    });
  }
});

describe("the caller's arrays are left as they were (L12)", () => {
  test('an unsorted grid and both forms of the pairs', () => {
    const points = [0.9, 0.1, 0.5, 0.5, -3, 0.3, 0.75];
    const pointsCopy = points.slice();
    const pairs = [0, 1, 0.2, 0.6, 0.4, Infinity];
    const pairsCopy = pairs.slice();
    const flat = Float64Array.from(pairs);
    const flatCopy = flat.slice();
    const typedPoints = Float64Array.from(points);
    const a = persistenceLandscape(pairs, { grid: points, layers: 2 });
    const b = persistenceLandscape(flat, { grid: typedPoints, layers: 2 });
    assert.deepEqual(points, pointsCopy);
    assert.deepEqual(Array.from(typedPoints), pointsCopy);
    assert.deepEqual(pairs, pairsCopy);
    assert.deepEqual(flat, flatCopy);
    assert.deepEqual(a, b);
    assert.ok(a.length === 2 && a.every((layer) => layer instanceof Float64Array && layer.length === points.length));
    report.checks++;
  });
});
