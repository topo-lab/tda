/**
 * Rips persistence with representatives, end to end through the public API:
 * ripsPersistence(points | { distances }, { representatives }), the Rust
 * core's cycles (homology) and cocycles (cohomology), returned as
 * `result.representatives` (typed arrays: `dims`, `pairIndex` within the
 * pairs of that dimension, `births`, `deaths`, offsets, vertices,
 * coefficients) and built into objects by `materialize`.
 *
 * Oracles:
 *   - test/fixtures/rips_representatives/oracle.json, recorded by record.mjs:
 *     every diagram and the check of every recorded cycle (all 2816 passed).
 *   - The input itself, through check.mjs: every representative is checked
 *     as a cycle or cocycle of the bar it claims, with linear algebra over
 *     Z/p where a condition is not local.
 *   - ripser.py 0.6.15 (ripser_py.json, written by ripser_py.py): its
 *     cocycles on the same distance matrices, checked by the same checker on
 *     its float32 filtration, paired with our cycles and compared with our
 *     cocycles.
 *
 * Checks and their coverage:
 * Diagram
 *  F1  a pair lost, gained or moved by one bit against the recording .. oracle
 *  F2  a pair differing from ripsPersistence without representatives on the
 *      same input (collapse vs no collapse, field, threshold) ...... plain ripsPersistence
 *  F3  the diagram depending on the kind or on the dimensions asked for .... all kinds
 * Bookkeeping
 *  F4  a finite pair of a requested dimension with no representative or two ... counts
 *  F5  a representative of a dimension not asked for or above maxDim ......... counts
 *  F6  essential classes: cocycles must have one each, cycles none .......... counts
 *  F7  pairIndex out of range of its dimension's pairs or pointing at another
 *      bar (dims, births, deaths disagree with the diagram) ............ pairIndex
 *  F8  offsets not monotone, arrays of the wrong length, the materialized
 *      objects disagreeing with the typed arrays ............................ flat
 * Content (check.mjs)
 *  F9  malformed simplices: arity, range, order, duplicates, a simplex not
 *      in the complex (above the threshold, an absent matrix edge) ....... checkCycle/checkCocycle
 *  F10 coefficients zero, not in (-p/2, p/2], or with the wrong orientation
 *      signs (only visible for p > 2) ............................... Z1, C1 with p = 3, 5, 7, 251, 46337
 *  F11 a cycle with a boundary (H0: coefficients not summing to 0) ........... Z1
 *  F12 a cycle with a simplex above the birth, or the birth not attained ...... Z2
 *  F13 a cycle of another bar: born before b or dead before d ................ Z3 (linear algebra), pairing
 *  F14 a cycle that outlives d .............................................. Z4 (linear algebra)
 *  F15 a cocycle with a coboundary below the death (inside the complex for an
 *      essential bar) ...................................................... C1
 *  F16 a cocycle supported below the birth or above the death, or missing
 *      the birth ............................................................ C2
 *  F17 a cocycle that extends over the death, or is a coboundary at the
 *      birth ......................................................... C3, pairing with the cycle
 *  F18 several bars with the same (b, d): dependent representatives ...... Z3 jointly, pairing matrix
 *  F19 large fields (257, 46337): overflow in coefficient
 *      products ................................................. large-field cases
 *  F20 the distance-matrix path differing from the point path on the same
 *      Euclidean input ................................................ same result
 *  F21 cocycles not those of ripser.py's kind: ripser.py's own cocycles
 *      failing the checker (a checker bug), ours not cohomologous to
 *      ripser.py's at the birth where that is determined ............... ripser_py.json
 *  F22 H0: a 0-cycle on vertices already joined before the death; a 0-cocycle
 *      not constant on the components before the death .................. cycleH0, C1
 *  F23 the geometry the Explorer draws: the noisy circle's loop winds once,
 *      the dogbone's two loops go around different holes, the sphere's H2
 *      cycle is a closed surface ............................................ geometry
 * API
 *  F24 bad options, fields, cutoffs or input not refused before the engine, as
 *      a TypeError or RangeError naming the parameter;
 *      representatives.dims above maxDim refused ..................... errors
 *  F25 Rust results not freed ...... memory
 *  F26 engine refusals not reaching the caller with the engine's own message
 *      and class (RangeError for invalid input, Error for a size limit) ................................... errors
 *  F27 checker blind spots: a broken cycle, the cycle of another bar, a cocycle
 *      missing a simplex or claiming a later death must all be caught ....... checker
 *  F28 the result not plain data (a structured clone or a spread losing an
 *      array), the typed arrays of the wrong kind, materialize() disagreeing
 *      with them; pointCloud(rows) input not giving the same result ........ shape
 *  F29 dims = [] costing the representative work or changing pairs ............ options
 *  F30 memory: a long-lived class in a dense filtration (a 2,000-point noisy
 *      circle at the enclosing radius) aborting the module instead of a
 *      refusal; cycles not falling back to the collapsed filtration ......... memory
 */
import { describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import * as tda from '@topolab/tda';
import { module } from '../dist/load.js';
import { LA_LIMIT, cases, largeFieldCases, dataset } from './fixtures/rips_representatives/inputs.mjs';
import { uniform } from './fixtures/engine_routing/inputs.mjs';
import {
  Filtration, checkCycle, checkCocycle, cycleBarsLinearAlgebra, cycleH0, pairing, invertible,
  isCoboundaryOn, difference, edgeTable
} from './fixtures/rips_representatives/check.mjs';

const __dirname = dirname(fileURLToPath(import.meta.url));
const FIXTURES = join(__dirname, 'fixtures', 'rips_representatives');
const ORACLE = JSON.parse(readFileSync(join(FIXTURES, 'oracle.json'), 'utf8'));
const RIPSER_PY = JSON.parse(readFileSync(join(FIXTURES, 'ripser_py.json'), 'utf8'));

await tda.load();

const triple = (p) => [p.dimension, p.birth, p.death === Infinity ? null : p.death];
const sortTriples = (list) =>
  list.slice().sort((a, b) => a[0] - b[0] || a[1] - b[1] || (a[2] ?? Infinity) - (b[2] ?? Infinity));
function assertSameDiagram(actual, expected, label) {
  assert.equal(actual.length, expected.length, `${label}: pair count`);
  for (let i = 0; i < actual.length; i++) {
    const [a, e] = [actual[i], expected[i]];
    assert.ok(
      a[0] === e[0] && Object.is(a[1], e[1]) && Object.is(a[2], e[2]),
      `${label}: pair ${i} is [${a}], expected [${e}]`
    );
  }
}

/** A case's input ({ points, dim } or { matrix, n }, plain arrays) as the API takes it. */
const inputOf = (input) =>
  input.matrix ? { distances: Float64Array.from(input.matrix) } : { coords: Float64Array.from(input.points), d: input.dim };

/**
 * A diagram's pairs as `{ dimension, birth, death }` objects, dimension after
 * dimension (the 0.2 flat order), and where each dimension starts in that
 * list: pair `pairIndex` of dimension `k` is `pairs[base[k] + pairIndex]`.
 */
function pairList(D) {
  const pairs = [];
  const base = [];
  D.pairs.forEach((p, dimension) => {
    base.push(pairs.length);
    for (let i = 0; i < p.length; i += 2) pairs.push({ dimension, birth: p[i], death: p[i + 1] });
  });
  return { pairs, base };
}

/** A materialized representative as check.mjs reads it: `dimension` beside `dim`. */
const asChecked = (rep) => ({ ...rep, dimension: rep.dim });

/**
 * A result as the checks below read it: the diagram, its pairs as objects
 * (dimension after dimension) with `base`, the representatives as
 * materialize() builds them (plus `dimension`), and the typed arrays.
 */
function shaped(r) {
  const { pairs, base } = pairList(r);
  return {
    kind: r.representatives.kind,
    diagram: r,
    pairs,
    base,
    representatives: tda.materialize(r.representatives).map(asChecked),
    flatRepresentatives: r.representatives
  };
}

function run(c, kind, dims) {
  const representatives = { kind };
  if (dims) representatives.dims = dims;
  return shaped(tda.ripsPersistence(inputOf(c.input), { maxDim: c.maxDim, maxEdgeLength: c.threshold, coeff: c.modulus, representatives }));
}

/** ripsPersistence's pairs without representatives, as objects. */
function plain(c) {
  return pairList(tda.ripsPersistence(inputOf(c.input), { maxDim: c.maxDim, maxEdgeLength: c.threshold, coeff: c.modulus })).pairs;
}

/** The pairs of a diagram as plain arrays, one per dimension (exact, -0 kept). */
const arrays = (D) => D.pairs.map((p) => Array.from(p));

/** F4-F8: bookkeeping of one result. Returns the representatives by pair index. */
function checkBookkeeping(result, kind, dims, label) {
  const { pairs, base, diagram } = result;
  const reps = result.representatives;
  const flat = result.flatRepresentatives;
  const count = reps.length;
  assert.equal(result.kind, kind, `${label}: kind`);
  for (const key of ['dims', 'pairIndex', 'births', 'deaths']) assert.equal(flat[key].length, count, `${label}: ${key} length`);
  assert.equal(flat.simplexOffsets.length, count + 1, `${label}: simplexOffsets length`);
  assert.equal(flat.vertexOffsets.length, count + 1, `${label}: vertexOffsets length`);
  assert.equal(flat.simplexOffsets[0], 0);
  assert.equal(flat.vertexOffsets[0], 0);
  assert.equal(flat.simplexOffsets[count], flat.coefficients.length, `${label}: coefficients length`);
  assert.equal(flat.vertexOffsets[count], flat.vertices.length, `${label}: vertices length`);
  const byPair = new Map();
  for (let i = 0; i < count; i++) {
    const rep = reps[i];
    const k = flat.dims[i];
    const within = flat.pairIndex[i];
    assert.ok(k < diagram.pairs.length && within < diagram.pairs[k].length / 2,
      `${label}: pairIndex ${within} of H${k} out of range`);
    assert.equal(rep.dim, k, `${label}: rep ${i} dim`);
    assert.equal(rep.pairIndex, within, `${label}: rep ${i} pairIndex`);
    const j = base[k] + within;
    assert.ok(!byPair.has(j), `${label}: pair ${j} has two representatives`);
    byPair.set(j, rep);
    const pair = pairs[j];
    assert.equal(rep.dimension, pair.dimension, `${label}: rep ${i} dimension`);
    assert.ok(Object.is(rep.birth, pair.birth) && Object.is(rep.death, pair.death), `${label}: rep ${i} values`);
    assert.ok(Object.is(flat.births[i], pair.birth) && Object.is(flat.deaths[i], pair.death), `${label}: rep ${i} births/deaths`);
    const s0 = flat.simplexOffsets[i];
    const s1 = flat.simplexOffsets[i + 1];
    assert.ok(s1 >= s0, `${label}: simplexOffsets not monotone at ${i}`);
    assert.equal(flat.vertexOffsets[i + 1] - flat.vertexOffsets[i], (s1 - s0) * (rep.dimension + 1), `${label}: rep ${i} vertex count`);
    assert.equal(rep.simplices.length, s1 - s0);
    let at = flat.vertexOffsets[i];
    for (let s = 0; s < rep.simplices.length; s++) {
      assert.equal(rep.coefficients[s], flat.coefficients[s0 + s]);
      for (const v of rep.simplices[s]) assert.equal(v, flat.vertices[at++]);
    }
    const touched = [...new Set(rep.simplices.flat())].sort((a, b) => a - b);
    assert.deepEqual(rep.vertices, touched, `${label}: rep ${i} vertices`);
  }
  // F4-F6: exactly the pairs of the requested dimensions; essential ones for cocycles only.
  const wanted = new Set(dims);
  pairs.forEach((pair, j) => {
    const expected = wanted.has(pair.dimension) && (kind === 'cocycles' || pair.death !== Infinity);
    assert.equal(byPair.has(j), expected,
      `${label}: pair ${j} (H${pair.dimension} [${pair.birth}, ${pair.death})) ${expected ? 'has no' : 'has a'} representative`);
  });
  return byPair;
}

/** F9-F18 on one case: both kinds, every representative, pairing matrices. */
function checkCase(c) {
  const dims = Array.from({ length: c.maxDim + 1 }, (_x, i) => i);
  const cyc = run(c, 'cycles');
  const coc = run(c, 'cocycles');
  const F = new Filtration(c.input, { threshold: c.threshold });
  const p = c.modulus;
  const cycles = checkBookkeeping(cyc, 'cycles', dims, `${c.id} cycles`);
  const cocycles = checkBookkeeping(coc, 'cocycles', dims, `${c.id} cocycles`);
  // F3: one diagram, in the same order, whichever kind.
  assert.deepEqual(arrays(coc.diagram), arrays(cyc.diagram), `${c.id}: pairs depend on the kind`);
  const problems = [];
  for (const rep of cycles.values()) problems.push(...checkCycle(F, rep, p));
  for (const rep of cocycles.values()) problems.push(...checkCocycle(F, rep, p));
  problems.push(...cycleH0(F, [...cycles.values()].filter((r) => r.dimension === 0), p));
  // Bars grouped by value: Z3/Z4 jointly, and the pairing matrix.
  const groups = new Map();
  cyc.pairs.forEach((pair, j) => {
    if (pair.death === Infinity) return;
    const key = `${pair.dimension}:${pair.birth}:${pair.death}`;
    if (!groups.has(key)) groups.set(key, []);
    groups.get(key).push(j);
  });
  let laBars = 0;
  let laSkipped = 0;
  for (const js of groups.values()) {
    const zs = js.map((j) => cycles.get(j));
    const fs = js.map((j) => cocycles.get(j));
    if (!invertible(fs.map((f) => zs.map((z) => pairing(f, z, F.n, p))), p)) {
      problems.push(`${c.id}: pairing matrix of the bars ${js} is singular`);
    }
    if (zs[0].dimension === 0) continue;
    const r = cycleBarsLinearAlgebra(F, zs, p, LA_LIMIT);
    if (r === null) laSkipped += zs.length;
    else {
      laBars += zs.length;
      problems.push(...r.problems);
    }
  }
  assert.deepEqual(problems.slice(0, 10), [], `${c.id}: ${problems.length} problems`);
  return { cyc, coc, laBars, laSkipped };
}

describe('Rips representatives: the Rust core against the oracle and the input', () => {
  test('the oracle was recorded from the Ripser build, and every cycle it returned passed', () => {
    assert.match(ORACLE.recordedWith, /07d79435/);
    assert.equal(ORACLE.summary.problems, 0);
    assert.equal(ORACLE.summary.cases, cases().length);
  });

  let laBars = 0;
  let laSkipped = 0;
  const checked = { cycles: 0, cocycles: 0 };
  for (const c of cases()) {
    test(`${c.id}: diagram (F1-F3) and representatives (F4-F18)`, () => {
      const recorded = ORACLE.cases[c.id];
      assert.ok(recorded, `${c.id}: not in the oracle`);
      const { cyc, coc, laBars: a, laSkipped: b } = checkCase(c);
      laBars += a;
      laSkipped += b;
      checked.cycles += cyc.representatives.length;
      checked.cocycles += coc.representatives.length;
      const got = sortTriples(cyc.pairs.map(triple));
      if (recorded.error) {
        // The old method refused this input (one point); the Rust core takes it.
        assertSameDiagram(got, sortTriples(plain(c).map(triple)), `${c.id} vs ripsPersistence`);
      } else {
        assertSameDiagram(got, recorded.diagram, `${c.id} vs the Ripser build`);
      }
      assertSameDiagram(got, sortTriples(plain(c).map(triple)), `${c.id} vs ripsPersistence`);
    });
  }

  test('the linear-algebra checks ran on the bars the oracle checked', (t) => {
    // The same diagrams and the same size limit as the recording: the same bars.
    let want = 0;
    let wantSkipped = 0;
    for (const c of Object.values(ORACLE.cases)) {
      if (c.error) continue;
      want += c.representatives.laBars;
      wantSkipped += c.representatives.laSkipped;
    }
    t.diagnostic(`cycles and cocycles checked: ${checked.cycles} and ${checked.cocycles}; Z3/Z4 by linear algebra on ${laBars} bars (H1 and up), ${laSkipped} skipped`);
    assert.equal(laBars, want);
    assert.equal(laSkipped, wantSkipped);
    assert.ok(laSkipped <= 1);
  });

  for (const c of largeFieldCases()) {
    test(`${c.id}: fields above the old limit (F19)`, () => {
      const { cyc } = checkCase(c);
      assertSameDiagram(sortTriples(cyc.pairs.map(triple)), sortTriples(plain(c).map(triple)), c.id);
    });
  }

  test('the distance-matrix path returns what the point path returns (F20)', () => {
    const c = cases().find((x) => x.id === 'noisy_circle_2d/inf');
    const m = cases().find((x) => x.id === 'noisy_circle_2d/matrix');
    for (const kind of ['cycles', 'cocycles']) {
      const a = run(c, kind);
      const b = run(m, kind);
      assert.deepEqual(arrays(b.diagram), arrays(a.diagram));
      for (const key of ['dims', 'pairIndex', 'births', 'deaths', 'simplexOffsets', 'vertexOffsets', 'vertices', 'coefficients']) {
        assert.deepEqual(Array.from(b.flatRepresentatives[key]), Array.from(a.flatRepresentatives[key]), `${kind} ${key}`);
      }
    }
  });

  test('asking for fewer dimensions changes neither the pairs nor the other representatives (F3, F29)', () => {
    const c = cases().find((x) => x.id === 'sphere_3d_first50/maxdim2/0.45');
    for (const kind of ['cycles', 'cocycles']) {
      const all = run(c, kind);
      const none = run(c, kind, []);
      const h1 = run(c, kind, [1]);
      const h02 = run(c, kind, [2, 0]);
      for (const r of [none, h1, h02]) assert.deepEqual(arrays(r.diagram), arrays(all.diagram));
      assert.equal(none.representatives.length, 0);
      assert.equal(none.flatRepresentatives.vertices.length, 0);
      const pick = (r, dims) => r.representatives.filter((x) => dims.includes(x.dimension));
      assert.deepEqual(h1.representatives, pick(all, [1]));
      assert.deepEqual(h02.representatives, pick(all, [0, 2]));
      // Dimensions above maxDim are refused.
      assert.throws(() => run(c, kind, [1, 7]),
        { name: 'RangeError', message: 'representatives.dims[1] must be an integer from 0 to 2, got 7' });
    }
  });

  test('result shape: the diagram and typed arrays, plain data; materialize() builds the objects (F28)', () => {
    // The result is a diagram with `representatives`: no lazy object fields,
    // nothing non-enumerable; the objects come from materialize().
    const c = cases().find((x) => x.id === 'octagon/inf');
    const r = tda.ripsPersistence(inputOf(c.input), {
      maxDim: c.maxDim, maxEdgeLength: c.threshold, coeff: c.modulus, representatives: { kind: 'cycles' }
    });
    assert.deepEqual(Object.keys(r), ['pairs', 'scale', 'coeff', 'representatives']);
    assert.ok(r.pairs.every((p) => p instanceof Float64Array));
    assert.equal(r.scale, 'edgeLength');
    assert.equal(r.coeff, 2);
    const reps = r.representatives;
    assert.deepEqual(Object.keys(reps),
      ['kind', 'dims', 'pairIndex', 'births', 'deaths', 'simplexOffsets', 'vertexOffsets', 'vertices', 'coefficients']);
    assert.equal(reps.kind, 'cycles');
    assert.ok(reps.dims instanceof Uint8Array);
    for (const key of ['pairIndex', 'simplexOffsets', 'vertexOffsets']) assert.ok(reps[key] instanceof Uint32Array, key);
    for (const key of ['births', 'deaths']) assert.ok(reps[key] instanceof Float64Array, key);
    assert.ok(reps.vertices instanceof Int32Array);
    assert.ok(reps.coefficients instanceof Int32Array);
    // A structured clone (a worker message) and a spread keep every array.
    const clone = structuredClone(r);
    assert.deepEqual(clone, r);
    for (const key of Object.keys(reps)) assert.deepEqual(clone.representatives[key], reps[key], key);
    assert.deepEqual(tda.materialize({ ...reps }), tda.materialize(reps));
    const objects = tda.materialize(reps);
    assert.equal(objects.length, reps.pairIndex.length);
    for (const o of objects) {
      assert.deepEqual(Object.keys(o), ['dim', 'pairIndex', 'birth', 'death', 'simplices', 'coefficients', 'vertices']);
    }
    // The defaults (representatives: true is every dimension's cycles; maxDim
    // 1, no cutoff, Z/2) and a point cloud from rows give the same result.
    const rows = [];
    for (let i = 0; i < c.input.points.length; i += 2) rows.push([c.input.points[i], c.input.points[i + 1]]);
    const t = tda.ripsPersistence(tda.pointCloud(rows), { representatives: true });
    assert.deepEqual(t, r);
    // Coordinates are a Float64Array: a plain array is refused, not converted.
    assert.throws(() => tda.ripsPersistence({ coords: c.input.points, d: 2 }, { representatives: true }),
      { name: 'TypeError', message: 'points.coords must be a Float64Array, got an array; pointCloud(rows) builds a point cloud from one array of numbers per point' });
  });

  test('ripser.py: its cocycles pass our checker, pair with our cycles, and are cohomologous to ours at the birth (F21)', (t) => {
    let checkedCohomologous = 0;
    let undetermined = 0;
    for (const c of RIPSER_PY.cases) {
      const input = c.source.dataset ? dataset(c.source.dataset, c.source.first) : { points: c.source.points, dim: c.source.dim };
      const p = c.coeff;
      const table = edgeTable(input);
      const F64 = new Filtration(input, { table });
      const F32 = new Filtration(input, { table, round: Math.fround });
      const n = F64.n;
      const opts = (kind) => ({ maxDim: c.maxdim, maxEdgeLength: Infinity, coeff: p, representatives: { kind } });
      const cyc = shaped(tda.ripsPersistence(inputOf(input), opts('cycles')));
      const coc = shaped(tda.ripsPersistence(inputOf(input), opts('cocycles')));
      // Same diagram, up to ripser.py's float32 values.
      const ours = sortTriples(cyc.pairs.map((q) => [q.dimension, Math.fround(q.birth), q.death === Infinity ? null : Math.fround(q.death)]))
        .filter(([, b, d]) => d === null || d > b);
      const theirs = sortTriples(c.dgms.flatMap((dgm, k) => dgm.map(([b, d]) => [k, b, d])));
      assertSameDiagram(ours, theirs, `${c.id}: float32 diagram`);
      for (let k = 1; k <= c.maxdim; k++) {
        // ripser.py's cocycles as representatives on its float32 filtration.
        const rip = c.dgms[k].map(([b, d], i) => ({
          dimension: k, birth: b, death: d === null ? Infinity : d,
          simplices: c.cocycles[k][i].map((row) => row.slice(0, k + 1).sort((x, y) => x - y)),
          coefficients: c.cocycles[k][i].map((row) => (row[k + 1] > p / 2 ? row[k + 1] - p : row[k + 1]))
        }));
        for (const f of rip) assert.deepEqual(checkCocycle(F32, f, p), [], `${c.id}: a ripser.py cocycle fails the checker`);
        // Group both sides by float32 bar value.
        const groups = new Map();
        const key = (b, d) => `${b}:${d}`;
        for (const f of rip) {
          const kk = key(f.birth, f.death);
          if (!groups.has(kk)) groups.set(kk, { rip: [], z: [], f: [] });
          groups.get(kk).rip.push(f);
        }
        cyc.representatives.filter((z) => z.dimension === k).forEach((z) => {
          const kk = key(Math.fround(z.birth), Math.fround(z.death));
          if (groups.has(kk)) groups.get(kk).z.push(z);
        });
        coc.representatives.filter((f) => f.dimension === k).forEach((f) => {
          const kk = key(Math.fround(f.birth), f.death === Infinity ? Infinity : Math.fround(f.death));
          if (groups.has(kk)) groups.get(kk).f.push(f);
        });
        for (const [kk, grp] of groups) {
          assert.equal(grp.f.length, grp.rip.length, `${c.id} H${k} ${kk}: multiplicity`);
          if (grp.rip[0].death === Infinity) continue;
          assert.equal(grp.z.length, grp.rip.length, `${c.id} H${k} ${kk}: multiplicity`);
          // Pairing with our cycles: certifies ripser.py's cocycles are not
          // coboundaries at the birth, bar by bar and jointly.
          assert.ok(invertible(grp.rip.map((f) => grp.z.map((z) => pairing(f, z, n, p))), p),
            `${c.id} H${k} ${kk}: ripser.py's cocycles pair singularly with our cycles`);
          // Cohomologous at the birth, where that is determined: one bar of
          // this birth value with death >= d, and the same K_b on both sides.
          const ours64 = grp.f[0];
          const b64 = ours64.birth;
          const sameBirth = cyc.pairs.filter((q) => q.dimension === k && q.birth === b64 && q.death >= ours64.death).length;
          let sameKb = true;
          for (let i = 0; i < n && sameKb; i++) {
            for (let j = i + 1; j < n; j++) {
              if ((F64.edge(i, j) <= b64) !== (F32.edge(i, j) <= grp.rip[0].birth)) {
                sameKb = false;
                break;
              }
            }
          }
          if (grp.rip.length !== 1 || sameBirth !== 1 || !sameKb) {
            undetermined++;
            continue;
          }
          const diff = difference(ours64, grp.rip[0], n, p);
          assert.ok(isCoboundaryOn(F64, diff, b64, p), `${c.id} H${k} [${b64}, ${ours64.death}): not cohomologous to ripser.py's at the birth`);
          checkedCohomologous++;
        }
      }
    }
    t.diagnostic(`ripser.py: ${checkedCohomologous} bars cohomologous to ours at the birth, ${undetermined} undetermined (repeated birth value)`);
    assert.ok(checkedCohomologous >= 150, `only ${checkedCohomologous} bars compared (${undetermined} undetermined)`);
  });

  test('the checker catches broken representatives (F27)', () => {
    const c = cases().find((x) => x.id === 'dogbone_2d/inf/p5');
    const F = new Filtration(c.input, { threshold: c.threshold });
    const p = c.modulus;
    const cyc = run(c, 'cycles').representatives.filter((r) => r.dimension === 1);
    const coc = run(c, 'cocycles').representatives.filter((r) => r.dimension === 1);
    const z = cyc.reduce((a, x) => (x.birth > a.birth ? x : a));
    // pairIndex counts within H1 on both sides: the same bar.
    const f = coc.find((x) => x.pairIndex === z.pairIndex);
    assert.deepEqual(checkCycle(F, z, p), []);
    assert.deepEqual(checkCocycle(F, f, p), []);
    const drop = (r) => ({ ...r, simplices: r.simplices.slice(1), coefficients: r.coefficients.slice(1) });
    assert.notDeepEqual(checkCycle(F, drop(z), p), [], 'a cycle missing a simplex');
    assert.notDeepEqual(checkCycle(F, { ...z, coefficients: z.coefficients.map((x, i) => (i === 0 ? -x : x)) }, p), [], 'a sign flipped over Z/5');
    const other = cyc.find((x) => x.death !== z.death);
    assert.notDeepEqual(cycleBarsLinearAlgebra(F, [{ ...other, birth: z.birth, death: z.death }], p).problems, [], 'the cycle of another bar');
    assert.notDeepEqual(cycleBarsLinearAlgebra(F, [{ ...z, death: z.death * 1.5 }], p).problems, [], 'a later death');
    assert.notDeepEqual(checkCocycle(F, drop(f), p), [], 'a cocycle missing a simplex');
    assert.notDeepEqual(checkCocycle(F, { ...f, death: f.death * 1.5 }, p), [], 'a cocycle claiming a later death');
    assert.notDeepEqual(checkCocycle(F, { ...f, death: (f.birth + f.death) / 2 }, p), [], 'a cocycle claiming an earlier death');
    // A cocycle vanishes on the cycles of the bars born before it (they live
    // below its birth): the pairing tells bars apart.
    const earlier = cyc.filter((x) => x.birth < f.birth);
    assert.ok(earlier.length > 0);
    for (const x of earlier) assert.equal(pairing(f, x, F.n, p), 0);
    assert.notEqual(pairing(f, z, F.n, p), 0);
  });

  describe('geometry the Explorer draws (F23)', () => {
    const loopAdjacency = (rep) => {
      const adjacency = new Map();
      for (const [u, v] of rep.simplices) {
        if (!adjacency.has(u)) adjacency.set(u, []);
        if (!adjacency.has(v)) adjacency.set(v, []);
        adjacency.get(u).push(v);
        adjacency.get(v).push(u);
      }
      return adjacency;
    };
    const windingNumber = (rep, points, dim, cx, cy) => {
      const adjacency = loopAdjacency(rep);
      for (const neighbours of adjacency.values()) if (neighbours.length !== 2) return null;
      const start = adjacency.keys().next().value;
      let previous = -1;
      let current = start;
      let total = 0;
      let steps = 0;
      do {
        const [a, b] = adjacency.get(current);
        const next = a === previous ? b : a;
        let delta =
          Math.atan2(points[next * dim + 1] - cy, points[next * dim] - cx) -
          Math.atan2(points[current * dim + 1] - cy, points[current * dim] - cx);
        while (delta > Math.PI) delta -= 2 * Math.PI;
        while (delta < -Math.PI) delta += 2 * Math.PI;
        total += delta;
        previous = current;
        current = next;
        steps++;
      } while (current !== start && steps <= adjacency.size + 1);
      if (steps !== adjacency.size) return null;
      return total / (2 * Math.PI);
    };
    const centroidOf = (indices, points, dim) => {
      let cx = 0;
      let cy = 0;
      for (const index of indices) {
        cx += points[index * dim];
        cy += points[index * dim + 1];
      }
      return [cx / indices.length, cy / indices.length];
    };

    test('the noisy circle\'s long H1 bar is a simple loop winding once around the cloud', () => {
      const { points, dim } = dataset('noisy_circle_2d');
      const r = shaped(tda.ripsPersistence(inputOf({ points, dim }), { maxDim: 1, representatives: { dims: [1] } }));
      assert.equal(r.representatives.length, 1, 'the fixture is documented H1 = 1');
      const centroid = centroidOf([...Array(points.length / dim).keys()], points, dim);
      const winding = windingNumber(r.representatives[0], points, dim, centroid[0], centroid[1]);
      assert.ok(winding !== null, 'not a single closed walk');
      assert.ok(Math.abs(Math.abs(winding) - 1) < 1e-6, `winding number ${winding}`);
    });

    test('the dogbone\'s two significant H1 bars are simple loops around different holes', () => {
      const { points, dim } = dataset('dogbone_2d');
      const r = shaped(tda.ripsPersistence(inputOf({ points, dim }), { maxDim: 1, representatives: { dims: [1] } }));
      const h1 = r.representatives.slice().sort((a, b) => (b.death - b.birth) - (a.death - a.birth));
      const persistence = h1.map((rep) => rep.death - rep.birth);
      assert.ok(h1.length === 2 || persistence[1] > 2 * persistence[2], `no clean gap: ${persistence}`);
      const [first, second] = h1;
      for (const loop of [first, second]) {
        const own = centroidOf(loop.vertices, points, dim);
        const winding = windingNumber(loop, points, dim, own[0], own[1]);
        assert.ok(winding !== null && Math.abs(Math.abs(winding) - 1) < 1e-6, `winding ${winding} about its own centroid`);
      }
      const c1 = centroidOf(first.vertices, points, dim);
      const c2 = centroidOf(second.vertices, points, dim);
      assert.ok(Math.abs(windingNumber(first, points, dim, c2[0], c2[1])) < 1e-6, 'the loops enclose the same hole');
      assert.ok(Math.abs(windingNumber(second, points, dim, c1[0], c1[1])) < 1e-6, 'the loops enclose the same hole');
    });

    test('the sphere\'s H2 bar is a closed surface of triangles', () => {
      const { points, dim } = dataset('sphere_3d');
      const r = shaped(tda.ripsPersistence(inputOf({ points, dim }), { maxDim: 2, representatives: { dims: [2] } }));
      assert.equal(r.representatives.length, 1, 'the fixture is documented H2 = 1');
      const [surface] = r.representatives;
      const F = new Filtration({ points, dim });
      assert.deepEqual(checkCycle(F, surface, 2), []);
      assert.ok(surface.simplices.length >= 4);
    });
  });

  test('invalid options and input are refused before the engine (F24)', () => {
    const pts = { coords: Float64Array.from([0, 0, 1, 0, 0, 1, 1, 1]), d: 2 };
    const bad = (fn, name, message) => assert.throws(fn, { name, message }, message);
    const reps = (representatives, more = {}) => () => tda.ripsPersistence(pts, { maxDim: 1, representatives, ...more });
    bad(reps({ kind: 'chains' }), 'RangeError', 'representatives.kind must be "cycles" or "cocycles", got "chains"');
    bad(reps({ dims: 1 }), 'TypeError', 'representatives.dims must be an array of integers, got number 1');
    bad(reps({ dims: [-1] }), 'RangeError', 'representatives.dims[0] must be an integer from 0 to 1, got -1');
    bad(reps({ dims: [1.5] }), 'RangeError', 'representatives.dims[0] must be an integer from 0 to 1, got 1.5');
    bad(reps({ dims: [2] }), 'RangeError', 'representatives.dims[0] must be an integer from 0 to 1, got 2');
    // A hole or an entry that is not a number is refused, named by its index.
    const hole = [0, 1];
    delete hole[1];
    bad(reps({ dims: hole }), 'TypeError', 'representatives.dims[1] must be a number, got undefined');
    bad(reps({ dims: [0, '1'] }), 'TypeError', 'representatives.dims[1] must be a number, got string 1');
    bad(reps('cycles'), 'TypeError', 'representatives must be an object, got string cycles');
    bad(() => tda.ripsPersistence(pts, 'cycles'), 'TypeError', 'opts must be an object, got string cycles');
    for (const m of [4, 2.5, 2147483659]) {
      bad(reps(true, { coeff: m }), 'RangeError', `coeff must be a prime from 2 to 2147483647, got ${m}`);
    }
    // Past the 0.2 bound (46337): accepted now.
    assert.equal(reps(true, { coeff: 46349 })().coeff, 46349);
    bad(reps(true, { maxEdgeLength: -1 }), 'RangeError', 'maxEdgeLength must be non-negative, got -1');
    bad(reps(true, { maxEdgeLength: NaN }), 'RangeError', 'maxEdgeLength must be non-negative, got NaN');
    bad(() => tda.ripsPersistence({ coords: Float64Array.of(0, 0, 1), d: 2 }, { representatives: true }), 'RangeError',
      'points.coords must hold a positive whole number of points of 2 coordinates, got length 3');
    bad(() => tda.ripsPersistence({ coords: Float64Array.of(0, NaN, 1, 1), d: 2 }, { representatives: true }), 'RangeError',
      'points.coords[1] must be finite, got NaN');
    bad(reps(true, { maxDim: -1 }), 'RangeError', 'maxDim must be an integer from 0 to 9, got -1');
    bad(() => tda.ripsPersistence({ distances: Float64Array.of(0, 1, 1) }, { representatives: true }), 'RangeError',
      'points.distances must hold n × n entries for a positive integer n, got length 3');
    bad(() => tda.ripsPersistence({ distances: Float64Array.of(0, NaN, NaN, 0) }, { representatives: true }), 'RangeError',
      'points.distances[1] must not be NaN');
  });

  test('the vendored-Ripser methods and the 0.2 representative methods are gone (migration)', () => {
    const m = module();
    for (const name of [
      'computeRipsPersistenceRipserWithRepresentatives',
      'computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix'
    ]) {
      assert.equal(tda[name], undefined, `${name} is still exported by the package`);
      assert.equal(m[name], undefined, `${name} is still exported by the module`);
    }
    for (const name of ['computeRipsPersistenceWithRepresentatives', 'computeRipsPersistenceWithRepresentativesFromDistanceMatrix']) {
      assert.equal(tda[name], undefined, `${name} is still exported by the package`);
    }
    // What ripsPersistence calls.
    assert.equal(typeof m.ripsRepresentativesFlat, 'function');
    assert.equal(typeof m.ripsRepresentativesFromDistanceMatrixFlat, 'function');
  });

  test('past the memory bound: cocycles are refused, cycles fall back to the collapse, the module lives on (F30)', () => {
    const u = uniform(2000);
    const points = [];
    while (points.length < 4000) {
      const x = 2 * u() - 1;
      const y = 2 * u() - 1;
      const r2 = x * x + y * y;
      if (r2 > 1 || r2 < 1e-6) continue;
      const s = (1 + 0.1 * (2 * u() - 1)) / Math.sqrt(r2);
      points.push(s * x, s * y);
    }
    const input = { coords: Float64Array.from(points), d: 2 };
    // A size limit: a RangeError with the engine's message.
    assert.throws(
      () => tda.ripsPersistence(input, { maxDim: 1, representatives: { kind: 'cocycles', dims: [1] } }),
      { name: 'RangeError', message: /^input too large: the cohomology reduction of dimension 1 outgrew 256 MiB/ }
    );
    const r = shaped(tda.ripsPersistence(input, { maxDim: 1, representatives: { dims: [1] } }));
    const plainPairs = sortTriples(pairList(tda.ripsPersistence(input, { maxDim: 1 })).pairs.map(triple));
    assertSameDiagram(sortTriples(r.pairs.map(triple)), plainPairs, 'collapsed fallback');
    const F = new Filtration({ points, dim: 2 });
    const long = r.representatives.reduce((a, x) => (x.death - x.birth > a.death - a.birth ? x : a));
    assert.deepEqual(checkCycle(F, long, 2), []);
    assert.equal(r.representatives.length, r.pairs.filter((q) => q.dimension === 1 && q.death !== Infinity).length);
    // The module still answers.
    assert.equal(pairList(tda.ripsPersistence({ coords: Float64Array.of(0, 0, 1, 0), d: 2 }, { representatives: true })).pairs.length, 2);
  });

  test('engine refusals reach the caller with the engine\'s message (F26)', async () => {
    // The TypeScript check refuses a negative distance first, naming the entry.
    assert.throws(
      () => tda.ripsPersistence({ distances: Float64Array.of(0, -1, -1, 0) }, { representatives: true }),
      { name: 'RangeError', message: 'points.distances[2] (row 1, column 0) must be non-negative or Infinity, got -1' }
    );
    // The engine's own refusal, through the wrapper's call(): a RangeError with
    // the Rust core's message, no prefix.
    const { call } = await import('../dist/load.js');
    assert.throws(
      () => call((m) => m.ripsRepresentativesFromDistanceMatrixFlat(Float64Array.of(0, -1, -1, 0), 2, 1, Infinity, 2, 0, 3, 0)),
      { name: 'RangeError', message: 'invalid input: distance (1, 0) must be non-negative, got -1' }
    );
  });
});
