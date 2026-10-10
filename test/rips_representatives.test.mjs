/**
 * Rips persistence with representatives, end to end through the public API:
 * computeRipsPersistenceWithRepresentatives(+FromDistanceMatrix), the Rust
 * core's cycles (homology) and cocycles (cohomology).
 *
 * Oracles:
 *   - test/fixtures/rips_representatives/oracle.json, recorded by record.mjs
 *     from a build whose representative methods still ran the vendored
 *     Ripser (feat/engine-routing at 07d79435): every diagram, and the check
 *     of every cycle that build returned (all 2816 passed).
 *   - The input itself, through check.mjs: every representative is checked
 *     as a cycle or cocycle of the bar it claims, with linear algebra over
 *     Z/p where a condition is not local.
 *   - ripser.py 0.6.15 (ripser_py.json, written by ripser_py.py): its
 *     cocycles on the same distance matrices, checked by the same checker on
 *     its float32 filtration, paired with our cycles and compared with our
 *     cocycles.
 *
 * FAILURE LIST, written before the Rust representatives. "how" names the check.
 * Diagram
 *  F1  a pair lost, gained or moved by one bit against the old (Ripser) build .. oracle
 *  F2  a pair differing from computeRipsPersistence on the same input
 *      (collapse vs no collapse, field, threshold) .................. computeRipsPersistence
 *  F3  the diagram depending on the kind or on the dimensions asked for .... all kinds
 * Bookkeeping
 *  F4  a finite pair of a requested dimension with no representative or two ... counts
 *  F5  a representative of a dimension not asked for or above maxDim ......... counts
 *  F6  essential classes: cocycles must have one each, cycles none .......... counts
 *  F7  pairIndex out of range or pointing at another bar (dimension, birth,
 *      death disagree) ............................................... pairIndex
 *  F8  offsets not monotone, arrays of the wrong length, the lazy objects
 *      disagreeing with the flat arrays ..................................... flat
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
 *  F19 fields above the old limit (257, 46337): overflow in coefficient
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
 *  F24 bad options, fields, thresholds or input not refused as ValidationError .. errors
 *  F25 Rust results not freed (the C ABI result is owned by one C++ object) ...... memory
 *  F26 engine refusals (too large) losing the method's prefix ................ errors
 *  F27 checker blind spots: a broken cycle, the cycle of another bar, a cocycle
 *      missing a simplex or claiming a later death must all be caught ....... checker
 *  F28 JSON / spread of the result showing the typed arrays, or the lazy
 *      representatives not materializing once (since the flat API: the result
 *      is the kind and typed arrays, the objects come from materialize()) ...... shape
 *  F29 dimensions = [] costing the representative work or changing pairs ...... options
 *  F30 memory: a long-lived class in a dense filtration (a 2,000-point noisy
 *      circle at the enclosing radius) aborting the module instead of a
 *      refusal; cycles not falling back to the collapsed filtration ......... memory
 */
import { after, before, describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { GudhiPersistentCohomology, materialize } from '../dist/persistent_cohomology.js';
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

/**
 * A result as the checks below read it. Since the flat API (merged) the
 * methods return `RipsRepresentatives`, typed arrays only: `materialize()`
 * gives the pairs and the representatives as the objects these checks were
 * written for, and the typed arrays are what `flatPairs` and
 * `flatRepresentatives` were.
 */
function shaped(r) {
  return { kind: r.kind, pairs: materialize(r.pairs), representatives: materialize(r), flatPairs: r.pairs, flatRepresentatives: r };
}

function run(g, c, kind, dimensions) {
  const options = { kind };
  if (dimensions) options.dimensions = dimensions;
  return shaped(c.input.matrix
    ? g.computeRipsPersistenceWithRepresentativesFromDistanceMatrix(c.input.matrix, c.input.n, c.maxDim, c.threshold, c.modulus, options)
    : g.computeRipsPersistenceWithRepresentatives(c.input.points, c.input.dim, c.maxDim, c.threshold, c.modulus, options));
}

/** computeRipsPersistence's pairs as objects (it returns a Float64Array since the flat API). */
function plain(g, c) {
  return materialize(c.input.matrix
    ? g.computeRipsPersistenceFromDistanceMatrix(c.input.matrix, c.input.n, c.maxDim, c.threshold, c.modulus)
    : g.computeRipsPersistence(c.input.points, c.input.dim, c.maxDim, c.threshold, c.modulus));
}

/** F4-F8: bookkeeping of one result. Returns the representatives by pair index. */
function checkBookkeeping(result, kind, dims, label) {
  const { pairs } = result;
  const reps = result.representatives;
  const flat = result.flatRepresentatives;
  const count = reps.length;
  assert.equal(result.kind, kind, `${label}: kind`);
  assert.equal(flat.pairIndex.length, count, `${label}: pairIndex length`);
  assert.equal(flat.simplexOffsets.length, count + 1, `${label}: simplexOffsets length`);
  assert.equal(flat.vertexOffsets.length, count + 1, `${label}: vertexOffsets length`);
  assert.equal(flat.simplexOffsets[0], 0);
  assert.equal(flat.vertexOffsets[0], 0);
  assert.equal(flat.simplexOffsets[count], flat.coefficients.length, `${label}: coefficients length`);
  assert.equal(flat.vertexOffsets[count], flat.vertices.length, `${label}: vertices length`);
  const byPair = new Map();
  for (let i = 0; i < count; i++) {
    const rep = reps[i];
    const j = flat.pairIndex[i];
    assert.ok(j < pairs.length, `${label}: pairIndex ${j} out of range`);
    assert.equal(rep.pairIndex, j, `${label}: rep ${i} pairIndex`);
    assert.ok(!byPair.has(j), `${label}: pair ${j} has two representatives`);
    byPair.set(j, rep);
    const pair = pairs[j];
    assert.equal(rep.dimension, pair.dimension, `${label}: rep ${i} dimension`);
    assert.ok(Object.is(rep.birth, pair.birth) && Object.is(rep.death, pair.death), `${label}: rep ${i} values`);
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
function checkCase(g, c) {
  const dims = Array.from({ length: c.maxDim + 1 }, (_x, i) => i);
  const cyc = run(g, c, 'cycles');
  const coc = run(g, c, 'cocycles');
  const F = new Filtration(c.input, { threshold: c.threshold });
  const p = c.modulus;
  const cycles = checkBookkeeping(cyc, 'cycles', dims, `${c.id} cycles`);
  const cocycles = checkBookkeeping(coc, 'cocycles', dims, `${c.id} cocycles`);
  // F3: one diagram, in the same order, whichever kind.
  assert.deepEqual(Array.from(coc.flatPairs), Array.from(cyc.flatPairs), `${c.id}: pairs depend on the kind`);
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
  let g;
  before(async () => {
    g = new GudhiPersistentCohomology();
    await g.initialize();
  });
  after(() => g.dispose());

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
      const { cyc, coc, laBars: a, laSkipped: b } = checkCase(g, c);
      laBars += a;
      laSkipped += b;
      checked.cycles += cyc.representatives.length;
      checked.cocycles += coc.representatives.length;
      const got = sortTriples(cyc.pairs.map(triple));
      if (recorded.error) {
        // The old method refused this input (one point); the Rust core takes it.
        assertSameDiagram(got, sortTriples(plain(g, c).map(triple)), `${c.id} vs computeRipsPersistence`);
      } else {
        assertSameDiagram(got, recorded.diagram, `${c.id} vs the Ripser build`);
      }
      assertSameDiagram(got, sortTriples(plain(g, c).map(triple)), `${c.id} vs computeRipsPersistence`);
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
      const { cyc } = checkCase(g, c);
      assertSameDiagram(sortTriples(cyc.pairs.map(triple)), sortTriples(plain(g, c).map(triple)), c.id);
    });
  }

  test('the distance-matrix path returns what the point path returns (F20)', () => {
    const c = cases().find((x) => x.id === 'noisy_circle_2d/inf');
    const m = cases().find((x) => x.id === 'noisy_circle_2d/matrix');
    for (const kind of ['cycles', 'cocycles']) {
      const a = run(g, c, kind);
      const b = run(g, m, kind);
      assert.deepEqual(Array.from(b.flatPairs), Array.from(a.flatPairs));
      for (const key of ['pairIndex', 'simplexOffsets', 'vertexOffsets', 'vertices', 'coefficients']) {
        assert.deepEqual(Array.from(b.flatRepresentatives[key]), Array.from(a.flatRepresentatives[key]), `${kind} ${key}`);
      }
    }
  });

  test('asking for fewer dimensions changes neither the pairs nor the other representatives (F3, F29)', () => {
    const c = cases().find((x) => x.id === 'sphere_3d_first50/maxdim2/0.45');
    for (const kind of ['cycles', 'cocycles']) {
      const all = run(g, c, kind);
      const none = run(g, c, kind, []);
      const h1 = run(g, c, kind, [1]);
      const h02 = run(g, c, kind, [2, 0]);
      for (const r of [none, h1, h02]) assert.deepEqual(Array.from(r.flatPairs), Array.from(all.flatPairs));
      assert.equal(none.representatives.length, 0);
      assert.equal(none.flatRepresentatives.vertices.length, 0);
      const pick = (r, dims) => r.representatives.filter((x) => dims.includes(x.dimension));
      assert.deepEqual(h1.representatives, pick(all, [1]));
      assert.deepEqual(h02.representatives, pick(all, [0, 2]));
      // Dimensions above maxDim are ignored, as before.
      assert.deepEqual(run(g, c, kind, [1, 7]).representatives, h1.representatives);
    }
  });

  test('result shape: the kind and typed arrays, plain data; materialize() builds the objects (F28)', () => {
    // Since the flat API (merged) the result is RipsRepresentatives: no lazy
    // object fields, nothing non-enumerable; the objects come from materialize().
    const c = cases().find((x) => x.id === 'octagon/inf');
    const r = g.computeRipsPersistenceWithRepresentatives(c.input.points, c.input.dim, c.maxDim, c.threshold, c.modulus, { kind: 'cycles' });
    assert.deepEqual(Object.keys(r), ['kind', 'pairs', 'pairIndex', 'simplexOffsets', 'vertexOffsets', 'vertices', 'coefficients']);
    assert.ok(r.pairs instanceof Float64Array);
    for (const key of ['pairIndex', 'simplexOffsets', 'vertexOffsets']) assert.ok(r[key] instanceof Uint32Array, key);
    assert.ok(r.vertices instanceof Int32Array);
    assert.ok(r.coefficients instanceof Int32Array);
    // A structured clone (a worker message) and a spread keep every array.
    const clone = structuredClone(r);
    for (const key of Object.keys(r)) assert.deepEqual(clone[key], r[key], key);
    assert.deepEqual(materialize({ ...r }), materialize(r));
    assert.equal(materialize(r).length, r.pairIndex.length);
    // Typed-array input gives the same result.
    const t = g.computeRipsPersistenceWithRepresentatives(Float64Array.from(c.input.points), 2, 1);
    assert.deepEqual(Array.from(t.pairs), Array.from(r.pairs));
    assert.deepEqual(materialize(t), materialize(r));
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
      const cyc = shaped(g.computeRipsPersistenceWithRepresentatives(input.points, input.dim, c.maxdim, Infinity, p, { kind: 'cycles' }));
      const coc = shaped(g.computeRipsPersistenceWithRepresentatives(input.points, input.dim, c.maxdim, Infinity, p, { kind: 'cocycles' }));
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
    const cyc = run(g, c, 'cycles').representatives.filter((r) => r.dimension === 1);
    const coc = run(g, c, 'cocycles').representatives.filter((r) => r.dimension === 1);
    const z = cyc.reduce((a, x) => (x.birth > a.birth ? x : a));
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
      const r = shaped(g.computeRipsPersistenceWithRepresentatives(points, dim, 1, Infinity, 2, { dimensions: [1] }));
      assert.equal(r.representatives.length, 1, 'the fixture is documented H1 = 1');
      const centroid = centroidOf([...Array(points.length / dim).keys()], points, dim);
      const winding = windingNumber(r.representatives[0], points, dim, centroid[0], centroid[1]);
      assert.ok(winding !== null, 'not a single closed walk');
      assert.ok(Math.abs(Math.abs(winding) - 1) < 1e-6, `winding number ${winding}`);
    });

    test('the dogbone\'s two significant H1 bars are simple loops around different holes', () => {
      const { points, dim } = dataset('dogbone_2d');
      const r = shaped(g.computeRipsPersistenceWithRepresentatives(points, dim, 1, Infinity, 2, { dimensions: [1] }));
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
      const r = shaped(g.computeRipsPersistenceWithRepresentatives(points, dim, 2, Infinity, 2, { dimensions: [2] }));
      assert.equal(r.representatives.length, 1, 'the fixture is documented H2 = 1');
      const [surface] = r.representatives;
      const F = new Filtration({ points, dim });
      assert.deepEqual(checkCycle(F, surface, 2), []);
      assert.ok(surface.simplices.length >= 4);
    });
  });

  test('invalid options and input are refused before the engine (F24)', () => {
    const pts = [0, 0, 1, 0, 0, 1, 1, 1];
    const bad = (fn, re) => assert.throws(fn, (e) => e.name === 'ValidationError' && re.test(e.message), String(re));
    bad(() => g.computeRipsPersistenceWithRepresentatives(pts, 2, 1, Infinity, 2, { kind: 'chains' }), /kind must be 'cycles' or 'cocycles'/);
    bad(() => g.computeRipsPersistenceWithRepresentatives(pts, 2, 1, Infinity, 2, { dimensions: 1 }), /dimensions must be an array/);
    bad(() => g.computeRipsPersistenceWithRepresentatives(pts, 2, 1, Infinity, 2, { dimensions: [-1] }), /non-negative integers/);
    bad(() => g.computeRipsPersistenceWithRepresentatives(pts, 2, 1, Infinity, 2, { dimensions: [1.5] }), /non-negative integers/);
    bad(() => g.computeRipsPersistenceWithRepresentatives(pts, 2, 1, Infinity, 2, 'cycles'), /options must be an object/);
    for (const m of [4, 46349, 2.5]) bad(() => g.computeRipsPersistenceWithRepresentatives(pts, 2, 1, Infinity, m), /modulus must be a prime integer in \[2, 46337\]/);
    bad(() => g.computeRipsPersistenceWithRepresentatives(pts, 2, 1, -1), /threshold/);
    bad(() => g.computeRipsPersistenceWithRepresentatives(pts, 2, 1, NaN), /threshold/);
    bad(() => g.computeRipsPersistenceWithRepresentatives([0, 0, 1], 2, 1), /multiple of dimension/);
    bad(() => g.computeRipsPersistenceWithRepresentatives([0, NaN, 1, 1], 2, 1), /finite/);
    bad(() => g.computeRipsPersistenceWithRepresentatives(pts, 2, -1), /maxDim/);
    bad(() => g.computeRipsPersistenceWithRepresentativesFromDistanceMatrix([0, 1, 1], 2, 1), /numPoints\^2/);
    bad(() => g.computeRipsPersistenceWithRepresentativesFromDistanceMatrix([0, NaN, NaN, 0], 2, 1), /NaN/);
  });

  test('the vendored-Ripser methods are gone (migration)', () => {
    for (const name of [
      'computeRipsPersistenceRipserWithRepresentatives',
      'computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix'
    ]) {
      assert.equal(typeof g[name], 'undefined', `${name} is still on the class`);
      assert.equal(typeof g.module[name], 'undefined', `${name} is still exported by the module`);
    }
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
    assert.throws(
      () => g.computeRipsPersistenceWithRepresentatives(points, 2, 1, Infinity, 2, { kind: 'cocycles', dimensions: [1] }),
      /Rips persistence with representatives failed: input too large: the cohomology reduction of dimension 1 outgrew 256 MiB/
    );
    const r = shaped(g.computeRipsPersistenceWithRepresentatives(points, 2, 1, Infinity, 2, { dimensions: [1] }));
    const plainPairs = sortTriples(materialize(g.computeRipsPersistence(points, 2, 1)).map(triple));
    assertSameDiagram(sortTriples(r.pairs.map(triple)), plainPairs, 'collapsed fallback');
    const F = new Filtration({ points, dim: 2 });
    const long = r.representatives.reduce((a, x) => (x.death - x.birth > a.death - a.birth ? x : a));
    assert.deepEqual(checkCycle(F, long, 2), []);
    assert.equal(r.representatives.length, r.pairs.filter((q) => q.dimension === 1 && q.death !== Infinity).length);
    // The module still answers.
    assert.equal(materialize(g.computeRipsPersistenceWithRepresentatives([0, 0, 1, 0], 2, 1).pairs).length, 2);
  });

  test('engine refusals keep the method prefix (F26)', () => {
    assert.throws(
      () => g.computeRipsPersistenceWithRepresentativesFromDistanceMatrix([0, -1, -1, 0], 2, 1),
      /Rips persistence with representatives from distance matrix failed: invalid input: distance \(1, 0\) must be non-negative/
    );
  });
});
