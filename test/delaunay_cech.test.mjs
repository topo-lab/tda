/**
 * Čech persistence on the Delaunay–Čech complex, end to end through the
 * public API.
 *
 * Bauer and Edelsbrunner ("The Morse theory of Čech and Delaunay complexes",
 * Trans. AMS 369, 2017): for a finite point set in general position the Čech,
 * Delaunay–Čech and alpha filtrations have homotopy-equivalent sublevel sets,
 * compatibly with the inclusions, so their persistence diagrams are the same;
 * the critical simplices are Delaunay simplices, so the critical values are
 * enclosing-ball radii of the same vertex sets. computeCechPipeline and
 * buildCechComplexHandle use that for points in dimension 1 to 3; the new
 * computeDelaunayCechComplex{,Flat,Pipeline,Handle} expose the complex.
 *
 * FAILURE LIST, written before the code. "how" names the check.
 *  E1  the Delaunay–Čech diagram is not the full Čech diagram: a pair lost,
 *      gained or moved by one bit in a dimension below maxSimplexDimension
 *      (seeded clouds in 1D, 2D, 3D; several radii; maxSimplexDimension below,
 *      at and above the dimension; fields 2, 3, 5) ...... sorted triples, ===
 *  E2  a class in dimension >= the point dimension (impossible for a union of
 *      balls in R^d), or the truncation classes of maxSimplexDimension < d
 *      reported in a lower dimension ........................... dimension scan
 *  E3  the forms disagree: computeCechPipeline, computeDelaunayCechPipeline,
 *      buildDelaunayCechComplexHandle / buildCechComplexHandle persistence,
 *      computeDelaunayCechComplex{,Flat} + computePersistence (the same
 *      complex in the same order, the same pairs in the same order; since the
 *      flat API computePersistence lists its pairs in the documented order,
 *      so the two-call rows compare the same multiset, and the two builder
 *      forms are one: computeDelaunayCechComplex returns the typed arrays,
 *      materialize() the objects) ...................................... digests
 *  E4  degenerate input: duplicates, all points equal, collinear and coplanar
 *      sets, integer, dyadic and BCC lattices are compared bit for bit; inputs
 *      whose ties double precision cannot represent (decimal or rotated
 *      lattices, points on a circle or sphere, hexagonal lattices, random
 *      integer points in 3D, whose enclosing balls need divisions) are
 *      compared after removing the full Čech complex's ulp-length classes,
 *      to a stated number of ulps ................................ per case
 *  E5  GUDHI 3.12 DelaunayCechComplex (precision 'exact' and 'fast', recorded
 *      by scripts/generate_delaunay_cech_oracle.py): another complex, other
 *      counts per dimension, another diagram beyond rounding (1e-13 of the
 *      cloud's extent, absolute) ............................... fixture
 *  E6  points in R^4 must keep the full Čech complex on the Čech Pipeline and
 *      Handle ...................................................... digests
 *  E7  a call that is not reproducible (cocircular grids, duplicates) .. repeats
 *  E8  validation: dimension 0 or above 3 (Delaunay–Čech methods), length not
 *      a multiple, non-finite coordinates, radius <= 0 or NaN, negative or
 *      fractional maxSimplexDimension, invalid fields; the messages ..... errors
 *  E9  a handle left in the wasm heap ................... complexHandleCount
 *
 * Each run writes a report (path printed at the end): every comparison with
 * its counts, and the measured deviations.
 *
 * Merged with the flat API (feat/flat-api): the calls moved to its shapes
 * (typed-array results, `pairs` Float64Arrays, materialize() / flatten() for
 * objects); the expected values did not change. The full Čech two-call
 * diagram is computed as computePersistence computed it before the flat API,
 * the list closed as insert_simplex_and_subfaces closed it (fullCechPairs).
 */
import { after, before, describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { GudhiPersistentCohomology, materialize, flatten } from '../dist/persistent_cohomology.js';
import { complexDigest, pairsDigest, simplicesToFlat, triples, sortTriples, multisetDigest } from './fixtures/engine_routing/digest.mjs';
import { closeLikeGudhi } from './fixtures/flat_api/digest.mjs';

const here = dirname(fileURLToPath(import.meta.url));
// TDA_DCECH_ORACLE_FILE: a freshly generated fixture (scripts/check_python_oracles.py)
const GUDHI = JSON.parse(readFileSync(process.env.TDA_DCECH_ORACLE_FILE ?? join(here, 'fixtures', 'delaunay_cech', 'gudhi_oracle.json'), 'utf8'));
const REPORT_PATH = process.env.TDA_WASM_DCECH_REPORT ?? join(tmpdir(), 'tda-wasm-delaunay-cech-report.json');
const report = { ran: new Date().toISOString(), checks: 0, general: [], degenerate: [], gudhi: [], routing: [] };

// ---- inputs ----------------------------------------------------------------

/** xorshift64*, uniform in [0, 1). */
function rng(seed) {
  let s = BigInt(seed) * 0x9e3779b97f4a7c15n + 0x2545f4914f6cdd1dn;
  s &= 0xffffffffffffffffn;
  return () => {
    s ^= s >> 12n; s ^= (s << 25n) & 0xffffffffffffffffn; s ^= s >> 27n;
    const x = (s * 0x2545f4914f6cdd1dn) & 0xffffffffffffffffn;
    return Number(x >> 11n) / 2 ** 53;
  };
}
function cloud(n, dim, seed) {
  const r = rng(seed);
  return Array.from({ length: n * dim }, () => r());
}
function grid(k, dim, step = 1, offset = 0) {
  const out = [];
  const rec = (prefix) => {
    if (prefix.length === dim) { out.push(...prefix.map((i) => offset + step * i)); return; }
    for (let i = 0; i < k; i++) rec([...prefix, i]);
  };
  rec([]);
  return out;
}

// ---- diagrams ----------------------------------------------------------------

const byDimBelow = (flat, k) => sortTriples(triples(flat).filter(([d]) => d < k));
const dims = (flat) => [...new Set(triples(flat).map(([d]) => d))].sort((a, b) => a - b);
const counts = (list) => list.reduce((acc, [d]) => { acc[d] = (acc[d] ?? 0) + 1; return acc; }, {});

function sameTriples(a, b) {
  if (a.length !== b.length) return false;
  for (let i = 0; i < a.length; i++) {
    for (let j = 0; j < 3; j++) if (!Object.is(a[i][j], b[i][j])) return false;
  }
  return true;
}

function ulp(x) {
  if (!Number.isFinite(x) || x === 0) return Number.MIN_VALUE;
  return 2 ** (Math.floor(Math.log2(Math.abs(x))) - 52);
}

/** Finite pairs no longer than `ulps` ulps of their death. */
const isPhantom = ([, b, e], ulps) => Number.isFinite(e) && e - b <= ulps * ulp(e);

/**
 * Bottleneck matching of two lists of triples: the smallest deviation t such
 * that the pairs can be matched one to one, same dimension, births and
 * deaths each within t of each other (Kuhn's augmenting paths, binary search
 * over the candidate deviations). The deviation of two values is in ulps of
 * the larger, or absolute with `absolute`; t is searched up to `limit`.
 * Returns t, or null when no perfect matching within `limit` exists.
 */
function bottleneck(a, b, limit, absolute = false) {
  if (a.length !== b.length) return null;
  const dev = (x, y) => {
    if (x === y) return 0;
    if (!Number.isFinite(x) || !Number.isFinite(y)) return Infinity;
    return absolute ? Math.abs(x - y) : Math.abs(x - y) / Math.max(ulp(x), ulp(y));
  };
  const edges = a.map((p) => {
    const out = [];
    b.forEach((q, j) => {
      if (p[0] !== q[0]) return;
      const c = Math.max(dev(p[1], q[1]), dev(p[2], q[2]));
      if (c <= limit) out.push([j, c]);
    });
    return out;
  });
  const feasible = (t) => {
    const matchB = new Array(b.length).fill(-1);
    const tryAug = (i, seen) => {
      for (const [j, c] of edges[i]) {
        if (c > t || seen[j]) continue;
        seen[j] = true;
        if (matchB[j] < 0 || tryAug(matchB[j], seen)) { matchB[j] = i; return true; }
      }
      return false;
    };
    for (let i = 0; i < a.length; i++) if (!tryAug(i, new Array(b.length).fill(false))) return false;
    return true;
  };
  const costs = [...new Set(edges.flatMap((e) => e.map(([, c]) => c)))].sort((x, y) => x - y);
  if (costs.length === 0) return a.length === 0 ? 0 : null;
  if (!feasible(costs[costs.length - 1])) return null;
  let lo = 0, hi = costs.length - 1;
  while (lo < hi) {
    const mid = (lo + hi) >> 1;
    if (feasible(costs[mid])) hi = mid; else lo = mid + 1;
  }
  return costs[lo];
}

/**
 * The simplices that are faces of a top-dimensional cell of nonzero volume
 * (plus every vertex): a complex without the flat cells symbolic
 * perturbation leaves on lattices. Exact for small integer coordinates.
 */
function withoutFlatCells(simplices, points, dim) {
  const p = (v) => Array.from({ length: dim }, (_, d) => points[dim * v + d]);
  const volume = (vs) => {
    const [o, ...rest] = vs.map(p);
    const m = rest.map((q) => q.map((x, d) => x - o[d]));
    if (dim === 2) return m[0][0] * m[1][1] - m[0][1] * m[1][0];
    return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
  };
  const keep = new Set();
  for (const s of simplices) {
    if (s.vertices.length === 1) keep.add(String(s.vertices[0]));
    if (s.vertices.length !== dim + 1 || volume(s.vertices) === 0) continue;
    const vs = [...s.vertices].sort((a, b) => a - b);
    for (let mask = 1; mask < 1 << vs.length; mask++) keep.add(vs.filter((_, j) => mask & (1 << j)).join(','));
  }
  return simplices.filter((s) => keep.has([...s.vertices].sort((a, b) => a - b).join(',')));
}

/** Largest coordinate range of a flat point list (the scale rounding errors of radii follow). */
function extent(points, dim) {
  let e = 0;
  for (let d = 0; d < dim; d++) {
    let lo = Infinity, hi = -Infinity;
    for (let i = d; i < points.length; i += dim) { lo = Math.min(lo, points[i]); hi = Math.max(hi, points[i]); }
    e = Math.max(e, hi - lo);
  }
  return e;
}

function pairsOfHandle(handle, p) {
  try {
    return { complex: handle.simplices(), pairs: handle.persistence(p) };
  } finally {
    handle.dispose();
  }
}

describe('Delaunay–Čech persistence', () => {
  let g;
  before(async () => {
    g = new GudhiPersistentCohomology();
    await g.initialize();
  });
  after(() => {
    writeFileSync(REPORT_PATH, JSON.stringify(report, null, 1) + '\n');
    console.log(`# Delaunay–Čech report: ${REPORT_PATH} (${report.checks} checks)`);
  });

  /**
   * The full Čech complex's two-call diagram, as computePersistence(Flat)
   * computed it before the flat API: the list read as
   * insert_simplex_and_subfaces reads it (a face valued above a coface
   * lowered to it). computePersistence takes closed monotone complexes only
   * and refuses the one-ulp inversions the full Čech complex keeps where the
   * input's ties are not exact, so the list is closed that way first.
   */
  function fullCechPairs(points, dim, r, k, p) {
    return g.computePersistence(closeLikeGudhi(materialize(g.computeCechComplex(points, dim, r, k))), p);
  }

  /** Full Čech two-call diagram vs every Delaunay–Čech form; returns the summary. */
  function compareAll(points, dim, r, k, p) {
    const full = fullCechPairs(points, dim, r, k, p);
    const pipe = g.computeCechPipeline(points, dim, r, k, p, { withSimplices: true });
    const dcPipe = g.computeDelaunayCechPipeline(points, dim, r, k, p, { withSimplices: true });
    // computeDelaunayCechComplex{,Flat} are one method since the flat API: the
    // typed arrays, and their objects through materialize().
    const flat = g.computeDelaunayCechComplex(points, dim, r, k);
    const object = { simplices: materialize(flat) };
    const twoCallFlat = g.computePersistence(flat, p);
    const twoCall = g.computePersistence(flatten(object.simplices), p);
    const handle = pairsOfHandle(g.buildDelaunayCechComplexHandle(points, dim, r, k), p);
    const cechHandle = pairsOfHandle(g.buildCechComplexHandle(points, dim, r, k), p);
    // E3: one complex, one diagram, one order
    const cx = complexDigest(flat);
    for (const [what, c] of [['Pipeline', pipe.complex], ['Delaunay Pipeline', dcPipe.complex], ['Handle', handle.complex], ['Čech Handle', cechHandle.complex]]) {
      assert.equal(complexDigest(c), cx, `${what}: complex`);
    }
    assert.equal(complexDigest(simplicesToFlat(object.simplices)), cx, 'object: complex');
    const ordered = pairsDigest(Float64Array.from(pipe.pairs));
    for (const [what, pairs] of [['Delaunay Pipeline', dcPipe.pairs], ['Handle', handle.pairs], ['Čech Handle', cechHandle.pairs]]) {
      assert.equal(pairsDigest(Float64Array.from(pairs)), ordered, `${what}: pairs and their order`);
    }
    // computePersistence lists the documented order (flat API): the same multiset
    const multiset = multisetDigest(pipe.pairs);
    for (const [what, pairs] of [['two calls (flat)', twoCallFlat], ['two calls (object)', twoCall]]) {
      assert.equal(multisetDigest(pairs), multiset, `${what}: pairs`);
    }
    report.checks += 8;
    const del = pipe.pairs;
    return { full, del, cells: flat.filtrations.length };
  }

  // ---- E1, E2, E3: general position ------------------------------------------
  const GENERAL = [
    { dim: 1, n: 80, radii: [0.004, 0.02], ks: [1, 2] },
    { dim: 2, n: 60, radii: [0.06, 0.15, 0.3], ks: [1, 2, 3] },
    { dim: 2, n: 150, radii: [0.05, 0.1], ks: [2, 3] },
    { dim: 3, n: 40, radii: [0.12, 0.22], ks: [2, 3, 4] },
    { dim: 3, n: 90, radii: [0.1, 0.16], ks: [3] },
  ];
  for (const spec of GENERAL) {
    test(`E1-E3: ${spec.dim}D, ${spec.n} points: the full Čech diagram, bit for bit`, () => {
      for (let seed = 1; seed <= 3; seed++) {
        const points = cloud(spec.n, spec.dim, 100 * spec.dim + 10 * spec.n + seed);
        for (const r of spec.radii) {
          for (const k of spec.ks) {
            for (const p of [2, 3, 5]) {
              if (spec.dim === 3 && k === 4 && p !== 2) continue; // the full 4-skeleton is the slow part
              const what = `${spec.dim}D n=${spec.n} seed=${seed} r=${r} k=${k} Z/${p}`;
              const { full, del } = compareAll(points, spec.dim, r, k, p);
              const a = byDimBelow(full, k), b = byDimBelow(del, k);
              const equal = sameTriples(a, b);
              report.general.push({ case: what, full: counts(a), delaunayCech: counts(b), equal });
              assert.ok(equal, `${what}: diagrams below dimension ${k} differ (full ${JSON.stringify(counts(a))}, Delaunay–Čech ${JSON.stringify(counts(b))})`);
              // E2: a class only in dimensions 0..min(k, d - 1): none at or
              // above the point dimension, and above k nothing at all (k < d
              // leaves the truncation classes of the k-skeleton in dimension k)
              for (const d of dims(del)) assert.ok(d <= Math.min(k, spec.dim - 1), `${what}: a class in dimension ${d}`);
              report.checks += 2;
            }
          }
        }
      }
    });
  }

  // ---- E4: degenerate input -----------------------------------------------------
  const EXACT = 'bit for bit';
  const TIES = 'modulo ulp-length classes';
  const DEGENERATE = (() => {
    const out = [];
    const add = (name, points, dim, radii, kind) => out.push({ name, points, dim, radii, kind });
    add('integer grid 8x8', grid(8, 2), 2, [0.6, 0.8, 1.5], EXACT);
    add('integer grid 4^3', grid(4, 3), 3, [0.6, 0.9, 1.2], EXACT);
    add('dyadic grid 8x8 (step 0.125, offset -3)', grid(8, 2, 0.125, -3), 2, [0.1, 0.2], EXACT);
    {
      const bcc = [];
      for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) for (let l = 0; l < 3; l++) bcc.push(i, j, l, i + 0.5, j + 0.5, l + 0.5);
      add('BCC 3^3', bcc, 3, [0.5, 0.75, 1.0], EXACT);
    }
    {
      const r = rng(77);
      const pts = [];
      for (let i = 0; i < 70; i++) pts.push(Math.floor(7 * r()), Math.floor(7 * r()));
      add('70 random integer points in [0,6]^2 (repeats)', pts, 2, [0.8, 1.6, 2.3], EXACT);
    }
    for (const dim of [2, 3]) {
      const pts = cloud(40, dim, 900 + dim);
      for (let i = 0; i < 40; i += 3) pts.push(...pts.slice(dim * i, dim * i + dim));
      add(`${dim}D: 40 points plus 14 copies`, pts, dim, [0.1, 0.25], EXACT);
    }
    add('all points equal', Array.from({ length: 12 }, (_, i) => (i % 2 ? -1.5 : 0.25)), 2, [1], EXACT);
    {
      const t = cloud(30, 1, 31);
      add('collinear on an axis (2D)', t.flatMap((x) => [x, 0]), 2, [0.05, 0.3], EXACT);
      add('collinear, slanted (3D)', t.flatMap((x) => [x, 0.3 * x + 0.1, -0.7 * x]), 3, [0.05, 0.3], EXACT);
    }
    {
      const r = rng(41);
      const flat = [], tilted = [];
      for (let i = 0; i < 50; i++) {
        const a = r(), b = r();
        flat.push(a, b, 0);
        tilted.push(a, b, 0.3 * a - 0.2 * b + 0.5);
      }
      add('coplanar on z = 0', flat, 3, [0.1, 0.25], EXACT);
      add('coplanar, tilted', tilted, 3, [0.1, 0.25], EXACT);
    }
    add('grid 9x9, step 0.1', grid(9, 2, 0.1), 2, [0.06, 0.12], TIES);
    {
      const c = Math.cos(Math.PI / 6), s = Math.sin(Math.PI / 6), pts = [];
      for (let i = 0; i < 9; i++) for (let j = 0; j < 9; j++) pts.push(0.1 * (c * i - s * j), 0.1 * (s * i + c * j));
      add('grid 9x9 rotated by 30 degrees', pts, 2, [0.06, 0.12], TIES);
    }
    add('grid 4^3, step 0.1', grid(4, 3, 0.1), 3, [0.06, 0.1], TIES);
    {
      const pts = [];
      for (let i = 0; i < 9; i++) for (let j = 0; j < 9; j++) pts.push(i + 0.5 * j, (j * Math.sqrt(3)) / 2);
      add('hexagonal lattice 9x9', pts, 2, [0.6, 1.1], TIES);
    }
    add('24 points on a circle', Array.from({ length: 24 }, (_, i) => [Math.cos((2 * Math.PI * i) / 24), Math.sin((2 * Math.PI * i) / 24)]).flat(), 2, [0.5, 1.1], TIES);
    {
      const gr = (1 + Math.sqrt(5)) / 2;
      const ico = [[0, 1, gr], [0, -1, gr], [0, 1, -gr], [0, -1, -gr], [1, gr, 0], [-1, gr, 0], [1, -gr, 0], [-1, -gr, 0], [gr, 0, 1], [-gr, 0, 1], [gr, 0, -1], [-gr, 0, -1]];
      const cube = Array.from({ length: 8 }, (_, i) => [i & 1 ? 1 : -1, i & 2 ? 1 : -1, i & 4 ? 1 : -1]);
      add('icosahedron and cube vertices (two spheres)', [...ico, ...cube].flat(), 3, [1.2, 2.0], TIES);
    }
    {
      const r = rng(78);
      const pts = [];
      for (let i = 0; i < 60; i++) pts.push(Math.floor(5 * r()), Math.floor(5 * r()), Math.floor(5 * r()));
      add('60 random integer points in [0,4]^3 (repeats)', pts, 3, [0.8, 1.3], TIES);
    }
    return out;
  })();
  const TIE_ULPS = 8;
  for (const c of DEGENERATE) {
    test(`E4: ${c.name}: the full Čech diagram ${c.kind}`, () => {
      for (const r of c.radii) {
        for (const p of [2, 3]) {
          const k = c.dim;
          const what = `${c.name} r=${r} Z/${p}`;
          const { full, del, cells } = compareAll(c.points, c.dim, r, k, p);
          const a = byDimBelow(full, k), b = byDimBelow(del, k);
          const entry = { case: what, kind: c.kind, delaunayCechSimplices: cells, full: counts(a), delaunayCech: counts(b) };
          assert.equal(b.filter((t) => isPhantom(t, TIE_ULPS)).length, 0, `${what}: an ulp-length class in the Delaunay–Čech diagram`);
          assert.ok(dims(del).every((d) => d < c.dim), `${what}: H_${c.dim}`);
          if (c.kind === EXACT) {
            entry.equal = sameTriples(a, b);
            assert.ok(entry.equal, `${what}: diagrams differ`);
          } else {
            const phantoms = a.filter((t) => isPhantom(t, TIE_ULPS));
            const fullTop = triples(full).filter(([d]) => d >= c.dim);
            entry.fullPhantomsBelowK = phantoms.length;
            entry.fullClassesInDimensionD = fullTop.length;
            entry.fullClassesInDimensionDAllPhantom = fullTop.every((t) => isPhantom(t, TIE_ULPS) || !Number.isFinite(t[2]));
            entry.equal = sameTriples(a, b);
            const worst = bottleneck(a.filter((t) => !isPhantom(t, TIE_ULPS)), b, TIE_ULPS);
            entry.worstUlps = worst;
            assert.notEqual(worst, null, `${what}: no matching within ${TIE_ULPS} ulps after removing the full complex's ulp-length classes`);
          }
          report.degenerate.push(entry);
          report.checks += 3;
        }
      }
    });
  }

  // ---- E5: GUDHI's DelaunayCechComplex ---------------------------------------------
  // "Beyond rounding" is an absolute bound scaled by the cloud: a radius
  // computed from coordinates of magnitude ~1 carries an absolute error of a
  // few 1e-16 whatever the radius, so a ulp count on a small radius
  // overstates it (GUDHI 'fast' takes an edge's midpoint first and is off by
  // hundreds of ulps on short edges for that reason).
  const GUDHI_TOLERANCE = 1e-13;
  test('E5: GUDHI 3.12 DelaunayCechComplex, precision exact and fast', () => {
    assert.equal(GUDHI.gudhi, '3.12.0');
    // Our complex is triangulated on the line / plane these inputs lie on to
    // within 1e-11 of their extent; CGAL triangulates their double coordinates
    // in full dimension (flat triangles and slivers). Complexes differ, so
    // only the diagrams are compared.
    const notExactlyFlat = new Set(['collinear_2d_25', 'coplanar_3d_40']);
    // On integer lattices, Geogram's symbolic perturbation leaves flat cells
    // (zero area / volume) along collinear and coplanar hull points, which
    // CGAL's triangulation does not have: compare after removing the faces
    // that only flat cells have (exact for integer coordinates).
    const integerLattice = new Set(['integer_grid_2d_6x6', 'integer_grid_3d_3x3x3']);
    for (const c of GUDHI.cases) {
      const r = c.maxRadius ?? Infinity;
      const complex = { simplices: materialize(g.computeDelaunayCechComplex(c.points, c.dimension, r, c.dimension)) };
      const perDim = (list) => list.reduce((acc, s) => { acc[s.vertices.length - 1] = (acc[s.vertices.length - 1] ?? 0) + 1; return acc; }, []);
      const ours = perDim(complex.simplices);
      const entry = { case: `${c.name} r=${c.maxRadius ?? 'inf'}`, ours, gudhi: c.counts.exact };
      if (integerLattice.has(c.name)) {
        const kept = withoutFlatCells(complex.simplices, c.points, c.dimension);
        entry.oursWithoutFlatCells = perDim(kept);
        entry.flatCells = complex.simplices.length - kept.length;
        assert.deepEqual(entry.oursWithoutFlatCells, c.counts.exact, `${entry.case}: simplices per dimension, flat cells removed (exact)`);
        assert.deepEqual(entry.oursWithoutFlatCells, c.counts.fast, `${entry.case}: simplices per dimension, flat cells removed (fast)`);
      } else if (!notExactlyFlat.has(c.name)) {
        assert.deepEqual(ours, c.counts.exact, `${entry.case}: simplices per dimension (exact)`);
        assert.deepEqual(ours, c.counts.fast, `${entry.case}: simplices per dimension (fast)`);
      }
      const tol = GUDHI_TOLERANCE * extent(c.points, c.dimension);
      entry.tolerance = tol;
      if (c.simplices) {
        // value per simplex against GUDHI's exactly computed balls
        const mine = new Map(complex.simplices.map((s) => [[...s.vertices].sort((x, y) => x - y).join(','), s.filtration]));
        // A cospherical lattice has several Delaunay triangulations (each
        // unit square takes either diagonal); CGAL and Geogram may differ.
        let worst = 0, absent = 0;
        for (const [vs, v] of c.simplices) {
          const key = vs.join(',');
          if (!mine.has(key)) {
            assert.ok(integerLattice.has(c.name), `${entry.case}: GUDHI simplex ${key} missing`);
            ++absent;
            continue;
          }
          worst = Math.max(worst, Math.abs(mine.get(key) - v));
        }
        entry.simplexValueWorstAbs = worst;
        entry.gudhiSimplicesTriangulatedOtherwise = absent;
        assert.ok(worst <= tol, `${entry.case}: a simplex value ${worst} from GUDHI's exact one`);
      }
      entry.fields = {};
      for (const p of GUDHI.fields) {
        const mine = sortTriples(triples(g.computeDelaunayCechPipeline(c.points, c.dimension, r, c.dimension, p).pairs));
        for (const precision of GUDHI.precisions) {
          const theirs = sortTriples(c.pairs[precision][p].map(([d, b, e]) => [d, b, e === null ? Infinity : e]));
          assert.deepEqual(counts(mine), counts(theirs), `${entry.case} Z/${p} ${precision}: pairs per dimension`);
          const worst = bottleneck(mine, theirs, tol, true);
          assert.notEqual(worst, null, `${entry.case} Z/${p} ${precision}: no matching within ${tol}`);
          entry.fields[`${p}/${precision}`] = { pairs: mine.length, worstAbs: worst, identical: sameTriples(mine, theirs) };
          report.checks += 2;
        }
      }
      report.gudhi.push(entry);
    }
  });

  // ---- E6: dimension 4 keeps the full Čech complex -------------------------------------
  test('E6: points in R^4: the Čech Pipeline and Handle keep the full Čech complex', () => {
    const points = cloud(14, 4, 4444);
    for (const p of [2, 3]) {
      const flat = g.computeCechComplex(points, 4, 0.7, 3);
      // computePersistence lists the documented order (flat API): the same multiset
      const twoCall = fullCechPairs(points, 4, 0.7, 3, p);
      const pipe = g.computeCechPipeline(points, 4, 0.7, 3, p, { withSimplices: true });
      assert.equal(complexDigest(pipe.complex), complexDigest(flat));
      assert.equal(multisetDigest(pipe.pairs), multisetDigest(twoCall));
      const handle = pairsOfHandle(g.buildCechComplexHandle(points, 4, 0.7, 3), p);
      assert.equal(complexDigest(handle.complex), complexDigest(flat));
      assert.equal(pairsDigest(Float64Array.from(handle.pairs)), pairsDigest(Float64Array.from(pipe.pairs)));
      assert.equal(multisetDigest(handle.pairs), multisetDigest(twoCall));
      report.routing.push({ case: `R^4, 14 points, r=0.7, k=3, Z/${p}`, simplices: flat.filtrations.length, pairs: twoCall.length / 3 });
      report.checks += 4;
    }
  });

  // ---- E7: reproducible ---------------------------------------------------------------
  test('E7: repeated calls give the same complex and the same pairs', () => {
    const inputs = [
      [grid(12, 2), 2, 1.5],
      [grid(5, 3, 0.1), 3, 0.2],
      [(() => { const p = cloud(60, 3, 818); for (let i = 0; i < 12; i++) p.push(...p.slice(3 * i, 3 * i + 3)); return p; })(), 3, 0.3],
    ];
    for (const [points, dim, r] of inputs) {
      const first = g.computeDelaunayCechPipeline(points, dim, r, dim, 2, { withSimplices: true });
      const cx = complexDigest(first.complex), pd = pairsDigest(Float64Array.from(first.pairs));
      for (let call = 0; call < 20; call++) {
        const again = g.computeDelaunayCechPipeline(points, dim, r, dim, 2, { withSimplices: true });
        assert.equal(complexDigest(again.complex), cx);
        assert.equal(pairsDigest(Float64Array.from(again.pairs)), pd);
      }
      report.checks += 40;
    }
  });

  // ---- E8: validation -------------------------------------------------------------------
  test('E8: invalid input is refused with a message', () => {
    const forms = [
      ['computeDelaunayCechComplex', (...a) => g.computeDelaunayCechComplex(...a)],
      ['computeDelaunayCechPipeline', (...a) => g.computeDelaunayCechPipeline(...a)],
      ['buildDelaunayCechComplexHandle', (...a) => g.buildDelaunayCechComplexHandle(...a)],
    ];
    for (const [name, call] of forms) {
      assert.throws(() => call([0, 0, 0, 0], 4, 1), /dimension 1, 2 or 3, got 4/, name);
      assert.throws(() => call([0, 0, 1, 1], 0, 1), /Dimension must be positive, got 0/, name);
      assert.throws(() => call([0, 0, 1], 2, 1), /must be multiple of dimension/, name);
      assert.throws(() => call([], 2, 1), /Need at least 1 point/, name);
      assert.throws(() => call([0, NaN, 1, 1], 2, 1), /finite/, name);
      assert.throws(() => call([0, 0, 1, 1], 2, 0), /Max radius must be positive, got 0/, name);
      assert.throws(() => call([0, 0, 1, 1], 2, NaN), /Max radius must be positive, got NaN/, name);
      assert.throws(() => call([0, 0, 1, 1], 2, 1, -1), /maxSimplexDimension must be a non-negative integer, got -1/, name);
      assert.throws(() => call([0, 0, 1, 1], 2, 1, 1.5), /maxSimplexDimension must be a non-negative integer, got 1.5/, name);
      report.checks += 9;
    }
    assert.throws(() => g.computeDelaunayCechPipeline([0, 0, 1, 1], 2, 1, 2, 4), /homology_coeff_field must be a prime number|prime/);
    assert.throws(() => g.computeCechPipeline([0, 0, 1, 1], 2, NaN, 2), /Max radius must be positive, got NaN/);
    // one point is a complex (one essential class); the Čech methods keep their two
    const one = materialize(g.computeDelaunayCechPipeline([0.5, 0.5], 2, 1, 2, 2).pairs);
    assert.deepEqual(one.map((q) => [q.dimension, q.birth, q.death]), [[0, 0, Infinity]]);
    assert.throws(() => g.computeCechPipeline([0.5, 0.5], 2, 1, 2), /Need at least 2 points/);
    // +Infinity: the whole triangulation
    const all = g.computeDelaunayCechComplex(cloud(30, 2, 5), 2, Infinity, 2);
    const vertices = materialize(all).filter((s) => s.vertices.length === 1).length;
    assert.equal(vertices, 30);
    report.checks += 5;
  });

  // ---- E9: handles ----------------------------------------------------------------------
  test('E9: every handle is freed', () => {
    const h = g.buildDelaunayCechComplexHandle(cloud(20, 2, 9), 2, 0.3, 2);
    assert.equal(g.complexHandleCount(), 1);
    h.dispose();
    assert.equal(g.complexHandleCount(), 0);
  });
});
