/**
 * Čech persistence on the Delaunay–Čech complex, end to end through the
 * public API.
 *
 * Bauer and Edelsbrunner ("The Morse theory of Čech and Delaunay complexes",
 * Trans. AMS 369, 2017): for a finite point set in general position the Čech,
 * Delaunay–Čech and alpha filtrations have homotopy-equivalent sublevel sets,
 * compatibly with the inclusions, so their persistence diagrams are the same;
 * the critical simplices are Delaunay simplices, so the critical values are
 * enclosing-ball radii of the same vertex sets. cechPersistence uses that for
 * points in dimension 1 to 3; delaunayCechComplex exposes the complex.
 *
 * FAILURE LIST, written before the code. "how" names the check.
 *  E1  the Delaunay–Čech diagram is not the full Čech diagram: a pair lost,
 *      gained or moved by one bit in a dimension below maxSimplexDimension
 *      (seeded clouds in 1D, 2D, 3D; several radii; maxSimplexDimension below,
 *      at and above the dimension; fields 2, 3, 5) ...... sorted triples, ===
 *  E2  a class in dimension >= the point dimension (impossible for a union of
 *      balls in R^d), or the truncation classes of maxSimplexDimension < d
 *      reported in a lower dimension ........................... dimension scan
 *  E3  the forms disagree: cechPersistence with `complex: true`, and
 *      delaunayCechComplex + persistence(), on the typed arrays and on
 *      flatten(materialize()) of them (the same complex in the same order,
 *      the same pairs in the same order). The 0.2 Delaunay–Čech pipeline and
 *      the complex handles are gone with the 0.3 API: cechPersistence is the
 *      one fused call ................................................. digests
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
 *  E6  points in R^4 must keep the full Čech complex in cechPersistence .. digests
 *  E7  a call that is not reproducible (cocircular grids, duplicates) .. repeats
 *  E8  validation: dimension 0 or above 3 (delaunayCechComplex), length not
 *      a multiple, non-finite coordinates, radius <= 0 or NaN, negative or
 *      fractional maxSimplexDim, invalid fields; RangeErrors naming the
 *      parameter ........................................................ errors
 *  E9  (a handle left in the wasm heap: the handles are gone with the 0.3 API)
 *  E10 a complex out of the documented order (value, then dimension, then
 *      lexicographic on the increasing vertex lists; the founder's decision)
 *      ........................................................ every output
 *
 * Each run writes a report (path printed at the end): every comparison with
 * its counts, and the measured deviations.
 *
 * Moved to the 0.3 API: point clouds `{ coords, d }`, diagrams
 * `{ pairs: [birth, death, …] per dimension }` (concatenated here as
 * `[dimension, birth, death] * m`, dimension after dimension, the form the
 * comparisons below were written for); the expected values did not change.
 * The full Čech two-call diagram is computed as computePersistence computed
 * it before the flat API, the list closed as insert_simplex_and_subfaces
 * closed it (fullCechPairs).
 */
import { after, describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import {
  load, cechComplex, cechPersistence, delaunayCechComplex, persistence, materialize, flatten,
} from '@topolab/tda-wasm';
import { complexDigest, pairsDigest, simplicesToFlat, triples, sortTriples, multisetDigest } from './fixtures/engine_routing/digest.mjs';
import { closeLikeGudhi } from './fixtures/flat_api/digest.mjs';

const here = dirname(fileURLToPath(import.meta.url));
// TDA_DCECH_ORACLE_FILE: a freshly generated fixture (scripts/check_python_oracles.py)
const GUDHI = JSON.parse(readFileSync(process.env.TDA_DCECH_ORACLE_FILE ?? join(here, 'fixtures', 'delaunay_cech', 'gudhi_oracle.json'), 'utf8'));
const REPORT_PATH = process.env.TDA_WASM_DCECH_REPORT ?? join(tmpdir(), 'tda-wasm-delaunay-cech-report.json');
const report = { ran: new Date().toISOString(), checks: 0, general: [], degenerate: [], gudhi: [], routing: [] };

await load();

/** A flat coordinate list as a point cloud of `dim` coordinates per point. */
const pc = (points, dim) => ({ coords: Float64Array.from(points), d: dim });

/** A diagram's pairs as `[dimension, birth, death] * m`, dimension after dimension. */
const triplets = (D) => Float64Array.from(D.pairs.flatMap((p, k) => {
  const o = [];
  for (let i = 0; i < p.length; i += 2) o.push(k, p[i], p[i + 1]);
  return o;
}));

/**
 * The documented order (E10): each simplex's vertices strictly increasing,
 * and every simplex strictly after the one before it by value (-0 equal to
 * +0), then dimension, then lexicographic order of the increasing vertex
 * lists.
 */
function assertDocumentedOrder(flat, what) {
  const row = (i) => flat.vertices.subarray(flat.offsets[i], flat.offsets[i + 1]);
  for (let i = 0; i + 1 < flat.offsets.length; i++) {
    const y = row(i);
    for (let j = 1; j < y.length; j++) assert.ok(y[j - 1] < y[j], `${what}: the vertices of simplex ${i} are not increasing`);
    if (i === 0) continue;
    const a = flat.filtrations[i - 1], b = flat.filtrations[i];
    if (a < b) continue;
    assert.ok(a === b, `${what}: values out of order at simplex ${i}`);
    const x = row(i - 1);
    if (x.length !== y.length) {
      assert.ok(x.length < y.length, `${what}: dimension out of order at simplex ${i}`);
      continue;
    }
    let c = 0;
    for (let j = 0; j < x.length && c === 0; j++) c = x[j] - y[j];
    assert.ok(c < 0, `${what}: lexicographic order broken at simplex ${i}`);
  }
}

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

describe('Delaunay–Čech persistence', () => {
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
    const full = cechComplex(pc(points, dim), { maxRadius: r, maxSimplexDim: k });
    return triplets(persistence(closeLikeGudhi(materialize(full)), { coeff: p }));
  }

  /** Full Čech two-call diagram vs every Delaunay–Čech form; returns the summary. */
  function compareAll(points, dim, r, k, p) {
    const full = fullCechPairs(points, dim, r, k, p);
    const pipe = cechPersistence(pc(points, dim), { maxRadius: r, maxSimplexDim: k, coeff: p, complex: true });
    assert.equal(pipe.pairs.length, k + 1, 'cechPersistence: one array per dimension 0 to maxSimplexDim');
    assert.equal(pipe.scale, 'radius');
    // delaunayCechComplex returns the typed arrays, materialize() the objects
    const flat = delaunayCechComplex(pc(points, dim), { maxRadius: r, maxSimplexDim: k });
    assertDocumentedOrder(flat, 'delaunayCechComplex');
    const object = { simplices: materialize(flat) };
    const twoCallFlat = triplets(persistence(flat, { coeff: p }));
    const twoCall = triplets(persistence(flatten(object.simplices, 'radius'), { coeff: p }));
    // E3: one complex, one diagram, one order
    const cx = complexDigest(flat);
    assert.equal(complexDigest(pipe.complex), cx, 'cechPersistence: complex');
    assert.equal(complexDigest(simplicesToFlat(object.simplices)), cx, 'object: complex');
    const del = triplets(pipe);
    const ordered = pairsDigest(del);
    for (const [what, pairs] of [['two calls (flat)', twoCallFlat], ['two calls (object)', twoCall]]) {
      assert.equal(pairsDigest(pairs), ordered, `${what}: pairs and their order`);
    }
    report.checks += 5;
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
    // On integer lattices our complex can keep flat cells (zero area /
    // volume) along collinear and coplanar hull points, flat in the input
    // coordinates only: the triangulation receives them centred and
    // projected, hence rounded (rust/tda-core/src/triangulation/delaunay2.rs).
    // CGAL's triangulation does not have them: compare after removing the
    // faces that only flat cells have (exact for integer coordinates).
    const integerLattice = new Set(['integer_grid_2d_6x6', 'integer_grid_3d_3x3x3']);
    for (const c of GUDHI.cases) {
      const r = c.maxRadius ?? Infinity;
      const complex = { simplices: materialize(delaunayCechComplex(pc(c.points, c.dimension), { maxRadius: r, maxSimplexDim: c.dimension })) };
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
        // unit square takes either diagonal); CGAL and this package may differ.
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
        const mine = sortTriples(triples(triplets(cechPersistence(pc(c.points, c.dimension), { maxRadius: r, maxSimplexDim: c.dimension, coeff: p }))));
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
  test('E6: points in R^4: cechPersistence keeps the full Čech complex', () => {
    const points = cloud(14, 4, 4444);
    for (const p of [2, 3]) {
      const flat = cechComplex(pc(points, 4), { maxRadius: 0.7, maxSimplexDim: 3 });
      // the full Čech complex lowered and closed as GUDHI closed it: the same multiset
      const twoCall = fullCechPairs(points, 4, 0.7, 3, p);
      const pipe = cechPersistence(pc(points, 4), { maxRadius: 0.7, maxSimplexDim: 3, coeff: p, complex: true });
      assert.equal(complexDigest(pipe.complex), complexDigest(flat));
      assert.equal(multisetDigest(triplets(pipe)), multisetDigest(twoCall));
      report.routing.push({ case: `R^4, 14 points, r=0.7, k=3, Z/${p}`, simplices: flat.filtrations.length, pairs: twoCall.length / 3 });
      report.checks += 2;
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
      const opts = { maxRadius: r, maxSimplexDim: dim, coeff: 2, complex: true };
      const first = cechPersistence(pc(points, dim), opts);
      const cx = complexDigest(first.complex), pd = pairsDigest(triplets(first));
      for (let call = 0; call < 20; call++) {
        const again = cechPersistence(pc(points, dim), opts);
        assert.equal(complexDigest(again.complex), cx);
        assert.equal(pairsDigest(triplets(again)), pd);
      }
      report.checks += 40;
    }
  });

  // ---- E8: validation -------------------------------------------------------------------
  test('E8: invalid input is refused with a message', () => {
    const range = (message) => ({ name: 'RangeError', message });
    // delaunayCechComplex (the 0.2 Delaunay–Čech complex, pipeline and handle
    // forms): points in dimension 1 to 3, at least one point
    const dc = (points, dim, r, k) => delaunayCechComplex(pc(points, dim), k === undefined ? { maxRadius: r } : { maxRadius: r, maxSimplexDim: k });
    assert.throws(() => dc([0, 0, 0, 0], 4, 1), range('points.d must be 1 or 2 or 3, got 4'));
    assert.throws(() => dc([0, 0, 1, 1], 0, 1), range('points.d must be an integer from 1 to 4294967295, got 0'));
    assert.throws(() => dc([0, 0, 1], 2, 1), range('points.coords must hold a positive whole number of points of 2 coordinates, got length 3'));
    assert.throws(() => dc([], 2, 1), range('points.coords must hold a positive whole number of points of 2 coordinates, got length 0'));
    assert.throws(() => dc([0, NaN, 1, 1], 2, 1), range('points.coords[1] must be finite, got NaN'));
    assert.throws(() => dc([0, 0, 1, 1], 2, 0), range('maxRadius must be positive, got 0'));
    assert.throws(() => dc([0, 0, 1, 1], 2, NaN), range('maxRadius must be positive, got NaN'));
    assert.throws(() => dc([0, 0, 1, 1], 2, 1, -1), range('maxSimplexDim must be an integer from 0 to 2147483647, got -1'));
    assert.throws(() => dc([0, 0, 1, 1], 2, 1, 1.5), range('maxSimplexDim must be an integer from 0 to 2147483647, got 1.5'));
    assert.throws(() => delaunayCechComplex({ coords: [0, 0, 1, 1], d: 2 }, { maxRadius: 1 }), { name: 'TypeError', message: /^points must be a point cloud/ });
    report.checks += 10;
    // cechPersistence (the 0.2 Čech and Delaunay–Čech pipelines): the same
    // checks, any dimension, at least two points, a prime field
    const cp = (points, dim, opts) => cechPersistence(pc(points, dim), opts);
    assert.throws(() => cp([0, 0, 1], 2, { maxRadius: 1 }), range('points.coords must hold a positive whole number of points of 2 coordinates, got length 3'));
    assert.throws(() => cp([0, NaN, 1, 1], 2, { maxRadius: 1 }), range('points.coords[1] must be finite, got NaN'));
    assert.throws(() => cp([0, 0, 1, 1], 2, { maxRadius: 0 }), range('maxRadius must be positive, got 0'));
    assert.throws(() => cp([0, 0, 1, 1], 2, { maxRadius: NaN }), range('maxRadius must be positive, got NaN'));
    assert.throws(() => cp([0, 0, 1, 1], 2, { maxRadius: 1, maxSimplexDim: -1 }), range('maxSimplexDim must be an integer from 0 to 2147483647, got -1'));
    assert.throws(() => cp([0, 0, 1, 1], 2, { maxRadius: 1, maxSimplexDim: 2, coeff: 4 }), range('coeff must be a prime from 2 to 2147483647, got 4'));
    // one point is a complex (one essential class); the Čech functions keep their two
    const one = delaunayCechComplex(pc([0.5, 0.5], 2), { maxRadius: 1, maxSimplexDim: 2 });
    assert.deepEqual(Array.from(triplets(persistence(one, { coeff: 2 }))), [0, 0, Infinity]);
    assert.throws(() => cp([0.5, 0.5], 2, { maxRadius: 1, maxSimplexDim: 2 }), range('points must hold at least 2 points, got 1'));
    assert.throws(() => cechComplex(pc([0.5, 0.5], 2), { maxRadius: 1, maxSimplexDim: 2 }), range('points must hold at least 2 points, got 1'));
    // +Infinity: the whole triangulation
    const all = delaunayCechComplex(pc(cloud(30, 2, 5), 2), { maxRadius: Infinity, maxSimplexDim: 2 });
    const vertices = materialize(all).filter((s) => s.vertices.length === 1).length;
    assert.equal(vertices, 30);
    report.checks += 10;
  });

  // ---- E10: the documented order ----------------------------------------------------------
  test('E10: every delaunayCechComplex output is in the documented order (value, then dimension, then lexicographic vertices)', () => {
    // The founder's decision "return complexes in filtration order (value,
    // then dimension, then lexicographic vertices)", on every input of this
    // file at every radius, Infinity included, and on the complex
    // cechPersistence returns.
    const inputs = [];
    for (const spec of GENERAL) {
      for (const r of [...spec.radii, Infinity]) inputs.push([`${spec.dim}D n=${spec.n}`, cloud(spec.n, spec.dim, 100 * spec.dim + 10 * spec.n + 1), spec.dim, r]);
    }
    for (const c of DEGENERATE) for (const r of [...c.radii, Infinity]) inputs.push([c.name, c.points, c.dim, r]);
    for (const c of GUDHI.cases) inputs.push([c.name, c.points, c.dimension, c.maxRadius ?? Infinity]);
    for (const [name, points, dim, r] of inputs) {
      const what = `${name} r=${r}`;
      const flat = delaunayCechComplex(pc(points, dim), { maxRadius: r });
      assertDocumentedOrder(flat, what);
      // the order is the one documented, not merely some order: sorting by it changes nothing
      const sorted = materialize(flat).map((s, i) => ({ ...s, i })).sort((a, b) =>
        (a.filtration < b.filtration ? -1 : a.filtration > b.filtration ? 1 : 0) ||
        a.vertices.length - b.vertices.length ||
        (() => { for (let j = 0; j < a.vertices.length; j++) if (a.vertices[j] !== b.vertices[j]) return a.vertices[j] - b.vertices[j]; return 0; })());
      assert.ok(sorted.every((s, i) => s.i === i), `${what}: sorting by the documented order moves a simplex`);
      if (points.length / dim >= 2) {
        assertDocumentedOrder(cechPersistence(pc(points, dim), { maxRadius: r, complex: true }).complex, `${what} (cechPersistence)`);
      }
    }
    report.documentedOrder = inputs.length;
    report.checks += inputs.length;
  });
});
