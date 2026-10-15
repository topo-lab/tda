/**
 * The affine rank of a few points far from the origin, and the complexes the
 * weighted alpha and Delaunay–Čech builders make on them, checked against
 * exact rational arithmetic (BigInt; every double is a dyadic rational).
 *
 * Until 2026-10-16 the rank was measured from the rounded centroid. For
 * points near 1e7–1e8 with an extent near 1 the centroid's rounding (about
 * 1e-8) is far above the flatness tolerance (1e-11 of the extent), so three
 * points could be called full rank in 3D and two points a plane in 2D, and
 * the builders refused with "full-rank input produced no tetrahedra
 * (unexpected)" or "planar input produced no triangles (unexpected)", or (two
 * points, alpha) returned the two vertices without their edge.
 *
 * FAILURE LIST, written before the fix:
 *  R1  a refusal of valid input ......................................... errors
 *  R2  simplices other than those of the exact Delaunay triangulation of the
 *      points at their exact affine rank (computed in rationals) ...... sets
 *  R3  a value off the exact one: alpha, the squared radius of the
 *      orthogonal sphere of the simplex or of the coface that attaches it
 *      (decided exactly), beyond 1e-12 relative plus the absolute error of a
 *      centre stored in absolute coordinates (8 sqrt(r2) eps max|x|);
 *      Delaunay–Čech, the radius of the smallest enclosing ball, beyond 1e-12
 *      relative ............................................................... values
 *  R4  a full-rank input, thin but well above the flatness tolerance, that
 *      is not triangulated in full rank (the other direction of the same
 *      misjudgement) ................................................... sets
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { alphaComplex, delaunayCechComplex, load } from '@topolab/tda-wasm';
import { rng } from './fixtures/triangulation/inputs.mjs';

await load();

// ---- exact rationals ---------------------------------------------------------

/** A double as an exact rational [num, den] (den a power of two). */
function exact(x) {
  if (!Number.isFinite(x)) throw new Error('finite only');
  if (x === 0) return [0n, 1n];
  const buf = new DataView(new ArrayBuffer(8));
  buf.setFloat64(0, x);
  const hi = buf.getUint32(0), lo = buf.getUint32(4);
  const sign = hi >>> 31 ? -1n : 1n;
  const e = (hi >>> 20) & 0x7ff;
  let m = (BigInt(hi & 0xfffff) << 32n) | BigInt(lo);
  let exp;
  if (e === 0) exp = -1074; else { m |= 1n << 52n; exp = e - 1075; }
  return exp >= 0 ? norm([sign * (m << BigInt(exp)), 1n]) : norm([sign * m, 1n << BigInt(-exp)]);
}
const gcd = (a, b) => { a = a < 0n ? -a : a; b = b < 0n ? -b : b; while (b) [a, b] = [b, a % b]; return a; };
function norm([n, d]) { if (d < 0n) { n = -n; d = -d; } const g = gcd(n, d) || 1n; return [n / g, d / g]; }
const add = (a, b) => norm([a[0] * b[1] + b[0] * a[1], a[1] * b[1]]);
const sub = (a, b) => norm([a[0] * b[1] - b[0] * a[1], a[1] * b[1]]);
const mul = (a, b) => norm([a[0] * b[0], a[1] * b[1]]);
const div = (a, b) => norm([a[0] * b[1], a[1] * b[0]]);
const sgn = (a) => (a[0] > 0n ? 1 : a[0] < 0n ? -1 : 0);
const isZero = (a) => a[0] === 0n;
/** A rational to the nearest double (well within 1e-15 relative for our sizes). */
function toDouble([n, d]) {
  const neg = n < 0n; if (neg) n = -n;
  const shift = BigInt(Math.max(0, d.toString(2).length - n.toString(2).length + 60));
  const q = (n << shift) / d;
  return (neg ? -1 : 1) * Number(q) / 2 ** Number(shift);
}

const vec = (p) => p.map(exact);
const vsub = (a, b) => a.map((x, i) => sub(x, b[i]));
const dot = (a, b) => a.reduce((s, x, i) => add(s, mul(x, b[i])), [0n, 1n]);

/** Exact affine rank of points (arrays of doubles), by Gaussian elimination on the differences. */
function rank(points) {
  const rows = points.slice(1).map((p) => vsub(vec(p), vec(points[0])));
  let r = 0;
  const cols = points[0].length;
  for (let c = 0; c < cols && r < rows.length; c++) {
    const piv = rows.findIndex((row, i) => i >= r && !isZero(row[c]));
    if (piv < 0) continue;
    [rows[r], rows[piv]] = [rows[piv], rows[r]];
    for (let i = r + 1; i < rows.length; i++) {
      const f = div(rows[i][c], rows[r][c]);
      rows[i] = rows[i].map((x, k) => sub(x, mul(f, rows[r][k])));
    }
    r++;
  }
  return r;
}

/** Squared circumradius of a triangle (points as rational vectors), any dimension. */
function circumR2(p0, p1, p2) {
  const a = vsub(p1, p0), b = vsub(p2, p0);
  const aa = dot(a, a), bb = dot(b, b), ab = dot(a, b), c = vsub(a, b);
  const area2 = sub(mul(aa, bb), mul(ab, ab)); // |a x b|^2
  return div(mul(mul(aa, bb), dot(c, c)), mul([4n, 1n], area2));
}
const edgeR2 = (p, q) => { const d = vsub(p, q); return div(dot(d, d), [4n, 1n]); };
/** Whether r lies strictly inside the diametral ball of pq. */
const insideDiametral = (p, q, r) => sgn(dot(vsub(p, r), vsub(q, r))) < 0;

// ---- the complexes -------------------------------------------------------------

function simplices(cx) {
  const out = new Map();
  for (let i = 0; i + 1 < cx.offsets.length; i++) {
    out.set(Array.from(cx.vertices.slice(cx.offsets[i], cx.offsets[i + 1])).join(','), cx.filtrations[i]);
  }
  return out;
}

/**
 * The exact complex of 2 or 3 points (or 3 collinear ones) in general
 * position at their exact rank: simplex -> exact value (alpha: squared
 * radius; Čech: squared radius of the smallest enclosing ball).
 */
function expected(points, kind) {
  const P = points.map(vec);
  const n = points.length, r = rank(points);
  const out = new Map();
  for (let i = 0; i < n; i++) out.set(`${i}`, [0n, 1n]);
  if (r === 1) {
    // collinear: the edges between consecutive points along the line
    const dir = vsub(P[1], P[0]);
    const order = [...Array(n).keys()].sort((i, j) => sgn(sub(dot(vsub(P[i], P[0]), dir), dot(vsub(P[j], P[0]), dir))));
    for (let k = 0; k + 1 < n; k++) {
      const [i, j] = [order[k], order[k + 1]].sort((a, b) => a - b);
      out.set(`${i},${j}`, edgeR2(P[i], P[j]));
    }
    return out;
  }
  if (r === 2 && n === 3) {
    const R2 = circumR2(P[0], P[1], P[2]);
    const edges = [[0, 1, 2], [0, 2, 1], [1, 2, 0]];
    let longest = [0n, 1n], obtuse = false;
    for (const [i, j, k] of edges) {
      const e = edgeR2(P[i], P[j]);
      const attached = insideDiametral(P[i], P[j], P[k]);
      if (attached) obtuse = true;
      out.set(`${i},${j}`, kind === 'alpha' && attached ? R2 : e);
      if (sgn(sub(e, longest)) > 0) longest = e;
    }
    out.set('0,1,2', kind === 'alpha' ? R2 : obtuse ? longest : R2);
    return out;
  }
  throw new Error(`no exact model for ${n} points of rank ${r}`);
}

function checkAgainstExact(name, points, kind) {
  const d = points[0].length;
  const coords = Float64Array.from(points.flat());
  let got;
  try {
    got = kind === 'alpha'
      ? simplices(alphaComplex({ coords, d: 3 }))
      : simplices(delaunayCechComplex({ coords, d }, { maxRadius: Infinity }));
  } catch (e) {
    assert.fail(`R1: ${name}: ${e.message}`);
  }
  const want = expected(points, kind);
  assert.deepEqual([...got.keys()].sort(), [...want.keys()].sort(), `R2: ${name}`);
  // The alpha builder's power sphere puts its centre in absolute coordinates
  // (as the C++ did), so a squared radius r2 carries an absolute error of
  // about 2 sqrt(r2) ulp(max |x|); the Delaunay–Čech enclosing ball is
  // computed relative to a vertex and is accurate to 1e-12 of itself.
  const M = Math.max(...points.flat().map(Math.abs));
  for (const [s, v2] of want) {
    const w = kind === 'alpha' ? toDouble(v2) : Math.sqrt(toDouble(v2));
    const v = got.get(s);
    const slack = 1e-12 * Math.abs(w) + (kind === 'alpha' ? 8 * Math.sqrt(Math.abs(w)) * M * Number.EPSILON : 0);
    assert.ok(Math.abs(v - w) <= slack || v === w, `R3: ${name}, ${s}: ${v} vs exact ${w}`);
  }
}

// ---- inputs ------------------------------------------------------------------------

/** n points at `off` + uniform [0, 1) in each coordinate (dimension d). */
function far(n, d, off, seed) {
  const r = rng(seed);
  return Array.from({ length: n }, () => Array.from({ length: d }, () => off + r()));
}

const OFFSETS = [1e7, 3e7, 6.6e7, 1e8, 1.5e8];

// The three alpha inputs of the C++ oracle's corpus that were refused
// (rust/tda-core/tests/fixtures/alpha_dcech/cpp_oracle.tsv, alpha 570, 774, 1097).
const RECORDED = [
  [[66000000.277390614, 66000000.53008141, 66000000.64737222], [66000000.35919209, 66000000.8515759, 66000000.861265495], [66000000.29374336, 66000000.61232948, 66000000.5340304]],
  [[97000000.29211445, 97000000.04813094, 97000000.29809289], [97000000.1523913, 97000000.70211628, 97000000.28099705], [97000000.30676793, 97000000.51014023, 97000000.55877689]],
  [[83000000.24348038, 83000000.9250221, 83000000.56382021], [83000000.38334781, 83000000.20566265, 83000000.72293156], [83000000.57020943, 83000000.42074281, 83000000.66227084]],
];

test('three recorded far-from-origin alpha inputs: the exact triangle', () => {
  RECORDED.forEach((pts, k) => {
    assert.equal(rank(pts), 2);
    checkAgainstExact(`recorded ${k}`, pts, 'alpha');
    checkAgainstExact(`recorded ${k}`, pts, 'dcech');
  });
});

for (const off of OFFSETS) {
  test(`2 and 3 points around ${off}, alpha and Delaunay–Čech, 2D and 3D`, () => {
    for (let s = 0; s < 8; s++) {
      for (const n of [2, 3]) {
        const p3 = far(n, 3, off, 100 * n + s);
        checkAgainstExact(`alpha 3D n=${n} seed ${s}`, p3, 'alpha');
        checkAgainstExact(`dcech 3D n=${n} seed ${s}`, p3, 'dcech');
        const p2 = far(n, 2, off, 200 * n + s);
        checkAgainstExact(`dcech 2D n=${n} seed ${s}`, p2, 'dcech');
        // the same planar points as alpha input, on a tilted exact plane
        const t = p2.map(([x, y]) => [x, y, off + 0.5 * (x - off) + 0.25 * (y - off)]);
        assert.equal(rank(t), n - 1);
        checkAgainstExact(`alpha tilted n=${n} seed ${s}`, t, 'alpha');
      }
    }
  });
}

test('exactly collinear dyadic points far from the origin: rank 1', () => {
  for (const off of OFFSETS) {
    const pts = [0, 3, 1, 2].map((k) => [off + 0.25 * k, 2 * off + 0.5 * k, 3 * off + 0.75 * k]);
    assert.equal(rank(pts), 1);
    checkAgainstExact(`alpha collinear ${off}`, pts, 'alpha');
    checkAgainstExact(`dcech collinear ${off}`, pts, 'dcech');
    const p2 = pts.map(([x, y]) => [x, y]);
    checkAgainstExact(`dcech 2D collinear ${off}`, p2, 'dcech');
  }
});

test('R4: thin full-rank inputs stay full rank, far from the origin and near it', () => {
  // A tetrahedron of extent about 1 whose fourth vertex is t above the plane
  // of the other three: exact rank 3. The flatness tolerance is about 1e-11 of
  // the extent; t from 1e-9 up must keep the tetrahedron.
  // (t stays above the coordinates' resolution: ulp(1e8) is about 1.5e-8.)
  for (const [off, ts] of [[0, [1e-9, 1e-7, 1e-4]], [1e4, [1e-9, 1e-7, 1e-4]], [1e7, [1e-7, 1e-4]], [1e8, [1e-6, 1e-4]]]) {
    for (const t of ts) {
      const pts = [[off, off, off], [off + 1, off, off], [off, off + 1, off], [off + 0.25, off + 0.25, off + t]];
      assert.equal(rank(pts), 3);
      const a = simplices(alphaComplex({ coords: Float64Array.from(pts.flat()), d: 3 }));
      assert.ok(a.has('0,1,2,3'), `R4: alpha off ${off} t ${t}: no tetrahedron`);
      const c = simplices(delaunayCechComplex({ coords: Float64Array.from(pts.flat()), d: 3 }, { maxRadius: Infinity }));
      assert.ok(c.has('0,1,2,3'), `R4: dcech off ${off} t ${t}: no tetrahedron`);
    }
  }
  // A thin triangle in 2D: rank 2.
  for (const [off, ts] of [[0, [1e-9, 1e-6]], [1e7, [1e-7, 1e-6]], [1e8, [1e-6]]]) {
    for (const t of ts) {
      const pts = [[off, off], [off + 1, off], [off + 0.5, off + t]];
      assert.equal(rank(pts), 2);
      const c = simplices(delaunayCechComplex({ coords: Float64Array.from(pts.flat()), d: 2 }, { maxRadius: Infinity }));
      assert.ok(c.has('0,1,2'), `R4: dcech 2D off ${off} t ${t}: no triangle`);
    }
  }
});
