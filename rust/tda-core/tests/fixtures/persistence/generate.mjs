// Records cases.txt for rust/tda-core/tests/persistence.rs: complexes built
// through the public API of @topolab/tda-wasm 0.3 and the diagrams the C++
// reducer (archive/cpp:test/native/twist_persistence.hpp at 2bfbddcb;
// test/native from 2026-10-11, archive/cpp since 2026-10-16) gives them.
//
//   node rust/tda-core/tests/fixtures/persistence/generate.mjs [path/to/dist] ["<what was built>"]
//
// dist defaults to the checkout's dist/ (npm run build:wasm && npm run
// build:ts). Every input comes from a seeded generator, so a run on the same
// build writes the same file.
//
// Per case:
//   * simplicial: the complex as the arrays the builder returned (vertices,
//     offsets, filtrations; for the hand-made complexes, the arrays given to
//     the API), and for every field of FIELDS the diagram of
//     persistence(complex, { coeff }): the Rust core validates the complex
//     and puts it in the documented order, the C++ persistence_diagram_auto
//     reduces it;
//   * cubical (grids of 1, 4, 5 and 6 axes only: 2D and 3D grids go to other
//     engines): the image as the API takes it ({ values, shape }, NumPy
//     order), the cells of cubicalComplex(image), and the diagram of
//     cubicalPersistence(image, { coeff }), which reduces those cells with
//     the same C++ reducer.
// A diagram is written as the API returns it: one [birth, death, ...] list
// per dimension, from 0 to the top one, in the API's order.
//
// The format (read by the test): a first line naming it, `#` comments,
// `fields p ...`, then per case `case <name>`, `how <text>`, the arrays one
// per line (`vertices`, `offsets`, `filtrations`, or `shape`, `data`,
// `cells`, `dims`, `filtrations`), one `pairs <field> <dimension> <birth
// death ...>` line per field and dimension, and `end`. Numbers that must
// survive bit for bit are the shortest decimal that reads back to the same
// double (JavaScript's own), with `inf`, `-inf` and `-0` spelled out; Rust's
// parser is correctly rounded, so the test reads back every bit.
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';

const here = dirname(fileURLToPath(import.meta.url));
const checkout = resolve(here, '..', '..', '..', '..', '..');
const distDir = resolve(process.argv[2] ?? join(checkout, 'dist'));
const builtFrom = process.argv[3] ?? '(unspecified)';
const api = await import(join(distDir, 'index.js'));
const buildInfo = JSON.parse(readFileSync(join(distDir, 'build_info.json'), 'utf8'));
await api.load();

const FORMAT = 'tda-wasm persistence fixtures, format 1';
const FIELDS = [2, 3, 5, 7, 46337, 2147483647];

// ---- numbers ---------------------------------------------------------------

function decimal(x) {
  assert.equal(typeof x, 'number');
  assert.ok(!Number.isNaN(x), 'NaN in a fixture');
  if (x === Infinity) return 'inf';
  if (x === -Infinity) return '-inf';
  if (Object.is(x, -0)) return '-0';
  const s = String(x);
  assert.ok(Object.is(Number(s), x), `${s} does not read back`);
  return s;
}
const line = (key, values, format = String) =>
  values.length === 0 ? key : `${key} ${Array.from(values, format).join(' ')}`;

/** The `pairs` lines of a diagram ({ pairs, scale, coeff }) over Z/p. */
function diagramLines(diagram, p) {
  assert.equal(diagram.coeff, p);
  return diagram.pairs.map((list, d) => {
    assert.ok(list instanceof Float64Array && list.length % 2 === 0);
    return line(`pairs ${p} ${d}`, list, decimal);
  });
}

// ---- a seeded generator (mulberry32) ----------------------------------------

function rng(seed) {
  let a = seed >>> 0;
  const next = () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
  return {
    next,
    below: (n) => Math.floor(next() * n),
    pick: (list) => list[Math.floor(next() * list.length)],
  };
}

const cloud = (coords, d) => ({ coords: Float64Array.from(coords), d });

// ---- cases -------------------------------------------------------------------

const cases = [];
const names = new Set();

function addSimplicial(name, how, complex) {
  assert.ok(!names.has(name), name);
  names.add(name);
  const lines = [
    `case ${name}`,
    `how ${how}`,
    line('vertices', complex.vertices),
    line('offsets', complex.offsets),
    line('filtrations', complex.filtrations, decimal),
  ];
  for (const p of FIELDS) lines.push(...diagramLines(api.persistence(complex, { coeff: p }), p));
  lines.push('end');
  cases.push(lines.join('\n'));
  console.error(`${name}: ${complex.filtrations.length} simplices`);
}

function addCubical(name, shape, data) {
  assert.ok(!names.has(name), name);
  names.add(name);
  assert.ok(shape.length !== 2 && shape.length !== 3, 'only grids the C++ reducer takes');
  const image = { values: Float64Array.from(data), shape };
  const cells = api.cubicalComplex(image);
  const lines = [
    `case ${name}`,
    `how cubicalComplex({ values, shape: ${JSON.stringify(shape)} }), cubicalPersistence(image, { coeff })`,
    line('shape', shape),
    line('data', image.values, decimal),
    line('cells', cells.cells),
    line('dims', cells.dims),
    line('filtrations', cells.filtrations, decimal),
  ];
  for (const p of FIELDS) lines.push(...diagramLines(api.cubicalPersistence(image, { coeff: p }), p));
  lines.push('end');
  cases.push(lines.join('\n'));
  console.error(`${name}: ${cells.cells.length} cells`);
}

/**
 * A closed simplicial complex from its maximal simplices, as the arrays
 * persistence() takes: every face once (vertex ids increasing), valued by
 * `value(face, facetValues)` in order of increasing dimension, so a face is
 * valued before its cofaces.
 */
function explicit(maximal, value) {
  const key = (s) => s.join(',');
  const faces = new Map();
  for (const s of maximal) {
    const sorted = [...s].sort((a, b) => a - b);
    assert.equal(new Set(sorted).size, sorted.length, `a vertex repeated in ${s}`);
    for (let mask = 1; mask < 1 << sorted.length; mask++) {
      const f = sorted.filter((_, i) => mask & (1 << i));
      faces.set(key(f), f);
    }
  }
  const byKey = (a, b) => (key(a) < key(b) ? -1 : key(a) > key(b) ? 1 : 0);
  const list = [...faces.values()].sort((a, b) => a.length - b.length || byKey(a, b));
  const values = new Map();
  const vertices = [];
  const offsets = [0];
  const filtrations = [];
  for (const f of list) {
    const facetValues =
      f.length === 1 ? [] : f.map((_, i) => values.get(key(f.filter((__, j) => j !== i))));
    const v = value(f, facetValues);
    for (const fv of facetValues) assert.ok(!(fv > v), `not monotone at ${f}`);
    values.set(key(f), v);
    vertices.push(...f);
    offsets.push(vertices.length);
    filtrations.push(v);
  }
  return { vertices, offsets, filtrations };
}

/** A random value from `choices`, raised to the largest facet value (ties keep the drawn zero's sign). */
function monotone(r, choices) {
  return (_face, facetValues) => {
    let v = r.pick(choices);
    for (const fv of facetValues) if (fv > v) v = fv;
    return v;
  };
}

/** A closed surface: every edge in exactly two triangles, no triangle twice; returns the Euler characteristic. */
function closedSurface(triangles) {
  const edges = new Map();
  const seen = new Set();
  const vertices = new Set();
  for (const t of triangles) {
    const s = [...t].sort((a, b) => a - b);
    assert.equal(new Set(s).size, 3, `degenerate triangle ${t}`);
    assert.ok(!seen.has(s.join(',')), `triangle ${t} twice`);
    seen.add(s.join(','));
    for (const v of s) vertices.add(v);
    for (const [a, b] of [[s[0], s[1]], [s[0], s[2]], [s[1], s[2]]]) {
      edges.set(`${a},${b}`, (edges.get(`${a},${b}`) ?? 0) + 1);
    }
  }
  for (const [e, n] of edges) assert.equal(n, 2, `edge ${e} in ${n} triangles`);
  return vertices.size - edges.size + triangles.length;
}

// Rips complexes of points.
{
  const r = rng(1);
  const n = 20;
  const points = [];
  for (let i = 0; i < n; i++) {
    const t = (2 * Math.PI * i) / n + 0.1 * (r.next() - 0.5);
    const rad = 1 + 0.15 * (r.next() - 0.5);
    points.push(rad * Math.cos(t), rad * Math.sin(t));
  }
  addSimplicial('rips_points_circle_2d', 'ripsComplex(20 points on a circle, { maxEdgeLength: Infinity, maxSimplexDim: 2 })', api.ripsComplex(cloud(points, 2), { maxEdgeLength: Infinity, maxSimplexDim: 2 }));
}
{
  const r = rng(2);
  const points = Array.from({ length: 12 * 3 }, () => r.next());
  addSimplicial('rips_points_3d', 'ripsComplex(12 random points in 3D, { maxEdgeLength: 0.9, maxSimplexDim: 3 })', api.ripsComplex(cloud(points, 3), { maxEdgeLength: 0.9, maxSimplexDim: 3 }));
}
{
  const points = [];
  for (let y = 0; y < 4; y++) for (let x = 0; x < 4; x++) points.push(x, y);
  addSimplicial('rips_points_grid_ties', 'ripsComplex(4 x 4 integer grid, { maxEdgeLength: 2, maxSimplexDim: 2 })', api.ripsComplex(cloud(points, 2), { maxEdgeLength: 2, maxSimplexDim: 2 }));
}

// Rips complexes of distance matrices.
{
  const r = rng(3);
  const n = 10;
  const m = new Float64Array(n * n);
  for (let i = 0; i < n; i++) {
    for (let j = 0; j < i; j++) {
      const d = 1 + r.below(4);
      m[i * n + j] = d;
      m[j * n + i] = d;
    }
  }
  addSimplicial('rips_matrix_integer', 'ripsComplex({ distances } of 10 points, integer distances 1..4, { maxEdgeLength: Infinity, maxSimplexDim: 3 })', api.ripsComplex({ distances: m }, { maxEdgeLength: Infinity, maxSimplexDim: 3 }));
}
{
  const r = rng(4);
  const n = 8;
  const m = new Float64Array(n * n);
  for (let i = 0; i < n; i++) {
    for (let j = 0; j < i; j++) {
      const d = r.next() < 0.25 ? Infinity : 0.5 + r.below(5) / 2;
      m[i * n + j] = d;
      m[j * n + i] = d;
    }
  }
  addSimplicial('rips_matrix_infinite', 'ripsComplex({ distances } of 8 points, some Infinity, { maxEdgeLength: Infinity, maxSimplexDim: 2 })', api.ripsComplex({ distances: m }, { maxEdgeLength: Infinity, maxSimplexDim: 2 }));
}

// Alpha complexes in 3D (squared radii).
{
  const r = rng(5);
  const points = Array.from({ length: 60 * 3 }, () => r.next());
  addSimplicial('alpha_3d', 'alphaComplex(60 random points in 3D)', api.alphaComplex(cloud(points, 3)));
}
{
  const r = rng(6);
  const points = [];
  const weights = [];
  for (let i = 0; i < 40; i++) {
    points.push(r.next(), r.next(), r.next());
    weights.push(0.01 * r.next());
  }
  addSimplicial('alpha_3d_weighted', 'alphaComplex(40 random points in 3D, { weights in [0, 0.01) })', api.alphaComplex(cloud(points, 3), { weights }));
}
{
  const points = [];
  for (let z = 0; z < 3; z++) for (let y = 0; y < 3; y++) for (let x = 0; x < 3; x++) points.push(x, y, z);
  addSimplicial('alpha_3d_grid', 'alphaComplex(3 x 3 x 3 integer grid)', api.alphaComplex(cloud(points, 3)));
}

// Alpha complexes in 2D: the coupled alpha complex with every point a
// survivor is the alpha complex of the points; with two colours, the
// complex of the whole cloud.
{
  const r = rng(7);
  const points = Array.from({ length: 18 * 2 }, () => r.next());
  addSimplicial('alpha_2d', 'coupledAlphaComplex(18 random points, { colors: every 0 })', api.coupledAlphaComplex(cloud(points, 2), { colors: new Array(18).fill(0) }));
}
{
  const r = rng(8);
  const points = Array.from({ length: 16 * 2 }, () => r.next());
  const colors = Array.from({ length: 16 }, () => r.below(2));
  addSimplicial('alpha_2d_two_colours', 'coupledAlphaComplex(16 random points, { colors: random })', api.coupledAlphaComplex(cloud(points, 2), { colors }));
}

// Čech complexes (radii).
{
  const r = rng(9);
  const points = Array.from({ length: 12 * 2 }, () => r.next());
  addSimplicial('cech_2d', 'cechComplex(12 random points in 2D, { maxRadius: 0.5, maxSimplexDim: 2 })', api.cechComplex(cloud(points, 2), { maxRadius: 0.5, maxSimplexDim: 2 }));
}
{
  const r = rng(10);
  const points = Array.from({ length: 9 * 3 }, () => r.next());
  addSimplicial('cech_3d', 'cechComplex(9 random points in 3D, { maxRadius: Infinity, maxSimplexDim: 3 })', api.cechComplex(cloud(points, 3), { maxRadius: Infinity, maxSimplexDim: 3 }));
}
{
  const r = rng(11);
  const points = Array.from({ length: 40 * 3 }, () => r.next());
  addSimplicial('delaunay_cech_3d', 'delaunayCechComplex(40 random points in 3D, { maxRadius: Infinity })', api.delaunayCechComplex(cloud(points, 3), { maxRadius: Infinity }));
}

// Hand-made complexes.
const RP2 = [
  [0, 1, 2], [0, 2, 3], [0, 3, 4], [0, 4, 5], [0, 5, 1],
  [1, 2, 4], [2, 3, 5], [3, 4, 1], [4, 5, 2], [5, 1, 3],
];
assert.equal(closedSurface(RP2), 1);
addSimplicial('rp2', 'RP^2 (6 vertices), random values in 0..3', explicit(RP2, monotone(rng(12), [0, 1, 2, 3])));
addSimplicial('rp2_ties', 'RP^2 (6 vertices), values 0 and 1', explicit(RP2, monotone(rng(13), [0, 1])));
{
  // The Klein bottle: a 4 x 4 grid of squares split along a diagonal, with
  // (i, j) ~ (i + 4, j) and (i, 4) ~ (-i, 0).
  const k = 4;
  const v = (i, j) => (j === k ? ((-i % k) + k) % k : j * k + (((i % k) + k) % k));
  const tris = [];
  for (let j = 0; j < k; j++) {
    for (let i = 0; i < k; i++) {
      const [a, b, c, d] = [v(i, j), v(i + 1, j), v(i, j + 1), v(i + 1, j + 1)];
      tris.push([a, b, d], [a, c, d]);
    }
  }
  assert.equal(closedSurface(tris), 0);
  addSimplicial('klein_bottle', 'Klein bottle (4 x 4 grid), random values in 0..2', explicit(tris, monotone(rng(14), [0, 1, 2])));
}
{
  // The 7-vertex torus: {i, i+1, i+3} and {i, i+2, i+3} mod 7.
  const tris = [];
  for (let i = 0; i < 7; i++) tris.push([i, (i + 1) % 7, (i + 3) % 7], [i, (i + 2) % 7, (i + 3) % 7]);
  assert.equal(closedSurface(tris), 0);
  addSimplicial('torus', 'torus (7 vertices), random values in 0..4', explicit(tris, monotone(rng(15), [0, 1, 2, 3, 4])));
}
{
  // The octahedron's boundary.
  const tris = [];
  for (const a of [0, 1]) for (const b of [2, 3]) for (const c of [4, 5]) tris.push([a, b, c]);
  assert.equal(closedSurface(tris), 2);
  addSimplicial('sphere_2', 'S^2 (octahedron), random values in {0, 1.5, 2, 3}', explicit(tris, monotone(rng(16), [0, 1.5, 2, 3])));
}
{
  // The boundary of the 4-simplex.
  const tets = [];
  for (let skip = 0; skip < 5; skip++) tets.push([0, 1, 2, 3, 4].filter((x) => x !== skip));
  addSimplicial('sphere_3', 'S^3 (boundary of the 4-simplex), random values in 0..4', explicit(tets, monotone(rng(17), [0, 1, 2, 3, 4])));
}
{
  // Ties everywhere and both signs of zero: a random clique complex on 12
  // vertices, values from {-0, +0, 1, 2}, so most pairs have length zero.
  const r = rng(18);
  const n = 12;
  const edge = new Set();
  for (let a = 0; a < n; a++) for (let b = a + 1; b < n; b++) if (r.next() < 0.5) edge.add(`${a},${b}`);
  const has = (s) => s.every((a, i) => s.every((b, j) => j <= i || edge.has(`${a},${b}`)));
  const maximal = [];
  for (let a = 0; a < n; a++) maximal.push([a]);
  for (const e of edge) maximal.push(e.split(',').map(Number));
  for (let a = 0; a < n; a++) {
    for (let b = a + 1; b < n; b++) {
      for (let c = b + 1; c < n; c++) {
        if (has([a, b, c]) && r.next() < 0.7) maximal.push([a, b, c]);
        for (let d = c + 1; d < n; d++) if (has([a, b, c, d]) && r.next() < 0.3) maximal.push([a, b, c, d]);
      }
    }
  }
  addSimplicial('ties_signed_zeros', 'random clique complex on 12 vertices, values in {-0, +0, 1, 2}', explicit(maximal, monotone(r, [-0, 0, -0, 0, -0, 0, 1, 2])));
}
{
  // archive/cpp:test/native/test_alpha_persistence.cpp's hollow_and_filled_tetrahedra:
  // each face at the smallest value of the listed simplices containing it.
  const listed = [
    [[0, 1, 2], 1], [[0, 1, 3], 1], [[0, 2, 3], 2], [[1, 2, 3], 2], [[4, 5, 6, 7], 0.5],
  ];
  const value = (f) => Math.min(...listed.filter(([s]) => f.every((x) => s.includes(x))).map(([, v]) => v));
  addSimplicial('hollow_and_filled_tetrahedra', 'a hollow tetrahedron (H2) next to a filled one', explicit(listed.map(([s]) => s), value));
}
addSimplicial('vertices_only', '12 vertices, no edge', explicit(Array.from({ length: 12 }, (_, v) => [v]), ([v]) => (v * 7) % 3));
addSimplicial('single_vertex_negative_zero', 'one vertex at -0', { vertices: [3], offsets: [0, 1], filtrations: [-0] });

// Cubical grids the C++ reducer takes (neither 2D nor 3D). Random values on
// a small grid leave little topology (in the T-construction a pixel touches
// up to 3^d - 1 others); a pixel valued by its number of odd coordinates
// (plus a jitter that leaves ties) gives classes in every dimension.
function parity(shape, r) {
  const n = shape.reduce((a, b) => a * b, 1);
  return Array.from({ length: n }, (_, i) => {
    let odd = 0;
    let rest = i;
    for (let a = shape.length - 1; a >= 0; a--) {
      odd += (rest % shape[a]) % 2;
      rest = Math.floor(rest / shape[a]);
    }
    return odd + r.pick([0, 0.25, 0.5]);
  });
}
{
  const r = rng(19);
  addCubical('cubical_1d', [48], Array.from({ length: 48 }, () => r.below(10)));
  addCubical('cubical_1d_single', [1], [0.5]);
  addCubical('cubical_4d', [3, 3, 3, 3], Array.from({ length: 81 }, () => r.below(10)));
  addCubical('cubical_4d_parity', [4, 4, 4, 4], parity([4, 4, 4, 4], r));
  addCubical('cubical_4d_flat', [4, 3, 1, 2], Array.from({ length: 24 }, () => r.pick([-0, 0, 1, 2, 3])));
  // A 5D shell: the centre pixel (1, 1, 1, 1, 1) enters last, at 9, so an
  // H4 class lives until it does.
  const shell = parity([3, 3, 3, 3, 3], r);
  shell[1 + 3 + 9 + 27 + 81] = 9;
  addCubical('cubical_5d', [3, 3, 3, 3, 3], shell);
  addCubical('cubical_6d', [2, 1, 2, 1, 1, 2], Array.from({ length: 8 }, () => r.next()));
}

// ---- write ---------------------------------------------------------------------

const text =
  [
    FORMAT,
    '# Recorded by rust/tda-core/tests/fixtures/persistence/generate.mjs (see README.md).',
    `# build: ${builtFrom}`,
    `# emscripten ${buildInfo.emscripten}, ${buildInfo.rust}, build mode ${buildInfo.build_mode}, node ${process.version}`,
    line('fields', FIELDS),
    ...cases,
  ].join('\n') + '\n';
const path = join(here, 'cases.txt');
writeFileSync(path, text);
console.error(`wrote ${cases.length} cases, ${text.length} bytes`);
