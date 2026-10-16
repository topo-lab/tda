// Records cases.txt for rust/tda-core/tests/zigzag.rs: zigzags given to the
// public API of @topolab/tda-wasm 0.3 (zigzagPersistence) and what the C++
// engine (archive/cpp:test/native/zigzag_fast.hpp and zigzagPersistenceFlat
// in historical src/persistent_cohomology.cpp at 333ecb76; the engine was in
// test/native from 2026-10-11, on archive/cpp since 2026-10-16) returned,
// plus flat records the API never writes, given to the module's raw export.
//
//   node rust/tda-core/tests/fixtures/zigzag/generate.mjs [path/to/dist] ["<what was built>"]
//
// dist defaults to the checkout's dist/ (npm run build:wasm && npm run
// build:ts). Every input comes from a seeded generator, so a run on the same
// build writes the same file.
//
// Per case:
//   * `records`: the flat records [op_type, cell_id, dimension, value,
//     boundary_size, boundary...] exactly as zigzagPersistence writes them
//     (a removal: dimension 0, no boundary; an operation without a value:
//     value 0), or, for a raw case, as given;
//   * `call index` (no values asked for) or `call values` (every operation
//     has a value);
//   * the module's raw output for those records, in its order:
//     `indices` [dimension, birth, death (-1: essential)] per bar and, for a
//     values call, `values` [dimension, birth, death] per bar; or `error
//     <class> <message>`, the error zigzagPersistence (or, for a raw case,
//     the package's call wrapper) throws;
//   * for an API case, the API's own result: `api index <d> <birth death
//     ...>` (indexPairs, Infinity for an essential bar) and `api values <d>
//     ...` (pairs), one line per dimension in the API's order.
// The generator checks that the API's result is the raw output split by
// dimension, and that the API and the raw export refuse with the same text.
//
// Numbers that must survive bit for bit are the shortest decimal that reads
// back to the same double (JavaScript's own), with `inf`, `-inf`, `-0` and
// `nan` spelled out; Rust's parser is correctly rounded.
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

const here = dirname(fileURLToPath(import.meta.url));
const checkout = resolve(here, '..', '..', '..', '..', '..');
const distDir = resolve(process.argv[2] ?? join(checkout, 'dist'));
const builtFrom = process.argv[3] ?? '(unspecified)';
const api = await import(pathToFileURL(join(distDir, 'index.js')).href);
const { call } = await import(pathToFileURL(join(distDir, 'load.js')).href);
const buildInfo = JSON.parse(readFileSync(join(distDir, 'build_info.json'), 'utf8'));
await api.load();

const FORMAT = 'tda-wasm zigzag fixtures, format 1';

// ---- numbers ---------------------------------------------------------------

function decimal(x) {
  assert.equal(typeof x, 'number');
  if (Number.isNaN(x)) return 'nan';
  if (x === Infinity) return 'inf';
  if (x === -Infinity) return '-inf';
  if (Object.is(x, -0)) return '-0';
  const s = String(x);
  assert.ok(Object.is(Number(s), x), `${s} does not read back`);
  return s;
}
const line = (key, values) => (values.length === 0 ? key : `${key} ${Array.from(values, decimal).join(' ')}`);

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
    chance: (p) => next() < p,
    int32: () => (Math.floor(next() * 4294967296) | 0),
  };
}

// ---- operations and records -----------------------------------------------------

const ins = (cell, boundary, dim, value) => api.insertOp(cell, boundary, dim, value);
const rem = (cell, value) => api.removeOp(cell, value);

/** The records zigzagPersistence writes for `ops` (src/persistence.ts). */
function recordsOf(ops) {
  const out = [];
  for (const op of ops) {
    const boundary = op.type === 'insert' ? op.boundary : [];
    out.push(op.type === 'insert' ? 0 : 1, op.cell, op.type === 'insert' ? op.dim : 0, op.value ?? 0, boundary.length, ...boundary);
  }
  return out;
}

const stripValues = (ops) => ops.map((o) => (o.type === 'insert' ? ins(o.cell, o.boundary, o.dim) : rem(o.cell)));
const withValues = (ops, values) => ops.map((o, i) => (o.type === 'insert' ? ins(o.cell, o.boundary, o.dim, values[i]) : rem(o.cell, values[i])));

/** The raw export's output for `records`, through the package's call wrapper (which turns a C++ exception into a RangeError or an Error with its text). */
function raw(records, wv) {
  try {
    const r = call((m) => m.zigzagPersistenceFlat(Float64Array.from(records), wv));
    return { indices: Array.from(r.indices), values: r.values === undefined ? null : Array.from(r.values) };
  } catch (e) {
    return { error: e.name, message: e.message };
  }
}

/** A per-dimension list split from a flat [d, b, x] list, as the API splits it. */
function split(flat, top, indexForm) {
  const out = Array.from({ length: Math.max(top + 1, 0) }, () => []);
  for (let i = 0; i < flat.length; i += 3) {
    const d = flat[i];
    while (out.length <= d) out.push([]);
    out[d].push(flat[i + 1], indexForm && flat[i + 2] === -1 ? Infinity : flat[i + 2]);
  }
  return out;
}

const cases = [];
const names = new Set();

/** An API case: ops given to zigzagPersistence (with values if every op has one). */
function apiCase(name, how, ops) {
  assert.ok(!names.has(name), name);
  names.add(name);
  const valued = ops.every((o) => o.value !== undefined);
  const records = recordsOf(ops);
  let result;
  let thrown = null;
  try {
    result = api.zigzagPersistence(ops);
  } catch (e) {
    thrown = e;
  }
  const r = raw(records, valued);
  const out = [`case ${name}`, `how ${how}`, line('records', records), `call ${valued ? 'values' : 'index'}`];
  if (thrown) {
    assert.ok(r.error, `${name}: the API refused (${thrown.message}) but the raw export did not`);
    assert.equal(thrown.name, r.error, name);
    assert.equal(thrown.message, r.message, name);
    out.push(`error ${thrown.name} ${thrown.message}`);
  } else {
    assert.ok(!r.error, `${name}: the raw export refused: ${r.message}`);
    const top = ops.reduce((t, o) => (o.type === 'insert' ? Math.max(t, o.dim) : t), -1);
    const idx = split(r.indices, top, true);
    assert.deepEqual(result.indexPairs.map((a) => Array.from(a)), idx, `${name}: indexPairs`);
    out.push(line('indices', r.indices));
    if (valued) {
      const val = split(r.values, top, false);
      assert.deepEqual(result.pairs.map((a) => Array.from(a)), val, `${name}: pairs`);
      out.push(line('values', r.values));
    } else {
      assert.equal(result.pairs, undefined);
      assert.equal(r.values, null);
    }
    idx.forEach((list, d) => out.push(line(`api index ${d}`, list)));
    if (valued) split(r.values, top, false).forEach((list, d) => out.push(line(`api values ${d}`, list)));
  }
  out.push('end');
  cases.push(out.join('\n'));
  return thrown === null;
}

/** Both calls of a valued zigzag: without values (index) and with them. */
function bothCalls(name, how, ops) {
  apiCase(`${name}/index`, how, stripValues(ops));
  apiCase(`${name}/values`, how, ops);
}

/** A raw case: records the API never writes, given to the raw export. */
function rawCase(name, how, records, wv) {
  assert.ok(!names.has(name), name);
  names.add(name);
  const r = raw(records, wv);
  const out = [`case ${name}`, `how ${how}`, line('records', records), `call ${wv ? 'values' : 'index'}`];
  if (r.error) {
    out.push(`error ${r.error} ${r.message}`);
  } else {
    out.push(line('indices', r.indices));
    if (wv) out.push(line('values', r.values));
  }
  out.push('end');
  cases.push(out.join('\n'));
}

// ---- small zigzags: the documented examples and the interval types ---------------------

bothCalls('gudhi_filtered', "GUDHI's documented filtered example (gudhi/zigzag_persistence.h)", [
  ins(2, [], 0, 0.1), ins(4, [], 0, 0.1), ins(5, [2, 4], 1, 0.3), ins(3, [], 0, 0.4),
  ins(6, [2, 3], 1, 0.4), ins(9, [4, 3], 1, 1.2), rem(6, 1.5), rem(5, 2.0),
]);
apiCase('gudhi_basic', "GUDHI's documented index example", [
  ins(0, [], 0), ins(1, [], 0), ins(2, [0, 1], 1), ins(3, [], 0), ins(4, [0, 3], 1), ins(5, [1, 3], 1), rem(4), rem(2),
]);
apiCase('closed_open', 'two vertices, then the edge that merges them', [ins(0, [], 0), ins(1, [], 0), ins(2, [0, 1], 1)]);
apiCase('closed_closed', 'a vertex in and out, then another', [ins(0, [], 0), rem(0), ins(1, [], 0)]);
apiCase('open_closed', 'the edge goes, then a vertex', [ins(0, [], 0), ins(1, [], 0), ins(2, [0, 1], 1), rem(2), rem(1)]);
apiCase('open_open', 'the edge goes and comes back under its id', [ins(0, [], 0), ins(1, [], 0), ins(2, [0, 1], 1), rem(2), ins(2, [0, 1], 1)]);
apiCase('h1', "a triangle's boundary closes, then opens", [
  ins(0, [], 0), ins(1, [], 0), ins(2, [], 0), ins(3, [0, 1], 1), ins(4, [0, 2], 1), ins(5, [1, 2], 1), rem(5),
]);
apiCase('filled_triangle', 'a filled triangle that stays', [
  ins(0, [], 0), ins(1, [], 0), ins(2, [], 0), ins(3, [0, 1], 1), ins(4, [0, 2], 1), ins(5, [1, 2], 1), ins(6, [3, 4, 5], 2),
]);
{
  const ops = [ins(0, [], 0), ins(1, [], 0)];
  for (let k = 0; k < 4; k++) ops.push(ins(2, [0, 1], 1), rem(2));
  apiCase('repetitive_edge', 'one edge id in and out four times', ops);
}
apiCase('one_vertex', 'one vertex', [ins(7, [], 0)]);
apiCase('extreme_ids', 'ids at both ends of the 32-bit range', [
  ins(-2147483648, [], 0), ins(2147483647, [], 0), ins(-1, [2147483647, -2147483648], 1), rem(-1), rem(2147483647), ins(0, [], 0),
]);
apiCase('square_cell', 'a square 2-cell on a 4-cycle (a general cell complex)', [
  ins(10, [], 0), ins(11, [], 0), ins(12, [], 0), ins(13, [], 0),
  ins(20, [10, 11], 1), ins(21, [11, 12], 1), ins(22, [12, 13], 1), ins(23, [10, 13], 1),
  ins(30, [20, 21, 22, 23], 2), rem(30), ins(31, [23, 22, 21, 20], 2),
]);

// ---- the d-sphere with two cells per dimension, up and down ----------------------------

function sphere(top, valued) {
  const id = (k, side) => 2 * k + side;
  const ops = [];
  let t = 0;
  for (let k = 0; k <= top; k++) {
    for (let side = 0; side < 2; side++) {
      const faces = k === 0 ? [] : [id(k - 1, 0), id(k - 1, 1)];
      ops.push(valued ? ins(id(k, side), faces, k, t++) : ins(id(k, side), faces, k));
    }
  }
  for (let k = top; k >= 1; k--) {
    ops.push(valued ? rem(id(k, 1), t++) : rem(id(k, 1)));
    ops.push(valued ? rem(id(k, 0), t++) : rem(id(k, 0)));
  }
  return ops;
}
bothCalls('sphere_20', 'S^20 with two cells per dimension, built up and taken down', sphere(20, true));
apiCase('sphere_300', 'S^300 the same way: a cone of dimension 301', sphere(300, false));

// ---- Rips zigzags: sliding window, oscillating radius, insert only ------------------------

/** n points on a jittered circle (seeded). */
function circle(n, seed) {
  const r = rng(seed);
  const coords = new Float64Array(2 * n);
  for (let i = 0; i < n; i++) {
    const t = (2 * Math.PI * i) / n;
    coords[2 * i] = Math.cos(t) + 0.05 * (r.next() - 0.5);
    coords[2 * i + 1] = Math.sin(t) + 0.05 * (r.next() - 0.5);
  }
  return { coords, d: 2 };
}

/** The simplices of a Rips complex as { vertices, filtration } with boundary ids (largest omitted vertex first). */
function ripsSimplices(points, r) {
  const flat = api.ripsComplex(points, { maxEdgeLength: r, maxSimplexDim: 2 });
  const simplices = [];
  for (let i = 0; i + 1 < flat.offsets.length; i++) {
    simplices.push({ vertices: Array.from(flat.vertices.subarray(flat.offsets[i], flat.offsets[i + 1])), filtration: flat.filtrations[i] });
  }
  const idOf = new Map(simplices.map((s, i) => [s.vertices.join(','), i]));
  for (const s of simplices) {
    s.boundary = s.vertices.length === 1 ? [] : s.vertices.map((_, j) => idOf.get(s.vertices.filter((_, k) => k !== j).join(',')));
  }
  return simplices;
}
const dimOf = (s) => s.vertices.length - 1;

function windowZigzag(simplices, n, w) {
  const byMax = new Map();
  const byMin = new Map();
  simplices.forEach((s, i) => {
    const mx = Math.max(...s.vertices);
    const mn = Math.min(...s.vertices);
    if (mx - mn >= w) return;
    if (!byMax.has(mx)) byMax.set(mx, []);
    if (!byMin.has(mn)) byMin.set(mn, []);
    byMax.get(mx).push(i);
    byMin.get(mn).push(i);
  });
  const facesFirst = (ids) => [...ids].sort((a, b) => dimOf(simplices[a]) - dimOf(simplices[b]));
  const cofacesFirst = (ids) => [...ids].sort((a, b) => dimOf(simplices[b]) - dimOf(simplices[a]));
  const ops = [];
  let t = 0;
  const add = (i) => ops.push(ins(i, simplices[i].boundary, dimOf(simplices[i]), t));
  for (let v = 0; v < w; v++) for (const i of facesFirst(byMax.get(v) ?? [])) add(i);
  for (let k = 0; k + w < n; k++) {
    t++;
    for (const i of cofacesFirst(byMin.get(k) ?? [])) ops.push(rem(i, t));
    t++;
    for (const i of facesFirst(byMax.get(k + w) ?? [])) add(i);
  }
  return ops;
}

function filtrationOrder(simplices) {
  return simplices.map((_, i) => i).sort((a, b) => simplices[a].filtration - simplices[b].filtration || dimOf(simplices[a]) - dimOf(simplices[b]));
}

function updownZigzag(simplices, rLo, cycles) {
  const order = filtrationOrder(simplices);
  const ops = [];
  let t = 0;
  for (const i of order) ops.push(ins(i, simplices[i].boundary, dimOf(simplices[i]), t));
  const upper = order.filter((i) => simplices[i].filtration > rLo);
  for (let c = 0; c < cycles; c++) {
    t++;
    for (let j = upper.length - 1; j >= 0; j--) ops.push(rem(upper[j], t));
    if (c + 1 < cycles) {
      t++;
      for (const i of upper) ops.push(ins(i, simplices[i].boundary, dimOf(simplices[i]), t));
    }
  }
  return ops;
}

const insertOnly = (simplices) => filtrationOrder(simplices).map((i) => ins(i, simplices[i].boundary, dimOf(simplices[i]), simplices[i].filtration));

for (const [n, w, r, seed] of [[24, 6, 0.6, 1], [40, 8, 0.45, 2], [64, 10, 0.3, 3], [120, 12, 0.2, 4]]) {
  const s = ripsSimplices(circle(n, seed), r);
  bothCalls(`window_${n}_${w}`, `sliding-window Rips zigzag of ${n} circle points, window ${w}, radius ${r}`, windowZigzag(s, n, w));
}
for (const [n, r, rLo, cycles, seed] of [[16, 0.8, 0.4, 3, 5], [30, 0.5, 0.25, 2, 6]]) {
  const s = ripsSimplices(circle(n, seed), r);
  bothCalls(`updown_${n}_${cycles}`, `oscillating Rips zigzag of ${n} circle points, radius ${r} down to ${rLo}, ${cycles} cycles`, updownZigzag(s, rLo, cycles));
}
for (const [n, r, seed] of [[20, 0.7, 7], [36, 0.5, 8]]) {
  const s = ripsSimplices(circle(n, seed), r);
  bothCalls(`insert_only_${n}`, `insert-only Rips filtration of ${n} circle points, radius ${r} (values: the Rips values, ties included)`, insertOnly(s));
}

// ---- random zigzags of random cell complexes -------------------------------------------------

/** A random cell complex: the flag complex of a random graph up to triangles, and, when `squares`, squares on some 4-cycles; ids random 32-bit integers. */
function randomComplex(r, n, squares) {
  const cells = [];
  const used = new Set();
  const fresh = () => {
    for (;;) {
      const id = r.chance(0.3) ? r.below(50) - 25 : r.int32();
      if (!used.has(id)) {
        used.add(id);
        return id;
      }
    }
  };
  for (let v = 0; v < n; v++) cells.push({ id: fresh(), dim: 0, faces: [] });
  const edge = new Map();
  for (let a = 0; a < n; a++) {
    for (let b = a + 1; b < n; b++) {
      if (r.chance(0.55)) {
        edge.set(`${a},${b}`, cells.length);
        cells.push({ id: fresh(), dim: 1, faces: [a, b] });
      }
    }
  }
  for (let a = 0; a < n; a++) {
    for (let b = a + 1; b < n; b++) {
      for (let c = b + 1; c < n; c++) {
        const ab = edge.get(`${a},${b}`), ac = edge.get(`${a},${c}`), bc = edge.get(`${b},${c}`);
        if (ab !== undefined && ac !== undefined && bc !== undefined) cells.push({ id: fresh(), dim: 2, faces: [ab, ac, bc] });
      }
    }
  }
  if (squares) {
    for (let a = 0; a < n; a++) {
      for (let b = a + 1; b < n; b++) {
        for (let c = b + 1; c < n; c++) {
          for (let d = c + 1; d < n; d++) {
            const f = [`${a},${b}`, `${b},${c}`, `${c},${d}`, `${a},${d}`].map((k) => edge.get(k));
            if (f.every((x) => x !== undefined) && r.chance(0.3)) cells.push({ id: fresh(), dim: 2, faces: f });
          }
        }
      }
    }
  }
  // 3-cells on the four triangles of some tetrahedra
  const tri = new Map();
  cells.forEach((c, i) => {
    if (c.dim === 2 && c.faces.length === 3) {
      const vs = [...new Set(c.faces.flatMap((e) => cells[e].faces))].sort((x, y) => x - y);
      tri.set(vs.join(','), i);
    }
  });
  for (let a = 0; a < n; a++) {
    for (let b = a + 1; b < n; b++) {
      for (let c = b + 1; c < n; c++) {
        for (let d = c + 1; d < n; d++) {
          const f = [`${b},${c},${d}`, `${a},${c},${d}`, `${a},${b},${d}`, `${a},${b},${c}`].map((k) => tri.get(k));
          if (f.every((x) => x !== undefined) && r.chance(0.5)) cells.push({ id: fresh(), dim: 3, faces: f });
        }
      }
    }
  }
  return cells;
}

function randomZigzag(r, cells, steps, valued) {
  const cofaces = cells.map(() => []);
  cells.forEach((c, i) => c.faces.forEach((f) => cofaces[f].push(i)));
  const live = cells.map(() => false);
  const ops = [];
  for (let s = 0; s < steps; s++) {
    const i = r.below(cells.length);
    if (!live[i]) {
      if (cells[i].faces.every((f) => live[f])) {
        live[i] = true;
        const boundary = cells[i].faces.map((f) => cells[f].id);
        if (r.chance(0.5)) boundary.reverse();
        else if (boundary.length > 0 && r.chance(0.5)) boundary.push(boundary.shift());
        ops.push(ins(cells[i].id, boundary, cells[i].dim));
      }
    } else if (cofaces[i].every((c) => !live[c])) {
      live[i] = false;
      ops.push(rem(cells[i].id));
    }
  }
  return ops;
}

/** Monotone values of a few kinds for `count` operations. */
function valuesOf(r, count, kind) {
  const out = [];
  let x = 0;
  for (let i = 0; i < count; i++) {
    switch (kind) {
      case 'up-ties': if (r.chance(0.6)) x += r.below(3); out.push(x * 0.25); break;
      case 'down': x -= r.next(); out.push(x); break;
      case 'zeros': out.push(i < count / 2 ? (r.chance(0.5) ? -0 : 0) : i); break;
      case 'inf-ends': out.push(i === 0 ? -Infinity : i === count - 1 ? Infinity : i * 1e-300); break;
      case 'large': out.push(1e300 * (i + 1)); break;
      default: throw new Error(kind);
    }
  }
  return out;
}

{
  const r = rng(20261011);
  const kinds = ['up-ties', 'down', 'zeros', 'inf-ends', 'large'];
  for (let k = 0; k < 40; k++) {
    const n = 4 + r.below(4);
    const cells = randomComplex(r, n, k % 2 === 1);
    const ops = randomZigzag(r, cells, 40 + r.below(120), false);
    if (ops.length === 0) continue;
    if (k % 3 === 0) {
      apiCase(`random_${k}`, `a random zigzag of a random ${k % 2 ? 'cell' : 'flag'} complex on ${n} vertices`, ops);
    } else {
      const kind = kinds[k % kinds.length];
      bothCalls(`random_${k}`, `a random zigzag of a random ${k % 2 ? 'cell' : 'flag'} complex on ${n} vertices, values ${kind}`, withValues(ops, valuesOf(r, ops.length, kind)));
    }
  }
}

// ---- refusals through the API: not a zigzag of cell complexes ---------------------------------

const refused = (name, how, ops) => assert.equal(apiCase(name, how, ops), false, `${name} accepted`);
refused('face_missing', 'a face never inserted', [ins(0, [], 0), ins(1, [], 0), ins(2, [0, 5], 1)]);
refused('face_removed', 'a face removed before its coface comes', [ins(0, [], 0), ins(1, [], 0), rem(1), ins(2, [0, 1], 1)]);
refused('inserted_twice', 'a cell inserted while it is in', [ins(0, [], 0), ins(0, [], 0)]);
refused('coface_in', 'a vertex removed under its edge', [ins(0, [], 0), ins(1, [], 0), ins(2, [0, 1], 1), rem(0)]);
refused('remove_absent', 'a cell never inserted removed', [ins(0, [], 0), rem(3)]);
refused('remove_twice', 'a cell removed twice', [ins(0, [], 0), rem(0), rem(0)]);
refused('vertex_faces', 'a vertex with a face', [ins(0, [], 0), ins(1, [0], 0)]);
refused('edge_one_face', 'an edge with one face', [ins(0, [], 0), ins(1, [0], 1)]);
refused('edge_three_faces', 'an edge with three faces', [ins(0, [], 0), ins(1, [], 0), ins(2, [], 0), ins(3, [0, 1, 2], 1)]);
refused('edge_no_face', 'an edge with no face', [ins(0, [], 0), ins(1, [], 1)]);
refused('edge_repeat', 'an edge on one vertex twice', [ins(0, [], 0), ins(1, [0, 0], 1)]);
refused('cell_no_face', 'a 2-cell with no face', [ins(0, [], 0), ins(1, [], 2)]);
refused('face_dimension', 'a 2-cell on vertices', [ins(0, [], 0), ins(1, [], 0), ins(2, [0, 1], 2)]);
refused('order_face_before_repeat', 'a missing face named before a repeat', [ins(0, [], 0), ins(1, [], 0), ins(2, [0, 1], 1), ins(3, [2, 9, 2], 2)]);
refused('order_dimension_before_repeat', 'a face of the wrong dimension named before a repeat', [ins(0, [], 0), ins(1, [], 0), ins(2, [0, 1], 1), ins(3, [2, 0, 2], 2)]);
refused('cell_repeat', 'a 2-cell on one edge twice', [ins(0, [], 0), ins(1, [], 0), ins(2, [0, 1], 1), ins(3, [2, 2], 2)]);
refused('extreme_coface', 'a vertex removed under an edge with a negative id', [ins(-2147483648, [], 0), ins(2147483647, [], 0), ins(-1, [2147483647, -2147483648], 1), rem(2147483647)]);
for (const [a, b, c] of [[10, 11, 12], [10, -11, 12], [-10, -11, 12], [-10, 11, -12], [0, -1, 2]]) {
  refused(`coface_named_${a}_${b}_${c}`, 'the coface a refused removal names (negative ids)', [
    ins(0, [], 0), ins(1, [], 0), ins(2, [], 0), ins(a, [0, 1], 1), ins(b, [0, 2], 1), ins(c, [1, 2], 1), rem(0),
  ]);
}
refused('coface_left', 'a coface that left is not named', [ins(0, [], 0), ins(1, [], 0), ins(5, [0, 1], 1), ins(6, [0, 1], 1), rem(6), rem(0)]);
refused('coface_came_back', 'the copy of a coface that came back', [ins(0, [], 0), ins(1, [], 0), ins(5, [0, 1], 1), rem(5), ins(7, [0, 1], 1), ins(5, [1, 0], 1), rem(1)]);

// ---- refusals through the API: the values ---------------------------------------------------------

const vertices = (values) => values.map((x, i) => ins(i, [], 0, x));
refused('value_nan', 'a NaN value', vertices([0, 1, NaN, 0]));
refused('value_nan_first', 'a NaN value first', vertices([NaN]));
refused('value_wiggle', 'up, then down', vertices([0, 2, 1]));
refused('value_wiggle_down', 'down, then up after a tie', vertices([3, 2, 2, 5]));
refused('value_wiggle_before_nan', 'a change of direction before a NaN', vertices([0, 2, 1, NaN]));
for (const [k, [a, b]] of [[0.0078125, 0], [0.0234375, 0], [-1e-9, -2], [1e21, 0], [Infinity, 1], [2.5, -Infinity], [123.4567895, 0], [5e-7, 0], [1.5e-6, 0], [2.5e-6, 0], [1e300, 0], [-5e-7, -1], [0.1, 0.05], [4503599627370497, 0]].entries()) {
  const lo = a > 0 ? 0 : a - 1;
  refused(`value_spelling_${k}`, `"%f" spelling of ${a} and ${b}`, vertices([lo, a, b]));
}
{
  const ops = [ins(0, [], 0, 1), ins(0, [], 0, 0), ins(1, [], 0, 2)];
  refused('values_before_operations', 'values checked before the operations (with values)', ops);
  refused('operations_without_values', 'the same operations without values', stripValues(ops));
}
assert.equal(apiCase('values_equal_steps', 'equal steps and signed zeros take no side', vertices([0, -0, 0, 1, 1])), true);
assert.equal(apiCase('values_down_equal', 'down with signed zeros', vertices([1, -0, 0, -1])), true);
apiCase('values_down_swapped', 'non-increasing values: endpoints swapped', [ins(0, [], 0, 3), ins(1, [], 0, 2), ins(2, [0, 1], 1, 1)]);
apiCase('values_zero_length', 'a bar of length zero left out', [ins(0, [], 0, 0.5), ins(1, [], 0, 1.25), ins(2, [0, 1], 1, 1.25), ins(3, [], 0, 2), ins(4, [0, 3], 1, 3)]);

// ---- raw records the API never writes ---------------------------------------------------------------

rawCase('raw_empty', 'no records, no values', [], false);
rawCase('raw_empty_values', 'no records, values asked for', [], true);
rawCase('raw_cut_3', 'a record cut short', [0, 1, 0], false);
rawCase('raw_cut_second', 'the second record cut short', [0, 1, 0, 0, 0, 1], false);
rawCase('raw_cut_boundary', 'a boundary cut short', [0, 1, 0, 0, 2, 5], false);
rawCase('raw_negative_boundary_size', 'a negative boundary_size', [0, 1, 0, 0, -1], false);
rawCase('raw_op_type', 'op_type 2', [2, 1, 0, 0, 0], false);
rawCase('raw_op_type_negative', 'op_type -1', [-1, 1, 0, 0, 0], true);
for (const [k, bad] of [1.5, NaN, Infinity, -Infinity, 2147483648, -2147483649, 1e-7, -1e-7, 0.5, 1e300].entries()) {
  ['op_type', 'cell_id', 'dimension', 'boundary_size'].forEach((field, f) => {
    const data = [0, 1, 0, 0, 0];
    data[[0, 1, 2, 4][f]] = bad;
    rawCase(`raw_${field}_${k}`, `${field} ${bad}`, data, false);
  });
  rawCase(`raw_boundary_id_${k}`, `a boundary id ${bad}`, [0, 1, 1, 0, 2, 0, bad], false);
}
rawCase('raw_cell_before_op_type', 'a bad cell_id named before a bad op_type', [3, 0.5, 0, 0, 0], false);
rawCase('raw_negative_dimension', 'an insertion of dimension -1', [0, 0, -1, 0, 0], false);
rawCase('raw_negative_dimension_values', 'an insertion of dimension -1, values asked for', [0, 0, -1, 0, 0], true);
rawCase('raw_accepted', 'the 32-bit ends, -0 fields, a NaN value not looked at, a removal with a dimension and a boundary', [
  0, -2147483648, 0, NaN, 0,
  0, 2147483647, -0, 0.5, -0,
  1, 2147483647, 9, 1, 1, 12345,
], false);
rawCase('raw_nan_value', 'the same with values asked for: the NaN is refused', [
  0, -2147483648, 0, NaN, 0,
  0, 2147483647, -0, 0.5, -0,
  1, 2147483647, 9, 1, 1, 12345,
], true);

// ---- write --------------------------------------------------------------------------------------

const header = [
  FORMAT,
  `# Recorded by rust/tda-core/tests/fixtures/zigzag/generate.mjs from ${builtFrom}`,
  `# build_info: emscripten ${buildInfo.emscripten}, ${buildInfo.rust}, ${buildInfo.build_mode}, node ${process.version}`,
  `# ${cases.length} cases`,
];
const text = `${header.join('\n')}\n${cases.join('\n')}\n`;
writeFileSync(join(here, 'cases.txt'), text);
console.log(`${cases.length} cases, ${text.length} bytes`);
