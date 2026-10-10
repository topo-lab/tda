/**
 * @topolab/tda-wasm side of the comparison: a persistent worker driven by run_bench.py.
 *
 *   node --expose-gc js_worker.mjs --dist <dir>
 *
 * `<dir>` is a build's dist/ (index.js, tda.wasm and the declaration files).
 *
 * Same JSON-lines protocol as py_worker.py (hello / setup / run / summarize /
 * teardown, plus `public` for the coverage list). The API calls themselves
 * live in adapter.mjs; this file only loads inputs, times the prepared
 * closure, and reads results for the agreement check.
 *
 * Timing rule: `run` times exactly the closure from adapter.mjs `prepare`,
 * which is one API call (two for the rows whose Python counterpart starts one
 * step earlier: the volume-optimal-cycle rows take points in, the Betti rows a
 * complex, the Rips complex-and-diagram row builds the complex) and returns
 * the API's own result. A full gc() runs before every timed call, outside the
 * timer. Results are plain objects of typed arrays: nothing to release.
 */
import { readFileSync, writeFileSync } from 'node:fs';
import { join, dirname } from 'node:path';
import { fileURLToPath } from 'node:url';
import { createInterface } from 'node:readline';
import { loadBuild, publicFunctions, OURS } from './adapter.mjs';

const HERE = dirname(fileURLToPath(import.meta.url));
const DATA = join(HERE, 'data');
const MAN = JSON.parse(readFileSync(join(DATA, 'manifest.json'), 'utf8'));

// Protocol on fd 1; anything a library prints goes to stderr.
const send = (obj) => process.stdout.write(JSON.stringify(obj, (k, v) => (typeof v === 'number' && !Number.isFinite(v) ? String(v) : v)) + '\n');
for (const k of ['log', 'info', 'warn', 'debug']) console[k] = (...a) => process.stderr.write(a.join(' ') + '\n');

const argv = process.argv.slice(2);
const opt = (name) => { const i = argv.indexOf(name); return i >= 0 ? argv[i + 1] : undefined; };
const paths = { dist: opt('--dist') };
if (!paths.dist) throw new Error('--dist <dir> is required');
if (typeof globalThis.gc !== 'function') throw new Error('run node with --expose-gc');

const TYPED = { float64: Float64Array, int32: Int32Array, uint32: Uint32Array };
function load(name) {
  const m = MAN.datasets[name];
  if (!m) throw new Error(`no dataset ${name}`);
  const buf = readFileSync(join(DATA, m.file));
  const T = TYPED[m.dtype];
  return new T(buf.buffer.slice(buf.byteOffset, buf.byteOffset + buf.byteLength));
}

/** data spec -> inputs: plain names load one array; composite kinds load a family. */
function loadInputs(data) {
  const x = {};
  for (const [key, name] of Object.entries(data ?? {})) {
    if (key === 'complex') {
      x.complex = { vertices: load(`${name}_vertices`), offsets: load(`${name}_offsets`), filtrations: load(`${name}_filtrations`) };
    } else if (key === 'zigzag') {
      x.zigzag = { ops: load(`${name}_ops`), filtration: load(`${name}_filtration`), boundary: load(`${name}_boundary`) };
    } else {
      x[key] = load(name);
    }
  }
  return x;
}

// ---------------------------------------------------------------------------
// result readers (outside the timer)
// ---------------------------------------------------------------------------
let OUT = null;
function writeRows(impl, tag, rows, width) {
  const f = join(OUT, `js__${impl.replace(/[/:]/g, '_')}__${tag}.bin`);
  writeFileSync(f, Buffer.from(rows.buffer, rows.byteOffset, rows.byteLength));
  return { file: f, shape: [rows.length / width, width] };
}
/**
 * A complex as rows [dim, v0, v1, v2, v3, filtration] (vertices sorted, -1
 * padded), sorted by (dim, vertices): the agreement check matches simplices
 * by vertex set. `vertsOf(i)` returns simplex i's vertices, or null for cells
 * that have no vertex labels (cubical cells), which are compared by value only.
 */
function complexRows(impl, n, dimOf, vertsOf, filtOf) {
  const rows = new Float64Array(6 * n);
  for (let i = 0; i < n; i++) {
    const v = vertsOf(i);
    rows[6 * i] = dimOf(i);
    for (let j = 0; j < 4; j++) rows[6 * i + 1 + j] = v && j < v.length ? v[j] : -1;
    if (v && v.length > 4) throw new Error('keyed rows hold at most 4 vertices');
    rows[6 * i + 5] = filtOf(i);
  }
  const idx = new Uint32Array(n).map((_, i) => i).sort((a, b) => {
    for (let c = 0; c < 6; c++) { const d = rows[6 * a + c] - rows[6 * b + c]; if (d) return d; }
    return 0;
  });
  const sorted = new Float64Array(6 * n);
  idx.forEach((j, i) => sorted.set(rows.subarray(6 * j, 6 * j + 6), 6 * i));
  return { kind: 'complex', ...writeRows(impl, 'complex', sorted, 6) };
}
const sortedVerts = (a) => Array.from(a).sort((x, y) => x - y);
function fromFlat(impl, flat) {
  const { offsets, vertices, filtrations } = flat;
  return complexRows(impl, filtrations.length, (i) => offsets[i + 1] - offsets[i] - 1,
    (i) => sortedVerts(vertices.subarray(offsets[i], offsets[i + 1])), (i) => filtrations[i]);
}
/** A diagram `{ pairs }` (one `[birth, death, …]` array per dimension) as rows [dim, birth, death]. */
function diagramRows(impl, pairs, tag = 'diagram') {
  let m = 0;
  for (const p of pairs) m += p.length / 2;
  const rows = new Float64Array(3 * m);
  let at = 0;
  pairs.forEach((p, k) => {
    for (let i = 0; i < p.length; i += 2) { rows[at++] = k; rows[at++] = p[i]; rows[at++] = p[i + 1]; }
  });
  return { kind: 'diagram', ...writeRows(impl, tag, rows, 3) };
}
function kfoldSummary(impl, flat, mosaicVertices, diagnostics) {
  const radii = new Map();
  const counts = {};
  if (flat) {
    for (let i = 0; i + 1 < flat.offsets.length; i++) {
      const size = flat.offsets[i + 1] - flat.offsets[i];
      counts[size - 1] = (counts[size - 1] ?? 0) + 1;
      if (size === 1) radii.set(flat.vertices[flat.offsets[i]], flat.filtrations[i]);
    }
  }
  const verts = mosaicVertices.map((v, i) => ({ key: [...v].sort((a, b) => a - b), r: radii.get(i) ?? null }));
  verts.sort((a, b) => { for (let j = 0; j < a.key.length; j++) if (a.key[j] !== b.key[j]) return a.key[j] - b.key[j]; return 0; });
  const f = join(OUT, `js__${impl.replace(/[/:]/g, '_')}__mosaic.json`);
  // +Infinity (a radius the builder clamps, see WASM_HONESTY.md) is carried as the string "Infinity".
  writeFileSync(f, JSON.stringify({ vertices: verts.map((v) => v.key), radii: verts.map((v) => (v.r === null ? null : String(v.r))) }));
  return { kind: 'kfold', file: f, cells_by_dim: counts, has_radii: !!flat, diagnostics };
}
const sortedSimplices = (list) => list.map((s) => [...s].sort((a, b) => a - b)).sort((a, b) => {
  for (let j = 0; j < Math.min(a.length, b.length); j++) if (a[j] !== b[j]) return a[j] - b[j];
  return a.length - b.length;
});
/** Bars `[birth, death, …]` per dimension as rows [dim, birth, death]. */
function barRows(impl, perDim) {
  return { ...diagramRows(impl, perDim, 'bars'), kind: 'bars' };
}

const READERS = {
  complex: (impl, r) => fromFlat(impl, r),
  complexAndDiagram: (impl, r) => ({ kind: 'complex+diagram', complex: fromFlat(impl, r.complex), diagram: diagramRows(impl, r.pairs) }),
  diagram: (impl, r) => diagramRows(impl, r.pairs),
  diagramWithRepresentatives: (impl, r) => {
    const s = diagramRows(impl, r.pairs);
    const byDim = [];
    for (const d of r.representatives.dims) byDim[d] = (byDim[d] ?? 0) + 1;
    s.representatives = Array.from(byDim, (v) => v ?? 0);
    return s;
  },
  ints: (impl, r) => ({ kind: 'ints', values: Array.from(r) }),
  // One Uint32Array curve per dimension, written as grid x dimensions rows.
  curves: (impl, m) => {
    const dims = m.length, g = dims ? m[0].length : 0;
    const rows = new Float64Array(g * dims);
    for (let d = 0; d < dims; d++) for (let i = 0; i < g; i++) rows[i * dims + d] = m[d][i];
    return { kind: 'array', ...writeRows(impl, 'array', rows, Math.max(dims, 1)) };
  },
  vector: (impl, v) => ({ kind: 'array', ...writeRows(impl, 'array', Float64Array.from(v), 1) }),
  // Row-major [rows = persistence][columns = birth], as GUDHI's flat image.
  image: (impl, r) => ({ kind: 'array', ...writeRows(impl, 'array', Float64Array.from(r.values), r.shape[1]) }),
  distance: (impl, r) => ({ kind: 'scalar', value: r.distance }),
  cubicalCells: (impl, r) => complexRows(impl, r.filtrations.length, () => 0, () => null, (i) => r.filtrations[i]),
  zigzagIndex: (impl, r) => barRows(impl, r.indexPairs),
  zigzagValues: (impl, r) => barRows(impl, r.pairs),
  kfold: (impl, r) => kfoldSummary(impl, r, r.mosaicVertices, r.diagnostics),
  kfoldPersistence: (impl, r) => ({
    ...kfoldSummary(impl, r.complex, r.complex.mosaicVertices, r.complex.diagnostics), diagram: diagramRows(impl, r.pairs)
  }),
  voc: (impl, res) => {
    const list = build.mod.materialize(res);
    const cycles = list.filter((c) => c.found).map((c) => ({
      birth: c.birth, death: c.death, volume: sortedSimplices(c.volumeSimplices), boundary: sortedSimplices(c.cycleSimplices)
    }));
    cycles.sort((a, b) => a.birth - b.birth || a.death - b.death);
    const f = join(OUT, `js__${impl.replace(/[/:]/g, '_')}__voc.json`);
    writeFileSync(f, JSON.stringify(cycles));
    return { kind: 'voc', file: f, count: cycles.length, not_found: list.length - cycles.length };
  }
};

// ---------------------------------------------------------------------------
// protocol
// ---------------------------------------------------------------------------
const build = await loadBuild(paths);
const state = { fns: new Map(), kept: new Map() };

async function handle(req) {
  switch (req.cmd) {
    case 'hello':
      return {
        pid: process.pid, node: process.version, v8: process.versions.v8, execArgv: process.execArgv,
        paths, initMs: build.initMs, version: build.mod.version()
      };
    case 'public':
      return { ...publicFunctions(paths), version: build.mod.version() };
    case 'setup': {
      state.fns.clear(); state.kept.clear();
      globalThis.gc();
      const t0 = performance.now();
      for (const spec of req.impls) {
        const entry = OURS[spec.id];
        if (!entry) throw new Error(`adapter.mjs has no entry ${spec.id}`);
        const x = loadInputs(spec.data);
        state.fns.set(spec.id, { fn: entry.prepare(build, x, spec.params ?? {}), result: entry.result });
      }
      return { setup_ms: performance.now() - t0 };
    }
    case 'run': {
      // `reps` > 1 (the size sweeps): the closure runs reps times back to back
      // and the reply is the time per call. Each result is dropped when the
      // next one has been returned (inside the timer, as Python's reference
      // count frees the previous result); the last one is kept or dropped
      // after the timer stops, as for a single call.
      const e = state.fns.get(req.impl);
      const reps = req.reps ?? 1;
      state.kept.delete(req.impl);
      globalThis.gc();
      const c0 = process.cpuUsage();
      const t0 = performance.now();
      let res = e.fn();
      for (let r = 1; r < reps; r++) res = e.fn();
      const t1 = performance.now();
      const c = process.cpuUsage(c0);
      if (req.keep) state.kept.set(req.impl, res);
      res = null;
      return { ms: (t1 - t0) / reps, cpu_ms: (c.user + c.system) / 1000 / reps, reps };
    }
    case 'summarize': {
      OUT = req.out;
      const e = state.fns.get(req.impl);
      const res = state.kept.get(req.impl);
      state.kept.delete(req.impl);
      return { summary: READERS[e.result](req.impl, res) };
    }
    case 'teardown':
      state.fns.clear(); state.kept.clear();
      globalThis.gc();
      return {};
    default:
      throw new Error(`unknown command ${req.cmd}`);
  }
}

const rl = createInterface({ input: process.stdin, crlfDelay: Infinity });
for await (const line of rl) {
  if (!line.trim()) continue;
  let reply;
  try {
    reply = { ok: true, ...(await handle(JSON.parse(line))) };
  } catch (err) {
    reply = { ok: false, error: String(err?.message ?? err), trace: String(err?.stack ?? '').slice(-2000) };
  }
  send(reply);
}
