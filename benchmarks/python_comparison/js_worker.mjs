/**
 * tda-wasm side of the comparison: a persistent worker driven by run_bench.py.
 *
 *   node --expose-gc js_worker.mjs --dist <dir> [--rust-core <rust_core.js>] [--ladder <tda_ladder.js>]
 *
 * Same JSON-lines protocol as py_worker.py (hello / setup / run / summarize /
 * teardown, plus `public` for the coverage list). The API calls themselves
 * live in adapter.mjs; this file only loads inputs, times the prepared
 * closure, and reads results for the agreement check.
 *
 * Timing rule: `run` times exactly the closure from adapter.mjs `prepare`,
 * which is one API call (two for the volume-optimal-cycle rows, which take
 * points in) and returns the API's own result object or typed arrays. A full
 * gc() runs before every timed call, outside the timer. A handle that is not
 * kept is disposed right after the timer stops.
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
const paths = { dist: opt('--dist'), rustCore: opt('--rust-core'), ladder: opt('--ladder') };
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
function fromObjects(impl, simplices) {
  return complexRows(impl, simplices.length, (i) => simplices[i].vertices.length - 1,
    (i) => sortedVerts(simplices[i].vertices), (i) => simplices[i].filtration);
}
function fromFlat(impl, flat) {
  const { offsets, vertices, filtrations } = flat;
  return complexRows(impl, filtrations.length, (i) => offsets[i + 1] - offsets[i] - 1,
    (i) => sortedVerts(vertices.subarray(offsets[i], offsets[i + 1])), (i) => filtrations[i]);
}
function diagramRows(impl, pairs, tag = 'diagram') {
  const rows = new Float64Array(3 * pairs.length);
  pairs.forEach((p, i) => { rows[3 * i] = p.dimension; rows[3 * i + 1] = p.birth; rows[3 * i + 2] = p.death; });
  return { kind: 'diagram', ...writeRows(impl, tag, rows, 3) };
}
const flatDiagram = (impl, f) => ({ kind: 'diagram', ...writeRows(impl, 'diagram', Float64Array.from(f), 3) });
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

// Readers accept both API generations: the object API of 07d79435 and the
// flat API (typed arrays as results; local change for the flat-API branch).
const flatOfResult = (r) => r.flat ?? (r.offsets ? r : flatOfObjects(r.simplices));
const pairsOfResult = (r) => (r instanceof Float64Array ? r : r.flatPairs ?? r.pairs);
const diagramOf = (impl, r) => {
  const p = pairsOfResult(r);
  return p instanceof Float64Array ? flatDiagram(impl, p) : diagramRows(impl, p);
};
const READERS = {
  complexObjects: (impl, r) => (r.simplices ? fromObjects(impl, r.simplices) : fromFlat(impl, flatOfResult(r))),
  complexFlat: (impl, r) => fromFlat(impl, flatOfResult(r)),
  handle: (impl, h) => { try { return fromFlat(impl, flatOfResult(h.simplices())); } finally { h.dispose(); } },
  pipeline: (impl, r) => flatDiagram(impl, r.persistence ? r.persistence.flatPairs : r.pairs),
  pipelineWithSimplices: (impl, r) => ({
    kind: 'complex+diagram', complex: fromFlat(impl, flatOfResult(r.complex)), diagram: flatDiagram(impl, r.persistence ? r.persistence.flatPairs : r.pairs)
  }),
  complexAndPersistence: (impl, r) => ({
    kind: 'complex+diagram', complex: fromObjects(impl, r.complex.simplices), diagram: diagramRows(impl, r.persistence.pairs)
  }),
  persistence: (impl, r) => diagramOf(impl, r),
  persistenceWithRepresentatives: (impl, r) => {
    const byDim = [];
    if (r.pairs instanceof Float64Array) {
      // Integrated API (RipsRepresentatives): representative i stands for pair pairIndex[i].
      const s = flatDiagram(impl, r.pairs);
      for (const p of r.pairIndex) { const d = r.pairs[3 * p]; byDim[d] = (byDim[d] ?? 0) + 1; }
      s.representatives = Array.from(byDim, (v) => v ?? 0);
      return s;
    }
    const s = diagramRows(impl, r.pairs);
    for (const rep of r.representatives) byDim[rep.dimension] = (byDim[rep.dimension] ?? 0) + 1;
    s.representatives = Array.from(byDim, (v) => v ?? 0);
    return s;
  },
  flatPairs: (impl, f) => flatDiagram(impl, f),
  betti: (impl, r) => ({ kind: 'ints', values: r.betti ?? Array.from(r) }),
  // Old: one Betti vector per grid value; flat API: one Uint32Array curve per
  // dimension. Both are written as grid x dimensions rows.
  matrix: (impl, m) => {
    if (m.length > 0 && ArrayBuffer.isView(m[0])) {
      const dims = m.length, g = m[0].length;
      const rows = new Float64Array(g * dims);
      for (let d = 0; d < dims; d++) for (let i = 0; i < g; i++) rows[i * dims + d] = m[d][i];
      return { kind: 'array', ...writeRows(impl, 'array', rows, dims) };
    }
    return { kind: 'array', ...writeRows(impl, 'array', Float64Array.from(m.flat()), m[0]?.length ?? 1) };
  },
  vector: (impl, v) => ({ kind: 'array', ...writeRows(impl, 'array', Float64Array.from(v), 1) }),
  image: (impl, r) => ({ kind: 'array', ...writeRows(impl, 'array', Float64Array.from(r.image), r.width) }),
  scalar: (impl, v) => ({ kind: 'scalar', value: v }),
  cubicalCells: (impl, r) => (r.simplices
    ? complexRows(impl, r.simplices.length, () => 0, () => null, (i) => r.simplices[i].filtration)
    : complexRows(impl, r.filtrations.length, () => 0, () => null, (i) => r.filtrations[i])),
  zigzagIndex: (impl, r) => {
    const rows = new Float64Array(3 * r.bars.length);
    r.bars.forEach((b, i) => { rows[3 * i] = b.dimension; rows[3 * i + 1] = b.birth_index; rows[3 * i + 2] = b.death_index < 0 ? Infinity : b.death_index; });
    return { kind: 'bars', ...writeRows(impl, 'bars', rows, 3) };
  },
  zigzagFiltered: (impl, r) => {
    const rows = new Float64Array(3 * r.bars.length);
    r.bars.forEach((b, i) => { rows[3 * i] = b.dimension; rows[3 * i + 1] = b.birth_value; rows[3 * i + 2] = b.death_value; });
    return { kind: 'bars', ...writeRows(impl, 'bars', rows, 3) };
  },
  kfold: (impl, r) => kfoldSummary(impl, flatOfResult(r), r.mosaicVertices, r.diagnostics),
  kfoldHandle: (impl, h) => { try { const s = h.simplices(); return kfoldSummary(impl, flatOfResult(s), h.extras.mosaicVertices, h.extras.diagnostics); } finally { h.dispose(); } },
  kfoldPipeline: (impl, r) => ({ ...kfoldSummary(impl, null, r.extras.mosaicVertices, r.extras.diagnostics), diagram: flatDiagram(impl, r.persistence ? r.persistence.flatPairs : r.pairs) }),
  voc: (impl, res) => {
    // Integrated API: VolumeOptimalCycles (typed arrays); materialize() gives the result objects.
    const list = res && res.births ? build.mod.materialize(res) : Array.isArray(res) ? res : [res];
    const cycles = list.filter((c) => c.found !== false).map((c) => ({
      birth: c.birth, death: c.death, volume: sortedSimplices(c.volumeSimplices), boundary: sortedSimplices(c.cycleSimplices)
    }));
    cycles.sort((a, b) => a.birth - b.birth || a.death - b.death);
    const f = join(OUT, `js__${impl.replace(/[/:]/g, '_')}__voc.json`);
    writeFileSync(f, JSON.stringify(cycles));
    return { kind: 'voc', file: f, count: cycles.length, not_found: list.length - cycles.length };
  }
};
function flatOfObjects(simplices) {
  const offsets = new Uint32Array(simplices.length + 1);
  const vs = [];
  const filtrations = new Float64Array(simplices.length);
  simplices.forEach((s, i) => { vs.push(...s.vertices); offsets[i + 1] = vs.length; filtrations[i] = s.filtration; });
  return { vertices: Int32Array.from(vs), offsets, filtrations };
}

// ---------------------------------------------------------------------------
// protocol
// ---------------------------------------------------------------------------
const build = await loadBuild(paths);
const state = { fns: new Map(), kept: new Map() };
const isHandle = (r) => r && typeof r === 'object' && typeof r.dispose === 'function' && 'numSimplices' in r;
const release = (r) => { if (isHandle(r) && !r.disposed) r.dispose(); };

async function handle(req) {
  switch (req.cmd) {
    case 'hello':
      return {
        pid: process.pid, node: process.version, v8: process.versions.v8, execArgv: process.execArgv,
        paths, initMs: build.initMs, rustCoreInitMs: build.rcInitMs,
        rustCoreVersion: build.rc?.rustCoreVersion ? build.rc.rustCoreVersion() : null
      };
    case 'public':
      return publicFunctions(paths);
    case 'setup': {
      for (const r of state.kept.values()) release(r);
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
      // and the reply is the time per call. Each result is released when the
      // next one has been returned (inside the timer, as Python's reference
      // count frees the previous result); the last one is kept or released
      // after the timer stops, as for a single call.
      const e = state.fns.get(req.impl);
      const reps = req.reps ?? 1;
      if (state.kept.has(req.impl)) { release(state.kept.get(req.impl)); state.kept.delete(req.impl); }
      globalThis.gc();
      const c0 = process.cpuUsage();
      const t0 = performance.now();
      let res = e.fn();
      for (let r = 1; r < reps; r++) {
        const next = e.fn();
        release(res);
        res = next;
      }
      const t1 = performance.now();
      const c = process.cpuUsage(c0);
      if (req.keep) state.kept.set(req.impl, res);
      else release(res);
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
      for (const r of state.kept.values()) release(r);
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
