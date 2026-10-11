// Interleaved medians against 333ecb76. Inputs are the existing 19 cases.
// Wall time decides; CPU time (WebAssembly) and CPU cycles (native), which
// exclude time spent waiting for a core, and the load average are recorded
// next to it, since the machine may be shared.
import assert from 'node:assert/strict';
import { writeFileSync, readFileSync } from 'node:fs';
import { resolve, join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { spawnSync } from 'node:child_process';
import { performance } from 'node:perf_hooks';
import os from 'node:os';
import * as after from '../../dist/index.js';
import { module as afterModule } from '../../dist/load.js';
import { loadCloud, noisyCircle, windowZigzag, updownZigzag, insertOnly } from '../../test/fixtures/zigzag_filtrations.mjs';

const out = resolve(process.argv[2]);
const before = await import(pathToFileURL(join(out, 'before/dist/index.js')));
const { module: beforeModule } = await import(pathToFileURL(join(out, 'before/dist/load.js')));
await before.load(); await after.load();
const median = (a) => [...a].sort((x, y) => x - y)[a.length >> 1];
const ROUNDS = Number(process.env.ROUNDS ?? 9);
const only = process.env.CASES ? new Set(process.env.CASES.split(',').map(Number)) : null;
const circles = (shape, rows) => rows.map(([n, r, extra, cycles]) => ({ shape, cloud: noisyCircle(n), r, extra, cycles }));
const cases = [
  ...[
    ['noisy_circle_2d.json', 0.6, 20], ['sphere_3d.json', 0.5, 50],
    ['dense_ring_sparse_ring_3d.json', 0.4, 80],
  ].map(([file, r, extra]) => ({ name: file, shape: 'window', cloud: loadCloud(file), r, extra })),
  ...circles('window', [[200, .3, 40], [400, .2, 60], [800, .1, 80], [400, .3, 120], [1600, .05, 100], [800, .15, 200], [1600, .08, 160]]),
  ...circles('updown', [[200, .3, .2, 3]]),
  { name: 'dense_ring_sparse_ring_3d.json', shape: 'updown', cloud: loadCloud('dense_ring_sparse_ring_3d.json'), r: .4, extra: .3, cycles: 3 },
  ...circles('updown', [[400, .2, .15, 3], [800, .1, .05, 5], [800, .15, .1, 3]]),
  ...circles('insert', [[200, .3], [400, .2], [800, .1], [800, .15]]),
];
const results = [];
function interleaved(a, b) {
  for (let i = 0; i < 3; i++) { a(); b(); }
  const sample = (fn, batch) => {
    const start = performance.now();
    for (let i = 0; i < batch; i++) fn();
    return (performance.now() - start) / batch;
  };
  const estimate = Math.min(sample(a, 1), sample(b, 1));
  const batch = Math.max(1, Math.ceil(30 / estimate));
  const cpu = (fn, batch) => {
    const start = process.cpuUsage();
    const ms = sample(fn, batch);
    const used = process.cpuUsage(start);
    return [ms, (used.user + used.system) / 1000 / batch];
  };
  const aa = [], bb = [];
  for (let i = 0; i < ROUNDS; i++) {
    if (i % 2) { bb.push(cpu(b, batch)); aa.push(cpu(a, batch)); }
    else { aa.push(cpu(a, batch)); bb.push(cpu(b, batch)); }
  }
  const col = (s, k) => s.map((x) => x[k]);
  return {
    before_ms: median(col(aa, 0)), after_ms: median(col(bb, 0)), ratio: median(col(bb, 0)) / median(col(aa, 0)),
    before_cpu_ms: median(col(aa, 1)), after_cpu_ms: median(col(bb, 1)), cpu_ratio: median(col(bb, 1)) / median(col(aa, 1)),
    batch, before_samples: col(aa, 0), after_samples: col(bb, 0), before_cpu_samples: col(aa, 1), after_cpu_samples: col(bb, 1),
  };
}
for (const [index, c] of cases.entries()) {
  if (only && !only.has(index)) continue;
  const points = { coords: Float64Array.from(c.cloud.pts), d: c.cloud.dim };
  const complex = after.ripsComplex(points, { maxEdgeLength: c.r, maxSimplexDim: 2 });
  const simplices = after.materialize(complex);
  const zz = c.shape === 'window' ? windowZigzag(simplices, c.cloud.n, c.extra)
    : c.shape === 'updown' ? updownZigzag(simplices, c.extra, c.cycles) : insertOnly(simplices);
  const records = [];
  for (const op of zz.ops) {
    const bd = op.type === 'insert' ? op.boundary : [];
    records.push(op.type === 'insert' ? 0 : 1, op.cell, op.type === 'insert' ? op.dim : 0, op.value ?? 0, bd.length, ...bd);
  }
  const flat = Float64Array.from(records);
  const name = `${c.name ?? `circle n=${c.cloud.n}`} ${c.shape} r=${c.r} extra=${c.extra ?? '-'} cycles=${c.cycles ?? '-'}`;
  for (const values of [false, true]) {
    const load_before = os.loadavg();
    const ops = values ? zz.ops : zz.ops.map(({ value, ...op }) => op);
    const wasmBefore = () => beforeModule().zigzagPersistenceFlat(flat, values);
    const wasmAfter = () => afterModule().zigzagPersistenceFlat(flat, values);
    assert.deepEqual(wasmAfter(), wasmBefore());
    const frame = Buffer.alloc(16 + flat.length * 8);
    frame.writeBigUInt64LE(BigInt(values), 0); frame.writeBigUInt64LE(BigInt(flat.length), 8);
    flat.forEach((x, i) => frame.writeDoubleLE(x, 16 + i * 8));
    const file = join(out, 'benchmark.bin'); writeFileSync(file, frame);
    const native = (engine, repeats) => {
      const r = spawnSync(join(out, engine), [file, String(repeats)], { encoding: 'utf8', maxBuffer: 64 * 2 ** 20 });
      assert.equal(r.status, 0, r.stderr);
      return r.stdout.trim();
    };
    assert.equal(native('cpp', 0), native('rust', 0));
    const raw = interleaved(wasmBefore, wasmAfter);
    const api = interleaved(() => before.zigzagPersistence(ops), () => after.zigzagPersistence(ops));
    // Each line: wall ms, CPU cycles and retired instructions per call.
    const timed = (engine, repeats) => native(engine, repeats).split(' ').map(Number);
    const first = Math.min(timed('cpp', 1)[0], timed('rust', 1)[0]);
    const batch = Math.max(1, Math.ceil(30 / first));
    const aa = [], bb = [];
    for (let i = 0; i < ROUNDS; i++) {
      if (i % 2) { bb.push(timed('rust', batch)); aa.push(timed('cpp', batch)); }
      else { aa.push(timed('cpp', batch)); bb.push(timed('rust', batch)); }
    }
    const col = (s, k) => s.map((x) => x[k]);
    const nativeRow = {
      before_ms: median(col(aa, 0)), after_ms: median(col(bb, 0)), ratio: median(col(bb, 0)) / median(col(aa, 0)),
      before_cycles: median(col(aa, 1)), after_cycles: median(col(bb, 1)), cycles_ratio: median(col(bb, 1)) / median(col(aa, 1)),
      before_instructions: median(col(aa, 2)), after_instructions: median(col(bb, 2)),
      batch, before_samples: col(aa, 0), after_samples: col(bb, 0), before_cycle_samples: col(aa, 1), after_cycle_samples: col(bb, 1),
    };
    const row = { case: index, name, ops: zz.ops.length, values, load_before, load_after: os.loadavg(), raw, api, native: nativeRow };
    results.push(row);
    console.log(JSON.stringify({ case: index, name, ops: row.ops, values, load: row.load_after[0].toFixed(1), raw: [raw.ratio, raw.cpu_ratio].map((x) => x.toFixed(3)), api: [api.ratio, api.cpu_ratio].map((x) => x.toFixed(3)), native: [nativeRow.ratio, nativeRow.cycles_ratio].map((x) => x.toFixed(3)) }));
    writeFileSync(join(out, 'speed.json'), JSON.stringify({
      metadata: { date: new Date().toISOString(), cpu: os.cpus()[0].model, cores: os.cpus().length, platform: `${os.platform()} ${os.release()}`, node: process.version, runs: ROUNDS, warmup: 3, target_batch_ms: 30, baseline: '333ecb76', before_build: JSON.parse(readFileSync(join(out, 'before/dist/build_info.json'))), after_build: JSON.parse(readFileSync(new URL('../../dist/build_info.json', import.meta.url))) },
      results,
    }, null, 2) + '\n');
  }
}
before.unload(); after.unload();
const regressions = results.flatMap((r) => ['raw', 'api', 'native'].filter((k) => r[k].ratio > 1).map((k) => ({ case: r.case, name: r.name, values: r.values, path: k, ratio: r[k].ratio, cpu_or_cycles_ratio: r[k].cpu_ratio ?? r[k].cycles_ratio })));
console.log(JSON.stringify({ comparisons: results.length * 3, regressions }, null, 2));
if (regressions.length) process.exitCode = 1;
