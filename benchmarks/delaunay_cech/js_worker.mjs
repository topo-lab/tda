// Persistent Node worker of benchmarks/delaunay_cech/run_bench.py.
//
//   node --expose-gc js_worker.mjs <new dist> <base dist>
//
// One JSON request per stdin line, one JSON reply per stdout line:
//   {"cmd":"load","name":"torus3d_200","file":"data/torus3d_200.bin"}
//   {"cmd":"run","impl":"new.computeCechPipeline","data":"torus3d_200","r":0.35}
// "run" collects garbage, then times the library call alone (the method and
// the result object it returns), and replies with the wall and CPU time and
// the diagram or complex as flat arrays for the agreement check, which the
// driver makes outside the timer.
import { readFileSync } from 'node:fs';
import { createInterface } from 'node:readline';
import { performance } from 'node:perf_hooks';
import { join, resolve } from 'node:path';

const [newDist, baseDist] = process.argv.slice(2).map((p) => resolve(p));
const engines = {};
for (const [key, dist] of [['new', newDist], ['base', baseDist]]) {
  const { GudhiPersistentCohomology } = await import(join(dist, 'persistent_cohomology.js'));
  const g = new GudhiPersistentCohomology();
  await g.initialize();
  engines[key] = g;
}
const data = {};

const MAX_SIMPLEX_DIM = 3;
const FIELD = 2;
const CALLS = {
  computeCechPipeline: (g, x, r) => g.computeCechPipeline(x, 3, r, MAX_SIMPLEX_DIM, FIELD),
  computeCechComplexFlat: (g, x, r) => g.computeCechComplexFlat(x, 3, r, MAX_SIMPLEX_DIM),
};
const summarize = (method, result) =>
  method === 'computeCechPipeline'
    ? { pairs: Array.from(result.persistence.flatPairs) }
    : { simplices: result.flat.filtrations.length };

function reply(obj) {
  process.stdout.write(JSON.stringify(obj) + '\n');
}

reply({ ok: true, node: process.version, v8: process.versions.v8, execArgv: process.execArgv, newDist, baseDist });
const rl = createInterface({ input: process.stdin });
for await (const line of rl) {
  if (!line.trim()) continue;
  const req = JSON.parse(line);
  try {
    if (req.cmd === 'load') {
      const buf = readFileSync(req.file);
      data[req.name] = new Float64Array(buf.buffer, buf.byteOffset, buf.byteLength / 8).slice();
      reply({ ok: true });
    } else if (req.cmd === 'run') {
      const [engine, method] = req.impl.split('.');
      const g = engines[engine];
      const x = data[req.data];
      global.gc();
      const cpu0 = process.cpuUsage();
      const t0 = performance.now();
      const result = CALLS[method](g, x, req.r);
      const t1 = performance.now();
      const cpu = process.cpuUsage(cpu0);
      reply({ ok: true, ms: t1 - t0, cpu_ms: (cpu.user + cpu.system) / 1000, ...(req.summary ? summarize(method, result) : {}) });
    } else if (req.cmd === 'fullCechDiagram') {
      // Oracle, untimed: computeCechComplexFlat + computePersistenceFlat on
      // the build under test (the full Čech complex and its diagram).
      const g = engines.new;
      const flat = g.computeCechComplexFlat(data[req.data], 3, req.r, MAX_SIMPLEX_DIM);
      reply({ ok: true, pairs: Array.from(g.computePersistenceFlat(flat, FIELD).flatPairs) });
    } else if (req.cmd === 'quit') {
      reply({ ok: true });
      break;
    }
  } catch (error) {
    reply({ ok: false, error: String(error && error.message ? error.message : error) });
  }
}
process.exit(0);
