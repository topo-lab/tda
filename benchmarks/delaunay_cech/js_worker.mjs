// Persistent Node worker of benchmarks/delaunay_cech/run_bench.py.
//
//   node --expose-gc js_worker.mjs <new dist> <base dist>
//
// Both are dist/ directories of the 0.3 API (index.js, tda.wasm).
// One JSON request per stdin line, one JSON reply per stdout line:
//   {"cmd":"load","name":"torus3d_200","file":"data/torus3d_200.bin"}
//   {"cmd":"run","impl":"new.cechPersistence","data":"torus3d_200","r":0.35}
// "run" collects garbage, then times the library call alone (the function and
// the result it returns), and replies with the wall and CPU time and the
// diagram as flat [dimension, birth, death] triples or the complex's simplex
// count, for the agreement check, which the driver makes outside the timer.
import { readFileSync } from 'node:fs';
import { createInterface } from 'node:readline';
import { performance } from 'node:perf_hooks';
import { join, resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const [newDist, baseDist] = process.argv.slice(2).map((p) => resolve(p));
const engines = {};
for (const [key, dist] of [['new', newDist], ['base', baseDist]]) {
  const t = await import(pathToFileURL(join(dist, 'index.js')).href);
  await t.load();
  engines[key] = t;
}
const data = {};

const MAX_SIMPLEX_DIM = 3;
const FIELD = 2;
const CALLS = {
  // For points in dimension 3, the Delaunay–Čech complex and its diagram.
  cechPersistence: (t, x, r) => t.cechPersistence(x, { maxRadius: r, maxSimplexDim: MAX_SIMPLEX_DIM, coeff: FIELD }),
  // The full Čech complex.
  cechComplex: (t, x, r) => t.cechComplex(x, { maxRadius: r, maxSimplexDim: MAX_SIMPLEX_DIM }),
};
/** A diagram as `[dimension, birth, death] * m`. */
const triplets = (D) => D.pairs.flatMap((p, k) => {
  const o = [];
  for (let i = 0; i < p.length; i += 2) o.push(k, p[i], p[i + 1]);
  return o;
});
const summarize = (method, result) =>
  method === 'cechPersistence' ? { pairs: triplets(result) } : { simplices: result.filtrations.length };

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
      data[req.name] = { coords: new Float64Array(buf.buffer, buf.byteOffset, buf.byteLength / 8).slice(), d: 3 };
      reply({ ok: true });
    } else if (req.cmd === 'run') {
      const [engine, method] = req.impl.split('.');
      const t = engines[engine];
      const x = data[req.data];
      global.gc();
      const cpu0 = process.cpuUsage();
      const t0 = performance.now();
      const result = CALLS[method](t, x, req.r);
      const t1 = performance.now();
      const cpu = process.cpuUsage(cpu0);
      reply({ ok: true, ms: t1 - t0, cpu_ms: (cpu.user + cpu.system) / 1000, ...(req.summary ? summarize(method, result) : {}) });
    } else if (req.cmd === 'fullCechDiagram') {
      // Oracle, untimed: the full Čech complex and its two-call diagram on
      // the build under test (persistence() takes the arrays and needs them
      // monotone: these tori in general position are, see WASM_HONESTY.md).
      const t = engines.new;
      const complex = CALLS.cechComplex(t, data[req.data], req.r);
      reply({ ok: true, pairs: triplets(t.persistence(complex, { coeff: FIELD })) });
    } else if (req.cmd === 'quit') {
      reply({ ok: true });
      break;
    }
  } catch (error) {
    reply({ ok: false, error: String(error && error.message ? error.message : error) });
  }
}
process.exit(0);
