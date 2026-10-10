#!/usr/bin/env node
/**
 * @topolab/tda-wasm/ladder (wasm in Node) over the same line protocol as
 * cz_worker.py.
 *
 *   {"op": "decomp", "case": NAME, "dim": q, "prime": p}   decomposeCL4 (n ≤ 4),
 *                                                         { dim: q, coeff: p }
 *   {"op": "ping"}
 *
 * Each case is read and flattened to typed arrays once, outside the timer;
 * the timer covers only the engine call. Results are converted to JSON after
 * the timer stops.
 *
 *   node benchmarks/ladder_decomposition/ours_worker.mjs <dataDir>
 */
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { createInterface } from 'node:readline';
import { performance } from 'node:perf_hooks';
import { load, decomposeCL4, flattenLadderFiltration } from '@topolab/tda-wasm/ladder';

const data = process.argv[2];
await load();
const cache = new Map();
const buildMs = new Map();
// The case as typed arrays, built once per case (timed separately as
// `build_ms`, never inside `ms`).
const filtration = (name) => {
  if (!cache.has(name)) {
    const c = JSON.parse(readFileSync(join(data, `${name}.json`), 'utf8'));
    const t0 = performance.now();
    cache.set(name, flattenLadderFiltration({ n: c.n, simplices: c.simplices, lower: c.lower, upper: c.upper }));
    buildMs.set(name, performance.now() - t0);
  }
  return cache.get(name);
};

function decomp(name, dim, prime) {
  const f = filtration(name);
  const c0 = process.cpuUsage();
  const t0 = performance.now();
  const d = decomposeCL4(f, { dim, coeff: prime });
  const ms = performance.now() - t0;
  const c = process.cpuUsage(c0);
  const mult = {};
  const cl4 = {};
  for (const s of d.summands) {
    mult[s.name] = s.multiplicity;
    cl4[s.cl4Name] = s.multiplicity;
  }
  return { ms, cpu_ms: (c.user + c.system) / 1000, build_ms: buildMs.get(name), n: d.n, prime, mult, cl4 };
}

const rl = createInterface({ input: process.stdin });
for await (const line of rl) {
  if (!line.trim()) continue;
  const req = JSON.parse(line);
  let out;
  try {
    if (req.op === 'ping') out = { pid: process.pid };
    else if (req.op === 'decomp') out = decomp(req.case, req.dim ?? 1, req.prime ?? 2);
    else throw new Error(`unknown op ${req.op}`);
    out.ok = true;
  } catch (e) {
    out = { ok: false, error: String(e?.message ?? e) };
  }
  process.stdout.write(`${JSON.stringify(out)}\n`);
}
