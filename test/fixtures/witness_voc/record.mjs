// Records oracle.json for test/witness_voc.test.mjs from a built dist/.
//
//   node test/fixtures/witness_voc/record.mjs <path/to/dist> "<what was built>"
//
// The oracle describes the engine BEFORE the witness / volume-optimal-cycle
// rewrite, so run this against a build of the unmodified tree (the
// 2026-10-05 recording used a build of feat/engine-routing at 3580c3c8),
// never against the build under test. The recorder checks the recording
// build against itself first (plain array vs Float64Array witness input, the
// two volume-optimal-cycle methods against each other) and writes nothing if
// they disagree.
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { GENERATOR_VERSION, witnessCases, witnessErrorCases, vocCases, vocErrorCases } from './inputs.mjs';
import {
  complexDigest, simplicesToFlat, setDigest, fullComplex, errorMessage, vocSummary, vocRecord, hexBits,
} from './digest.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const distDir = resolve(process.argv[2] ?? join(here, '..', '..', '..', 'dist'));
const builtFrom = process.argv[3] ?? '(unspecified)';
const { GudhiPersistentCohomology } = await import(join(distDir, 'persistent_cohomology.js'));
const g = new GudhiPersistentCohomology();
await g.initialize();
const module = g.module;

const oracle = {
  recordedWith: { build: builtFrom, generator: GENERATOR_VERSION, date: new Date().toISOString() },
  witness: {},
  witnessErrors: {},
  voc: {},
  vocErrors: {},
};

// ---- witness ---------------------------------------------------------------
for (const c of witnessCases()) {
  const t0 = performance.now();
  const r = g.computeEuclideanWitnessComplex(...c.args);
  const ms = performance.now() - t0;
  const flat = simplicesToFlat(r.simplices);
  const entry = {
    count: r.simplices.length,
    ordered: complexDigest(flat),
    set: setDigest(flat),
    vertices: r.vertices,
    dimension: r.dimension,
    dimensionCounts: r.dimensionCounts,
    recordMs: Math.round(ms * 10) / 10,
  };
  if (c.full) entry.full = fullComplex(flat);
  if (c.typed) {
    const typed = g.computeEuclideanWitnessComplex(Float64Array.from(c.args[0]), ...c.args.slice(1));
    assert.equal(complexDigest(simplicesToFlat(typed.simplices)), entry.ordered, `${c.name}: Float64Array input`);
  }
  oracle.witness[c.name] = entry;
  console.log(`witness ${c.name}: ${entry.count} simplices, ${entry.recordMs} ms`);
}
for (const c of witnessErrorCases()) {
  const message = errorMessage(module, () => g.computeEuclideanWitnessComplex(...c.args));
  assert.ok(message, `${c.name}: expected a refusal`);
  oracle.witnessErrors[c.name] = message;
}

// ---- volume-optimal cycles ---------------------------------------------------
function inputOf(c) {
  if (c.simplices) return { simplices: c.simplices, inputDigest: complexDigest(simplicesToFlat(c.simplices)) };
  const flat = g.computeWeightedAlphaComplexFlat(c.alpha).flat;
  const simplices = [];
  for (let i = 0; i + 1 < flat.offsets.length; i++) {
    simplices.push({ vertices: Array.from(flat.vertices.subarray(flat.offsets[i], flat.offsets[i + 1])), filtration: flat.filtrations[i] });
  }
  return { simplices, inputDigest: complexDigest(flat) };
}

for (const c of vocCases()) {
  const { simplices, inputDigest } = inputOf(c);
  const t0 = performance.now();
  const all = g.computeVolumeOptimalCyclesMergeTree(simplices, c.ambientDim);
  const ms = performance.now() - t0;
  const entry = {
    inputDigest,
    inputCount: simplices.length,
    all: vocSummary(all, { full: !c.large && all.length <= 40 }),
    recordMs: Math.round(ms * 10) / 10,
    single: [],
  };
  // Single-pair queries: the most persistent pair (first in result order on
  // ties), the same pair moved inside and outside the 1e-9 tolerance, the
  // listed pairs and an absent pair.
  const queries = [];
  let best = null;
  for (const r of all) if (r.found && (!best || r.death - r.birth > best.death - best.birth)) best = r;
  if (best) {
    queries.push([best.birth, best.death], [best.birth + 5e-10, best.death - 5e-10], [best.birth + 2e-9, best.death]);
  }
  for (const p of c.pairs ?? []) queries.push(p);
  if (!c.large) queries.push([1e9, 2e9]);
  for (const [birth, death] of queries) {
    const one = g.computeVolumeOptimalCycle(simplices, c.ambientDim, birth, death);
    // Self-consistency of the recording build: a found single pair is one of the results.
    if (one.found) {
      assert.ok(all.some((r) => JSON.stringify(vocRecord(r)) === JSON.stringify(vocRecord(one))), `${c.name}: single pair among all`);
    }
    entry.single.push({ query: hexBits([birth, death]), result: vocRecord(one) });
  }
  oracle.voc[c.name] = entry;
  console.log(`voc ${c.name}: ${simplices.length} simplices, ${all.length} cycles, ${entry.recordMs} ms`);
}
for (const c of vocErrorCases()) {
  const [birth, death] = c.single ?? [0, 1];
  oracle.vocErrors[c.name] = {
    all: c.single ? null : errorMessage(module, () => g.computeVolumeOptimalCyclesMergeTree(c.simplices, c.ambientDim)),
    single: errorMessage(module, () => g.computeVolumeOptimalCycle(c.simplices, c.ambientDim, birth, death)),
  };
}

const out = join(here, 'oracle.json');
writeFileSync(out, JSON.stringify(oracle, null, 1) + '\n');
console.log(`wrote ${out}`);
g.dispose();
