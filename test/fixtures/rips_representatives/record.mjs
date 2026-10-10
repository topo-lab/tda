// Records oracle.json for test/rips_representatives.test.mjs from a built dist/.
//
//   node test/fixtures/rips_representatives/record.mjs <path/to/dist> "<what was built>"
//
// The oracle describes the representative methods BEFORE they moved to the
// Rust core: run it against a build whose
// computeRipsPersistenceRipserWithRepresentatives(+FromDistanceMatrix) still
// run the vendored Ripser (the 2026-10-05 recording used a build of
// feat/engine-routing at 3580c3c8), never against the build under test.
//
// For every case of inputs.mjs it records the diagram (every pair, exact
// doubles, sorted) and the result of checking every representative cycle
// that build returned against the input (check.mjs): Z1/Z2 on every cycle,
// Z3/Z4 by linear algebra on every bar up to LA_LIMIT generators.
// It also checks that build's own claim that the pairs equal
// computeRipsPersistence's, and records a case's error message when the old
// method refused the input.
import { writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { GENERATOR_VERSION, LA_LIMIT, cases } from './inputs.mjs';
import { Filtration, checkCycle, cycleBarsLinearAlgebra, cycleH0 } from './check.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const distDir = resolve(process.argv[2] ?? join(here, '..', '..', '..', 'dist'));
const builtFrom = process.argv[3] ?? '(unspecified)';
const out = process.argv[4] ?? join(here, 'oracle.json');
const { GudhiPersistentCohomology } = await import(join(distDir, 'persistent_cohomology.js'));
const g = new GudhiPersistentCohomology();
await g.initialize();

const t0 = Date.now();
const log = (...a) => console.error(`[${((Date.now() - t0) / 1000).toFixed(1)}s]`, ...a);

const triple = (p) => [p.dimension, p.birth, p.death === Infinity ? null : p.death];
const sortTriples = (list) =>
  list.slice().sort((a, b) => a[0] - b[0] || a[1] - b[1] || (a[2] ?? Infinity) - (b[2] ?? Infinity));
const same = (a, b) =>
  a.length === b.length && a.every((t, i) => t[0] === b[i][0] && Object.is(t[1], b[i][1]) && Object.is(t[2], b[i][2]));

const oracle = {
  recordedWith: builtFrom,
  generatorVersion: GENERATOR_VERSION,
  recordedAt: new Date().toISOString(),
  laLimit: LA_LIMIT,
  cases: {}
};

let totalReps = 0;
let totalProblems = 0;
for (const c of cases()) {
  const dims = Array.from({ length: c.maxDim + 1 }, (_x, i) => i);
  const entry = {};
  let result;
  try {
    result = c.input.matrix
      ? g.computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix(c.input.matrix, c.input.n, c.maxDim, c.threshold, c.modulus, dims)
      : g.computeRipsPersistenceRipserWithRepresentatives(c.input.points, c.input.dim, c.maxDim, c.threshold, c.modulus, dims);
  } catch (error) {
    entry.error = String(error.message ?? error);
    oracle.cases[c.id] = entry;
    log(c.id, 'refused:', entry.error);
    continue;
  }
  const diagram = sortTriples(result.pairs.map(triple));
  entry.diagram = diagram;
  // The old build's claim: its pairs are computeRipsPersistence's.
  const rust = c.input.matrix
    ? g.computeRipsPersistenceFromDistanceMatrix(c.input.matrix, c.input.n, c.maxDim, c.threshold, c.modulus)
    : g.computeRipsPersistence(c.input.points, c.input.dim, c.maxDim, c.threshold, c.modulus);
  entry.sameAsComputeRipsPersistence = same(diagram, sortTriples(rust.pairs.map(triple)));

  const F = new Filtration(c.input, { threshold: c.threshold });
  const problems = [];
  const byDim = {};
  for (const rep of result.representatives) {
    byDim[rep.dimension] = (byDim[rep.dimension] ?? 0) + 1;
    problems.push(...checkCycle(F, rep, c.modulus));
  }
  // Every finite pair gets exactly one representative.
  const finite = {};
  for (const [d, , x] of diagram) if (x !== null) finite[d] = (finite[d] ?? 0) + 1;
  for (const d of new Set([...Object.keys(finite), ...Object.keys(byDim)])) {
    if ((finite[d] ?? 0) !== (byDim[d] ?? 0)) problems.push(`H${d}: ${finite[d] ?? 0} finite pairs, ${byDim[d] ?? 0} representatives`);
  }
  const h0 = result.representatives.filter((r) => r.dimension === 0);
  problems.push(...cycleH0(F, h0, c.modulus));
  let laBars = 0;
  let laSkipped = 0;
  {
    const groups = new Map();
    for (const rep of result.representatives) {
      if (rep.dimension === 0) continue;
      const key = `${rep.dimension}:${rep.birth}:${rep.death}`;
      if (!groups.has(key)) groups.set(key, []);
      groups.get(key).push(rep);
    }
    for (const group of groups.values()) {
      const r = cycleBarsLinearAlgebra(F, group, c.modulus, LA_LIMIT);
      if (r === null) {
        laSkipped += group.length;
        continue;
      }
      laBars += group.length;
      problems.push(...r.problems);
    }
  }
  entry.representatives = { byDim, checked: result.representatives.length, laBars, laSkipped, problems };
  totalReps += result.representatives.length;
  totalProblems += problems.length;
  oracle.cases[c.id] = entry;
  log(c.id, `${diagram.length} pairs, ${result.representatives.length} cycles, LA ${laBars} (skipped ${laSkipped}), problems ${problems.length}`,
    entry.sameAsComputeRipsPersistence ? '' : 'DIAGRAM DIFFERS FROM computeRipsPersistence');
  if (problems.length) log('  ', problems.slice(0, 5).join('\n   '));
}
oracle.summary = { cases: Object.keys(oracle.cases).length, representatives: totalReps, problems: totalProblems };
writeFileSync(out, JSON.stringify(oracle, null, 1) + '\n');
log(`wrote ${out}: ${JSON.stringify(oracle.summary)}`);
g.dispose();
