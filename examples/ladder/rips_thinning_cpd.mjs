#!/usr/bin/env node
/**
 * Worked example: the connected persistence diagram of a Rips thinning
 * ladder, end to end, written as a `topolab.cpd.v2` record.
 *
 * The thinning model of [26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023) §5.2 with Vietoris–Rips complexes:
 * the upper row of CL(n) is the Rips filtration of a point cloud P, the lower
 * row the Rips filtration of a thinned cloud P' ⊆ P, both at the same n
 * edge lengths; Rips(P', ℓ) is the full subcomplex of Rips(P, ℓ) on P', so
 * the rows nest and every square commutes. The diagram is computed, not drawn by
 * hand: n(n+1)/2 zigzag persistence computations give the ξss-compressed
 * multiplicities of every interval, Möbius inversion gives δ, and δ̃ is
 * written out with exclusive deaths (Definition 4.7).
 *
 * Data: test/fixtures/datasets/dogbone_2d.json (66 points, mulberry32 seed 13:
 * two lobes of radius 0.55 joined by a thin neck), thinned by keeping every
 * other point in stored order. The same cloud at n = 4 edge lengths is also
 * decomposed exactly over CL(4).
 *
 *   npm run build && node examples/ladder/rips_thinning_cpd.mjs
 *     [--n 8] [--max-edge-length 1.3] [--dim 1] [--coeff 2]
 *     [--out examples/ladder/cpd_dogbone_thinning.json]
 */
import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, relative } from 'node:path';
import { fileURLToPath } from 'node:url';
import { performance } from 'node:perf_hooks';
import {
  load,
  ripsThinningModel,
  intervalApproximation,
  connectedPersistenceDiagram,
  decomposeCL4,
} from '@topolab/tda/ladder';

const here = dirname(fileURLToPath(import.meta.url));
const root = join(here, '../..');
const arg = (name, fallback) => {
  const i = process.argv.indexOf(`--${name}`);
  return i >= 0 ? process.argv[i + 1] : fallback;
};
const n = Number(arg('n', 8));
const maxEdgeLength = Number(arg('max-edge-length', 1.3));
const dim = Number(arg('dim', 1));
const coeff = Number(arg('coeff', 2));
const out = arg('out', join(here, 'cpd_dogbone_thinning.json'));

const dataset = 'dogbone_2d';
const data = JSON.parse(readFileSync(join(root, 'test/fixtures/datasets', `${dataset}.json`), 'utf8'));
const points = { coords: Float64Array.from(data.points), d: data.dimension };
const count = points.coords.length / points.d;
const keep = Array.from({ length: count }, (_, i) => i % 2 === 0);
const edgeLengths = Array.from({ length: n }, (_, i) => +((maxEdgeLength * (i + 1)) / n).toFixed(6));

await load();

let t0 = performance.now();
const ladder = ripsThinningModel(points, { keep, edgeLengths, maxSimplexDim: dim + 1 });
const buildMs = performance.now() - t0;
t0 = performance.now();
const approx = intervalApproximation(ladder, { dim, coeff });
const approxMs = performance.now() - t0;

const kept = keep.filter(Boolean).length;
const record = connectedPersistenceDiagram(approx, {
  title: `Connected persistence diagram of a Rips thinning model on CL(${n}): the ${dataset} cloud and every other point of it, H_${dim}`,
  provenance:
    `Computed, not drawn: @topolab/tda/ladder on test/fixtures/datasets/${dataset}.json (${count} points) ` +
    `and the ${kept} points of even index, Vietoris–Rips complexes up to dimension ${dim + 1} at the edge lengths ` +
    `${edgeLengths.join(', ')} (a simplex enters at the first edge length not below its diameter), H_${dim} over GF(${coeff}).`,
  rows: {
    1: `the lower row — the thinned cloud (every other point, ${kept} of ${count})`,
    2: `the upper row — the full ${dataset} cloud (${count} points)`,
  },
  generator: `examples/ladder/rips_thinning_cpd.mjs (${relative(root, out)})`,
});
writeFileSync(out, `${JSON.stringify(record, null, 2)}\n`);

const show = (p) => `(${p.birth}, ${p.death})×${p.multiplicity}`;
console.log(`${dataset}: ${count} points, ${kept} kept; ${ladder.lower.length} simplices; CL(${n}), H_${dim} over GF(${coeff})`);
console.log(`  build ${buildMs.toFixed(1)} ms, approximation ${approxMs.toFixed(1)} ms (${(n * (n + 1)) / 2} zigzags)`);
console.log(`  upper row  T2: ${record.upper.map(show).join(' ') || '—'}`);
console.log(`  lower row  T1: ${record.lower.map(show).join(' ') || '—'}`);
console.log(`  line segments T2/1: ${record.lineSegments.map((c) => `${show({ ...c.upper, multiplicity: c.multiplicity })} — (${c.lower.birth}, ${c.lower.death})`).join('  ') || '—'}`);
console.log(`  negative δ (Proposition 6.2): ${approx.hasNegative}`);
console.log(`  wrote ${relative(process.cwd(), out)}`);

// The same cloud on CL(4): the exact decomposition.
const lengths4 = [0.25, 0.5, 0.75, 1.0].map((x) => +(x * maxEdgeLength).toFixed(6));
const ladder4 = ripsThinningModel(points, { keep, edgeLengths: lengths4, maxSimplexDim: dim + 1 });
t0 = performance.now();
const dec = decomposeCL4(ladder4, { dim, coeff });
const decMs = performance.now() - t0;
console.log(`CL(4) at edge lengths ${lengths4.join(', ')}: ${ladder4.lower.length} simplices, decomposition ${decMs.toFixed(1)} ms (76 zigzags)`);
for (const s of dec.summands) console.log(`  ${s.name}  ×${s.multiplicity}`);
console.log(`  interval-decomposable: ${dec.isIntervalDecomposable}`);
