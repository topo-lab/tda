// Records cases.txt, the oracle of the box filtration (boxFiltration and
// boxFiltrationPersistence) for test/box_oracle.test.mjs and the Rust port's
// rust/tda-core/tests/box_fixtures.rs:
//
//   node test/fixtures/box_rust/record.mjs <path/to/dist> "<what was built>"
//
// Record from a build of the C++ builder
// (archive/cpp:test/native/box_filtration.hpp), never from the build under
// test. Format: ../geometric_rust/common.mjs. `args` is what the C++ entry
// point received (stepSize, growth, maxSteps with 0 for the paper's m,
// maxSimplexDim, boxes as 0/1), or `-` for a call the TypeScript checks
// refuse before the engine.
//
// Cases: the clouds of test/box.test.mjs and seeded uniform clouds in 2D and
// 3D over growth 0..1 (0, 1/3 and 2/3 among them, where the line search
// compares nearly equal products), integer grids (tied breakpoints),
// collinear, duplicate, coincident, one and two points, a cloud far from the
// origin, every simplex-dimension cap, a step cap, boxes on and off, the
// persistence entry point with its options, and the refusals with their
// class and message.
import { writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { affine, dataset, grid, grid3, line2, record, uniform, withDuplicates } from '../geometric_rust/common.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const distDir = resolve(process.argv[2] ?? join(here, '..', '..', '..', 'dist'));
const builtFrom = process.argv[3] ?? '(unspecified)';
const pkg = await import(pathToFileURL(join(distDir, 'index.js')).href);
await pkg.load();

const cases = [];
function box(name, cloud, opts, api = 'boxFiltration', engine = true) {
  const args = engine ? [opts.stepSize, opts.growth, opts.maxSteps ?? 0, opts.maxSimplexDim ?? 3, opts.boxes ? 1 : 0] : null;
  cases.push({ name, api, options: opts, cloud, args });
}

const circ = dataset('noisy_circle_2d', 30);
const sph = dataset('sphere_3d', 24);
box('circle30_half', circ, { stepSize: 0.1, growth: 0.5, maxSimplexDim: 2 });
box('circle30_growth0', circ, { stepSize: 0.1, growth: 0, maxSimplexDim: 2 });
box('circle30_growth1', circ, { stepSize: 0.1, growth: 1, maxSimplexDim: 2 });
box('circle30_growth06_boxes', circ, { stepSize: 0.25, growth: 0.6, maxSimplexDim: 2, boxes: true });
box('sphere24_half', sph, { stepSize: 0.2, growth: 0.5, maxSimplexDim: 2 });
box('sphere24_growth075_boxes', dataset('sphere_3d', 16), { stepSize: 0.3, growth: 0.75, maxSimplexDim: 3, boxes: true });
box('dogbone_cap', dataset('dogbone_2d', 40), { stepSize: 0.05, growth: 0.5, maxSteps: 6, maxSimplexDim: 2 });
box('rings3d', dataset('dense_ring_sparse_ring_3d', 24), { stepSize: 0.15, growth: 0.45, maxSimplexDim: 2 });
const growths = [0.1, 0.25, 1 / 3, 0.4, 0.5, 0.55, 0.6, 2 / 3, 0.7, 0.9, 1];
for (const [i, g] of growths.entries()) {
  box(`uniform2d_${i}`, uniform(100 + i, 9 + i, 2), { stepSize: 0.15, growth: g, maxSimplexDim: 2, boxes: i % 3 === 0 });
  box(`uniform3d_${i}`, uniform(200 + i, 7 + i, 3, 2), { stepSize: 0.3, growth: g, maxSimplexDim: 3, boxes: i % 4 === 0 });
}
for (let s = 0; s < 12; s++) {
  const d = 2 + (s % 2);
  box(`seeded_${s}`, uniform(300 + s, 10 + s, d, 1 + s), { stepSize: 0.2 * (1 + s), growth: (s % 7) / 6, maxSimplexDim: 2 + (s % 3 === 0 ? 1 : 0) });
}
box('grid_half', grid(4, 4), { stepSize: 0.5, growth: 0.5, maxSimplexDim: 2, boxes: true });
box('grid_06', grid(4, 3), { stepSize: 1 / 3, growth: 0.6, maxSimplexDim: 2 });
box('grid_unit_steps', grid(4, 5), { stepSize: 1, growth: 0.5, maxSimplexDim: 2 });
box('grid3d', grid3(3), { stepSize: 0.5, growth: 0.5, maxSimplexDim: 2 });
box('grid3d_growth23', grid3(3), { stepSize: 0.25, growth: 2 / 3, maxSimplexDim: 2, maxSteps: 3, boxes: true });
box('collinear', line2(8), { stepSize: 0.2, growth: 0.5, maxSimplexDim: 2, boxes: true });
box('collinear3d', { coords: line2(7).coords.flatMap((x, i) => (i % 2 ? [x, x] : [x])), d: 3 }, { stepSize: 0.2, growth: 0.7 });
box('duplicates', withDuplicates(uniform(7, 8, 2), 3), { stepSize: 0.2, growth: 0.5, maxSimplexDim: 2 });
box('duplicates3d', withDuplicates(uniform(8, 7, 3), 2), { stepSize: 0.25, growth: 0.6, maxSimplexDim: 3 });
box('all_coincident', { coords: [0.5, 0.5, 0.5, 0.5, 0.5, 0.5], d: 2 }, { stepSize: 1, growth: 0.5 });
box('one_point', { coords: [1, 2, 3], d: 3 }, { stepSize: 1, growth: 0.5, boxes: true });
box('two_points', { coords: [0, 0, 1, 1], d: 2 }, { stepSize: 0.1, growth: 0.6, boxes: true });
box('refused_empty', { coords: [], d: 2 }, { stepSize: 0.1, growth: 0.6, boxes: true }, 'boxFiltration', false);
box('far_translated', affine(uniform(9, 10, 2), 1e-3, 1e6), { stepSize: 1e-4, growth: 0.5, maxSimplexDim: 2 });
box('tiny_scale', affine(uniform(19, 10, 3), 1e-200, 0), { stepSize: 1e-201, growth: 0.5, maxSimplexDim: 2 });
box('huge_scale', affine(uniform(29, 10, 2), 1e150, 0), { stepSize: 2e149, growth: 0.4, maxSimplexDim: 2 });
box('dim0', uniform(10, 10, 2), { stepSize: 0.2, growth: 0.5, maxSimplexDim: 0 });
box('dim1', uniform(11, 10, 3), { stepSize: 0.2, growth: 0.5, maxSimplexDim: 1 });
box('dim4', uniform(13, 9, 3), { stepSize: 0.3, growth: 0.5, maxSimplexDim: 4 });
box('maxsteps1', uniform(12, 10, 2), { stepSize: 0.05, growth: 0.5, maxSteps: 1, maxSimplexDim: 2, boxes: true });
box('maxsteps_above_m', uniform(14, 8, 2), { stepSize: 0.5, growth: 0.5, maxSteps: 1000 });

// The persistence entry point (its builder is the same call).
box('persistence_circle', circ, { stepSize: 0.1, growth: 0.5, maxSimplexDim: 2 }, 'boxFiltrationPersistence');
box('persistence_sphere_complex', dataset('sphere_3d', 14), { stepSize: 0.2, growth: 0.5, maxSimplexDim: 2, complex: true, boxes: true },
  'boxFiltrationPersistence');
box('persistence_grid_z3', grid(4, 4), { stepSize: 0.5, growth: 0.5, maxSimplexDim: 2, coeff: 3, minPersistence: 0.25 },
  'boxFiltrationPersistence');

// Refusals: the engine's own, then the TypeScript checks before it.
box('step_too_small', { coords: [0, 0, 1e300, 0], d: 2 }, { stepSize: 1e-300, growth: 0.5 });
box('step_too_small_persistence', { coords: [0, 0, 1e300, 0], d: 2 }, { stepSize: 1e-300, growth: 0.5 }, 'boxFiltrationPersistence');
// m past the int range (it wrapped to -2^31 until 2026-10-15), unless capped;
// boxes past 2^28 - 1 doubles (the size wrapped).
const pair = { coords: [0, 0, 1, 0], d: 2 };
box('steps_past_int', pair, { stepSize: 1e-10, growth: 0.5, boxes: true });
box('steps_past_int_capped', pair, { stepSize: 1e-10, growth: 0.5, maxSteps: 3, boxes: true });
box('steps_int_max_capped', pair, { stepSize: 1 / 2147483646.5, growth: 0.5, maxSteps: 2, boxes: true });
box('boxes_past_limit', pair, { stepSize: 4.7e-10, growth: 0.5 });
box('boxes_past_limit_persistence', pair, { stepSize: 2.5e-8, growth: 0.5 }, 'boxFiltrationPersistence');
box('refused_step_zero', uniform(1, 4, 2), { stepSize: 0, growth: 0.5 }, 'boxFiltration', false);
box('refused_growth', uniform(1, 4, 2), { stepSize: 0.1, growth: 1.5 }, 'boxFiltration', false);
box('refused_dimension', uniform(1, 4, 4), { stepSize: 0.1, growth: 0.5 }, 'boxFiltration', false);
box('refused_max_steps', uniform(1, 4, 2), { stepSize: 0.1, growth: 0.5, maxSteps: 0 }, 'boxFiltration', false);
box('refused_max_dim', uniform(1, 4, 2), { stepSize: 0.1, growth: 0.5, maxSimplexDim: -1 }, 'boxFiltration', false);

const text = record(pkg, cases, [
  'Recorded by test/fixtures/box_rust/record.mjs from the C++ box filtration; see that file.',
  `build: ${builtFrom}`,
]);
writeFileSync(join(here, 'cases.txt'), text);
console.error(`cases.txt: ${cases.length} cases`);
