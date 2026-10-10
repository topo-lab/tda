// Inputs of the size-sweep oracle (record.mjs, test/sweep_sizes.test.mjs):
// the builders the size sweep found slower than Python on small inputs
// (benchmarks/python_comparison/SWEEP.md), at the sweep's small sizes and on
// the degenerate inputs their code paths branch on.
//
// Deterministic: mulberry32 with fixed seeds, never Math.random; the torus
// coordinates and the Čech radii, which use V8's Math.sin, Math.cos, Math.log
// and `**`, come from frozen.json (freeze.mjs; see ../frozen_math/f64.mjs). Every case is
// { name, family, points, args }; `points` is a plain array, flat by
// `dimension` coordinates per point ([x, y, z, weight] per point for alpha).

import { frozenStore } from '../frozen_math/f64.mjs';

export const GENERATOR_VERSION = 1;

/** The values computed with V8's Math, frozen by freeze.mjs (exported for it). */
export const frozen = frozenStore(new URL('./frozen.json', import.meta.url), GENERATOR_VERSION);

function mulberry32(seed) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function gauss(r) {
  const u = 1 - r();
  const v = r();
  return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
}

/** The benchmark's torus (R = 1, r = 0.4, noise 0.02), flat [x, y, z] * n. */
function torus(seed, n) {
  return frozen.array(`torus ${seed} ${n}`, () => torusLive(seed, n));
}

function torusLive(seed, n) {
  const r = mulberry32(seed);
  const out = [];
  for (let i = 0; i < n; i++) {
    const u = r() * 2 * Math.PI;
    const v = r() * 2 * Math.PI;
    out.push((1 + 0.4 * Math.cos(v)) * Math.cos(u) + 0.02 * gauss(r),
      (1 + 0.4 * Math.cos(v)) * Math.sin(u) + 0.02 * gauss(r),
      0.4 * Math.sin(v) + 0.02 * gauss(r));
  }
  return out;
}

function cube(seed, n, dim = 3) {
  const r = mulberry32(seed);
  return Array.from({ length: n * dim }, () => r());
}

/** [x, y, z, w] per point from flat [x, y, z] (weights 0, or random in [0, wmax)). */
function weighted(xyz, seed = 0, wmax = 0) {
  const r = mulberry32(seed);
  const out = [];
  for (let i = 0; i < xyz.length; i += 3) out.push(xyz[i], xyz[i + 1], xyz[i + 2], wmax > 0 ? r() * wmax : 0);
  return out;
}

const grid3 = (k) => {
  const out = [];
  for (let x = 0; x < k; x++) for (let y = 0; y < k; y++) for (let z = 0; z < k; z++) out.push(x, y, z);
  return out;
};

/** The sweep's Čech radius rule: power law through (200, 0.35) and (2000, 0.15). */
const cechRadius = (n) => frozen.number(`cechRadius ${n}`, () => 0.35 * (n / 200) ** (Math.log(0.15 / 0.35) / Math.log(10)));

export function alphaCases() {
  const cases = [];
  let seed = 1;
  for (const n of [4, 5, 6, 8, 10, 12, 20, 30, 50, 100, 300]) {
    cases.push({ name: `cube ${n}`, points: weighted(cube(seed++, n)) });
  }
  for (const n of [10, 30, 100]) cases.push({ name: `weighted cube ${n}`, points: weighted(cube(seed++, n), seed++, 0.01) });
  cases.push({ name: 'coplanar 12', points: weighted(cube(seed++, 12).map((v, i) => (i % 3 === 2 ? 0.5 : v))) });
  cases.push({ name: 'collinear 7', points: weighted([0, 0, 0, 1, 1, 1, 2, 2, 2, 0.5, 0.5, 0.5, 3, 3, 3, 1.5, 1.5, 1.5, 0.25, 0.25, 0.25]) });
  cases.push({ name: 'repeated points', points: weighted([...cube(seed, 8), ...cube(seed, 8).slice(0, 9)]) });
  seed++;
  cases.push({ name: 'cospherical grid 3^3', points: weighted(grid3(3)) });
  cases.push({ name: 'one point', points: [0.5, 0.5, 0.5, 0] });
  return cases;
}

export function delaunayCechCases() {
  const cases = [];
  let seed = 100;
  for (const n of [4, 5, 10, 20, 30, 50, 100, 200]) {
    cases.push({ name: `torus ${n}`, dimension: 3, points: torus(seed++, n), maxRadius: cechRadius(n) });
  }
  cases.push({ name: 'torus 50, no cutoff', dimension: 3, points: torus(seed++, 50), maxRadius: Infinity });
  cases.push({ name: 'torus 50, dim cap 1', dimension: 3, points: torus(seed++, 50), maxRadius: 0.6, maxSimplexDim: 1 });
  cases.push({ name: 'plane 2D 30', dimension: 2, points: cube(seed++, 30, 2), maxRadius: 0.3 });
  cases.push({ name: 'line 1D 12', dimension: 1, points: cube(seed++, 12, 1), maxRadius: 0.2 });
  cases.push({ name: 'coplanar in 3D 15', dimension: 3, points: cube(seed++, 15).map((v, i) => (i % 3 === 2 ? 0.25 : v)), maxRadius: 0.4 });
  cases.push({ name: 'repeated points 3D', dimension: 3, points: [...torus(seed, 9), ...torus(seed, 9).slice(0, 6)], maxRadius: 1 });
  seed++;
  cases.push({ name: 'cospherical grid 3^3', dimension: 3, points: grid3(3), maxRadius: 2 });
  return cases;
}
