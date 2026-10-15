// Compares the estimated wing normals of two builds of @topolab/tda-wasm
// through the public API (`wings`): the module before the 2026-10-15 change
// (the k nearest neighbours by std::nth_element on the distance alone) and
// after it (the k smallest (squared distance, index) pairs, ascending).
//
//   node benchmarks/wing_neighbours/compare.mjs <before/dist> <after/dist> [clouds] [seed]
//
// Clouds (default 3,000, seed 1), one kind in turn: uniform in [-1, 1]^2,
// n points evenly on the unit circle (mirror-equal neighbour distances) and
// points of the integer grid {0..5}^2 (exact ties, repeated points); n from
// 6 to 40 and k from 2 to 12, uniformly. Per kind: clouds whose wings differ
// in any value, clouds where a normal turned (dot product below 0.999999),
// the largest change of a normal component, and the same for the complexes
// of wingComplex (q 0.3, theta pi/3, maxSimplexDim 2).
import { join, resolve } from 'node:path';

const [beforeDir, afterDir] = process.argv.slice(2, 4).map((d) => resolve(d));
const count = Number(process.argv[4] ?? 3000);
const seed = Number(process.argv[5] ?? 1);
if (!beforeDir || !afterDir) throw new Error('usage: compare.mjs <before/dist> <after/dist> [clouds] [seed]');
const before = await import(join(beforeDir, 'index.js'));
const after = await import(join(afterDir, 'index.js'));
await before.load();
await after.load();

function rng(s) {
  let a = s >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
const next = rng(seed);
const int = (lo, hi) => lo + Math.floor(next() * (hi - lo + 1));

const kinds = ['uniform', 'circle', 'grid'];
const stats = Object.fromEntries(kinds.map((k) => [k, { clouds: 0, wingsDiffer: 0, turned: 0, maxDelta: 0, complexDiffers: 0 }]));
const same = (a, b) => a.length === b.length && a.every((x, i) => Object.is(x, b[i]));
for (let c = 0; c < count; c++) {
  const kind = kinds[c % 3];
  const n = int(6, 40);
  const k = int(2, 12);
  const coords = new Float64Array(2 * n);
  for (let i = 0; i < n; i++) {
    if (kind === 'uniform') {
      coords[2 * i] = 2 * next() - 1;
      coords[2 * i + 1] = 2 * next() - 1;
    } else if (kind === 'circle') {
      coords[2 * i] = Math.cos((2 * Math.PI * i) / n);
      coords[2 * i + 1] = Math.sin((2 * Math.PI * i) / n);
    } else {
      coords[2 * i] = int(0, 5);
      coords[2 * i + 1] = int(0, 5);
    }
  }
  const points = { coords, d: 2 };
  const opts = { q: 0.3, theta: Math.PI / 3, normals: k };
  const s = stats[kind];
  s.clouds++;
  const wa = before.wings(points, opts);
  const wb = after.wings(points, opts);
  let differ = false;
  let turned = false;
  for (let i = 0; i < n; i++) {
    const a = wa[i];
    const b = wb[i];
    const fa = [...a.normal, a.curvatureRadius, a.neighborhoodScale, ...a.outline.flat()];
    const fb = [...b.normal, b.curvatureRadius, b.neighborhoodScale, ...b.outline.flat()];
    if (!same(fa, fb) || a.normalSource !== b.normalSource) differ = true;
    const dot = a.normal[0] * b.normal[0] + a.normal[1] * b.normal[1];
    if (dot < 0.999999) turned = true;
    s.maxDelta = Math.max(s.maxDelta, Math.abs(a.normal[0] - b.normal[0]), Math.abs(a.normal[1] - b.normal[1]));
  }
  if (differ) s.wingsDiffer++;
  if (turned) s.turned++;
  const ca = before.wingComplex(points, { ...opts, maxSimplexDim: 2 });
  const cb = after.wingComplex(points, { ...opts, maxSimplexDim: 2 });
  if (!same(ca.vertices, cb.vertices) || !same(ca.offsets, cb.offsets) || !same(ca.filtrations, cb.filtrations)) {
    s.complexDiffers++;
  }
}
console.log(JSON.stringify({ count, seed, before: beforeDir, after: afterDir, stats }, null, 2));
