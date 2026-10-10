#!/usr/bin/env node
/**
 * Writes the ladder filtrations both engines are compared on, one JSON file
 * per case, so that tda-wasm/ladder and commutazzio read byte-identical
 * inputs: `{ name, family, n, simplices, lower, upper }`, simplices listed
 * faces first, entry columns 1..n with 0 for "never".
 *
 * Families:
 *   example    arXiv:2310.03649 Example 4.10, X_a and X_b (CL(4))
 *   dogbone    examples/ladder/rips_thinning_cpd.mjs: dogbone_2d and every
 *              other point, Rips at 8 radii (and at the 4 radii of its CL(4) run)
 *   random     random 2-complexes with random monotone entry columns,
 *              n = 2…8, seeded (LCG)
 *   realized   filtrations whose H_1 is one CL(4) indecomposable: the 55
 *              interval modules, the record's 21 bricks (cl4_courses.json,
 *              bricks over GF(p ≥ 5) only) and the engine's 21 universal
 *              bricks (ladder/tda-ladder/src/cl4_universal.rs, bricks over
 *              every field)
 *   rips       Rips thinning ladders of seeded noisy circles (60, 120, 200
 *              points) at n = 4 and 8
 *
 *   node benchmarks/ladder_commutazzio/cases.mjs [outDir]
 */
import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { initLadder, ripsThinningLadder, cl4Catalogue } from '../../dist/ladder.js';
import { exampleXa, exampleXb, realizeModule, recordArrows, lcg } from '../../test/fixtures/ladder_filtrations.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const root = join(here, '../..');
const outDir = process.argv[2] ?? join(here, 'data');
mkdirSync(outDir, { recursive: true });
await initLadder();

const cases = [];
const add = (name, family, f) => {
  const simplices = f.simplices ?? [];
  if (!f.simplices) {
    for (let i = 0; i + 1 < f.offsets.length; i++) simplices.push(Array.from(f.vertices.subarray(f.offsets[i], f.offsets[i + 1])));
  }
  // faces first: by dimension, then input order
  const order = simplices.map((_, i) => i).sort((a, b) => simplices[a].length - simplices[b].length || a - b);
  cases.push({
    name,
    family,
    n: f.n,
    simplices: order.map((i) => [...simplices[i]].sort((x, y) => x - y)),
    lower: order.map((i) => f.lower[i]),
    upper: order.map((i) => f.upper[i]),
  });
};

// Example 4.10
add('example_4_10_Xa', 'example', exampleXa());
add('example_4_10_Xb', 'example', exampleXb());

// The dogbone worked example (examples/ladder/rips_thinning_cpd.mjs)
const dog = JSON.parse(readFileSync(join(root, 'test/fixtures/datasets/dogbone_2d.json'), 'utf8'));
const dogPts = [];
for (let i = 0; i < dog.points.length; i += dog.dimension) dogPts.push(dog.points.slice(i, i + dog.dimension));
const dogKeep = dogPts.map((_, i) => i % 2 === 0);
const rmax = 1.3;
add('dogbone_thinning_n8', 'dogbone', ripsThinningLadder(dogPts, { keep: dogKeep, thresholds: Array.from({ length: 8 }, (_, i) => +((rmax * (i + 1)) / 8).toFixed(6)), maxDim: 2 }));
add('dogbone_thinning_n4', 'dogbone', ripsThinningLadder(dogPts, { keep: dogKeep, thresholds: [0.25, 0.5, 0.75, 1].map((x) => +(x * rmax).toFixed(6)), maxDim: 2 }));

// Random ladders: a random 2-complex on v vertices (edges with probability
// pe, triangles over present edges with probability pt), random upper entry
// columns, lower entries ≥ upper or never, made monotone over faces.
function randomLadder(seed, n, v, pe, pt) {
  const r = lcg(seed);
  const simplices = [];
  const key = (s) => s.join(',');
  const present = new Set();
  for (let a = 0; a < v; a++) {
    simplices.push([a]);
    present.add(key([a]));
  }
  for (let a = 0; a < v; a++)
    for (let b = a + 1; b < v; b++)
      if (r() < pe) {
        simplices.push([a, b]);
        present.add(key([a, b]));
      }
  for (let a = 0; a < v; a++)
    for (let b = a + 1; b < v; b++)
      for (let c = b + 1; c < v; c++)
        if (present.has(key([a, b])) && present.has(key([a, c])) && present.has(key([b, c])) && r() < pt) {
          simplices.push([a, b, c]);
          present.add(key([a, b, c]));
        }
  const index = new Map(simplices.map((s, i) => [key(s), i]));
  const upper = new Array(simplices.length).fill(0);
  const lower = new Array(simplices.length).fill(0);
  simplices.forEach((s, i) => {
    let u = 1 + Math.floor(r() * n);
    let l = r() < 0.2 ? 0 : u + Math.floor(r() * (n - u + 1));
    if (s.length > 1) {
      for (let k = 0; k < s.length; k++) {
        const fi = index.get(key(s.filter((_, j) => j !== k)));
        u = Math.max(u, upper[fi]);
        if (lower[fi] === 0) l = 0;
        else if (l !== 0) l = Math.max(l, lower[fi]);
      }
    }
    if (l !== 0 && l < u) l = u;
    upper[i] = u;
    lower[i] = l;
  });
  return { n, simplices, lower, upper };
}
for (let n = 2; n <= 8; n++) {
  for (let k = 0; k < 4; k++) add(`random_n${n}_${k}`, 'random', randomLadder(1000 * n + k + 1, n, 9, 0.5, 0.35));
}

// Realized CL(4) indecomposables.
const record = JSON.parse(readFileSync(join(root, 'ladder/fixtures/cl4_courses.json'), 'utf8'));
const { indecomposables } = cl4Catalogue();
indecomposables.slice(0, 55).forEach((x, k) => {
  // the interval module: a 1-dimensional space on the interval, identities inside
  const iv = x.interval;
  const dims = x.dimensionVector;
  const arrows = [];
  const inI = (c, r) => {
    const span = r === 1 ? iv.lower : iv.upper;
    return span !== null && span[0] <= c && c <= span[1];
  };
  for (let r = 1; r <= 2; r++)
    for (let c = 1; c < 4; c++)
      arrows.push({ from: [c, r], to: [c + 1, r], rows: dims[(r - 1) * 4 + c], cols: dims[(r - 1) * 4 + c - 1], d: inI(c, r) && inI(c + 1, r) ? [1] : new Array(dims[(r - 1) * 4 + c] * dims[(r - 1) * 4 + c - 1]).fill(0) });
  for (let c = 1; c <= 4; c++)
    arrows.push({ from: [c, 1], to: [c, 2], rows: dims[4 + c - 1], cols: dims[c - 1], d: inI(c, 1) && inI(c, 2) ? [1] : new Array(dims[4 + c - 1] * dims[c - 1]).fill(0) });
  add(`realized_I${String(k).padStart(2, '0')}`, 'realized-interval', realizeModule(4, dims, arrows));
});
for (const m of record.nonIntervalModules) add(`realized_record_${m.name}`, 'realized-record-brick', realizeModule(4, m.dims, recordArrows(m)));
// The engine's universal bricks, read from the generated Rust source (data only).
const uni = readFileSync(join(root, 'ladder/tda-ladder/src/cl4_universal.rs'), 'utf8');
const blocks = [...uni.matchAll(/name: "(N\d+)",\s*dims: \[([^\]]*)\],\s*h: \[\[(.*?)\], \[(.*?)\]\],\s*v: \[(.*?)\],\s*\},/gs)];
if (blocks.length !== 21) throw new Error(`parsed ${blocks.length} universal bricks`);
const mats = (s) => [...s.matchAll(/&\[([^\]]*)\]/g)].map((m) => (m[1].trim() === '' ? [] : m[1].split(',').map(Number)));
for (const b of blocks) {
  const dims = b[2].split(',').map(Number);
  const [h1, h2, v] = [mats(b[3]), mats(b[4]), mats(b[5])];
  const arrows = [];
  for (let c = 1; c < 4; c++) {
    arrows.push({ from: [c, 1], to: [c + 1, 1], rows: dims[c], cols: dims[c - 1], d: h1[c - 1] });
    arrows.push({ from: [c, 2], to: [c + 1, 2], rows: dims[4 + c], cols: dims[4 + c - 1], d: h2[c - 1] });
  }
  for (let c = 1; c <= 4; c++) arrows.push({ from: [c, 1], to: [c, 2], rows: dims[4 + c - 1], cols: dims[c - 1], d: v[c - 1] });
  add(`realized_universal_${b[1]}`, 'realized-universal-brick', realizeModule(4, dims, arrows));
}

// Rips thinning ladders of noisy circles.
function noisyCircle(count, seed = 11) {
  const r = lcg(seed);
  return Array.from({ length: count }, (_, i) => {
    const t = (2 * Math.PI * i) / count;
    return [Math.cos(t) + 0.08 * (r() - 0.5), Math.sin(t) + 0.08 * (r() - 0.5)];
  });
}
for (const [count, rm] of [[60, 1.2], [120, 1.2], [200, 0.6]]) {
  const pts = noisyCircle(count);
  const keep = pts.map((_, i) => i % 2 === 0);
  for (const n of [4, 8]) {
    const thresholds = Array.from({ length: n }, (_, i) => +((rm * (i + 1)) / n).toFixed(6));
    add(`rips_circle${count}_n${n}`, 'rips', ripsThinningLadder(pts, { keep, thresholds, maxDim: 2 }));
  }
}

for (const c of cases) writeFileSync(join(outDir, `${c.name}.json`), JSON.stringify(c));
writeFileSync(join(outDir, 'index.json'), JSON.stringify(cases.map(({ name, family, n, simplices }) => ({ name, family, n, simplices: simplices.length })), null, 1));
console.log(`wrote ${cases.length} cases to ${outDir}`);
