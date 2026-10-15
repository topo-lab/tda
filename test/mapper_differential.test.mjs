/**
 * mapper (the Rust core since 2026-10-15) against the TypeScript pipeline it
 * replaced, kept as a test oracle in test/fixtures/mapper_rust/reference.mjs,
 * on seeded random inputs: every record compared with every number written
 * as its IEEE bits. The inputs mix uniform clouds, integer grids (distances
 * equal to epsilon), repeated points, user lenses with values on the cover's
 * own endpoints and with signed zeros, 1 to 40 intervals and overlaps from 0
 * to 0.95. CASES (default 3000) sets the count.
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { load } from '@topolab/tda-wasm';
import { mapper } from '@topolab/tda-wasm/mapper';
import { referenceRecord } from './fixtures/mapper_rust/reference.mjs';
import { coverEndpoints } from './fixtures/mapper_rust/inputs.mjs';

await load();

const CASES = Number(process.env.CASES ?? 3000);

function rng(seed) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

const hex = (x) => {
  const b = new DataView(new ArrayBuffer(8));
  b.setFloat64(0, x, false);
  return b.getBigUint64(0, false).toString(16).padStart(16, '0');
};
// NaN as 'NaN': a computed NaN's sign is the host's, in JavaScript and in wasm alike.
const bits = (record) => JSON.stringify(record, (_, v) => (typeof v === 'number' ? (Number.isNaN(v) ? 'NaN' : hex(v)) : v));

function randomCase(seed) {
  const r = rng(seed);
  const pick = (list) => list[Math.floor(r() * list.length)];
  const n = 2 + Math.floor(r() * (r() < 0.8 ? 60 : 400));
  const d = 1 + Math.floor(r() * 5);
  const kind = pick(['uniform', 'grid', 'repeated']);
  const coords = new Float64Array(n * d);
  for (let i = 0; i < n * d; i++) coords[i] = kind === 'grid' ? Math.floor(r() * 5) : r();
  if (kind === 'repeated') for (let i = n >> 1; i < n; i++) coords.copyWithin(i * d, (i - (n >> 1)) * d, (i - (n >> 1) + 1) * d);
  const intervals = 1 + Math.floor(r() * pick([3, 10, 40]));
  const overlap = pick([0, 0, 0.1, 0.25, 0.3, 0.5, 0.75, 0.95]);
  const epsilon = kind === 'grid' ? pick([0.5, 1, Math.SQRT2, Math.sqrt(3), 2]) : pick([1e-3, 0.05, 0.1, 0.2, 0.5, 2]);
  let filter;
  let lensValues;
  if (r() < 0.5) {
    const axis = Math.floor(r() * d);
    filter = { method: 'coordinate', axis };
    lensValues = Array.from({ length: n }, (_, p) => coords[p * d + axis]);
  } else {
    // values on a coarse grid, some replaced by the cover's own endpoints and signed zeros
    lensValues = Array.from({ length: n }, () => Math.floor(r() * 9) / 4 - 1);
    lensValues[0] = -1;
    lensValues[n - 1] = 1;
    const ends = coverEndpoints(-1, 1, intervals, overlap);
    for (let p = 1; p < n - 1; p++) {
      const u = r();
      if (u < 0.3) lensValues[p] = pick(ends);
      else if (u < 0.35) lensValues[p] = pick([0, -0]);
    }
    filter = { method: 'user', values: lensValues.slice() };
  }
  const options = { filter, cover: { intervals, overlap }, cluster: { method: 'threshold_components', epsilon } };
  const lens = filter.method === 'coordinate'
    ? { method: 'coordinate', params: { axis: filter.axis }, values: lensValues }
    : { method: 'user', params: {}, values: lensValues };
  return { points: { coords, d }, options, lens };
}

test(`mapper equals the TypeScript pipeline it replaced on ${CASES} random inputs`, () => {
  let compared = 0;
  let refused = 0;
  let nodes = 0;
  let edges = 0;
  for (let s = 0; s < CASES; s++) {
    const { points, options, lens } = randomCase(20261015 + s);
    let want;
    try {
      want = referenceRecord(points, options, lens, null);
    } catch (e) {
      assert.throws(() => mapper(points, options), { name: e.name, message: e.message }, `case ${s}`);
      refused++;
      continue;
    }
    const got = mapper(points, options);
    want.provenance = got.provenance;
    assert.equal(bits(got), bits(want), `case ${s}`);
    compared++;
    nodes += got.nodes.length;
    edges += got.edges.length;
  }
  assert.equal(compared + refused, CASES);
  assert.ok(compared > CASES * 0.9, `${compared} compared`);
  console.log(`compared ${compared} records (${nodes} nodes, ${edges} edges), ${refused} constant lenses refused alike`);
});
