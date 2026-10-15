/**
 * Weighted alpha complexes of points with repeated positions: the heaviest
 * copy of a position is the vertex, the lighter copies are hidden, as in a
 * regular triangulation (CGAL's, and GUDHI's AlphaComplex over it).
 *
 * Regression test for the defect of research report 01, §1.3.1: until
 * 2026-10-15 the 3D triangulation was Geogram's, which skipped any site it
 * found on an existing vertex whatever its weight, so the copy its randomized
 * order inserted first survived, often the lighter one, and alphaComplex was
 * wrong, not just irreproducible, on such input.
 *
 * Oracle: test/fixtures/triangulation/gudhi_repeated_positions.json, written
 * by scripts/generate_repeated_positions_oracle.py with GUDHI 3.12
 * (`precision='exact'`): every simplex with its value, and the Z/2 intervals.
 * Values must agree to 1e-9 relative (the alpha values are double-precision
 * power spheres, GUDHI's exact ones rounded once). Equal-weight copies are
 * not in that fixture: GUDHI keeps the last of them, tda-wasm the first
 * (checked here directly).
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { alphaComplex, alphaPersistence, load } from '@topolab/tda-wasm';

const fixture = JSON.parse(readFileSync(new URL('./fixtures/triangulation/gudhi_repeated_positions.json', import.meta.url), 'utf8'));
await load();

const TOL = 1e-9;
const close = (a, b, what) => {
  if (b === null || b === Infinity) return assert.equal(a, Infinity, what);
  assert.ok(Math.abs(a - b) <= TOL * Math.max(1, Math.abs(b)), `${what}: ${a} vs ${b}`);
};
const cloud = (points) => ({ coords: Float64Array.from(points.flat()), d: 3 });

for (const c of fixture.cases) {
  test(`${c.name}: the simplices, values and diagram of GUDHI (${c.note})`, () => {
    const cx = alphaComplex(cloud(c.points), { weights: c.weights });
    const got = new Map();
    for (let i = 0; i + 1 < cx.offsets.length; i++) {
      got.set(Array.from(cx.vertices.subarray(cx.offsets[i], cx.offsets[i + 1])).join(','), cx.filtrations[i]);
    }
    assert.equal(got.size, c.simplices.length, 'simplex count');
    for (const [vertices, value] of c.simplices) {
      const key = vertices.join(',');
      assert.ok(got.has(key), `missing simplex ${key}`);
      close(got.get(key), value, `simplex ${key}`);
    }
    const D = alphaPersistence(cloud(c.points), { weights: c.weights });
    const ours = D.pairs.flatMap((p, dim) => {
      const o = [];
      for (let i = 0; i < p.length; i += 2) o.push([dim, p[i], p[i + 1]]);
      return o;
    });
    const sort = (l) => l.map(([d, b, e]) => [d, b, e === null ? Infinity : e]).sort((x, y) => x[0] - y[0] || x[1] - y[1] || x[2] - y[2]);
    const a = sort(ours), b = sort(c.pairs);
    assert.equal(a.length, b.length, 'pair count');
    b.forEach((p, i) => {
      assert.equal(a[i][0], p[0]);
      close(a[i][1], p[1], `pair ${i} birth`);
      close(a[i][2], p[2], `pair ${i} death`);
    });
  });
}

test('equal-weight copies: the smallest index is the vertex, on every call', () => {
  const c = fixture.cases[1];
  const points = c.points;
  const weights = points.map(() => 0);
  const first = alphaComplex(cloud(points), { weights });
  const ids = new Set(first.vertices);
  for (let i = 60; i < 72; i++) assert.ok(!ids.has(i), `copy ${i} is a vertex`);
  for (let i = 0; i < 60; i++) assert.ok(ids.has(i), `original ${i} is not a vertex`);
  for (let k = 0; k < 5; k++) assert.deepEqual(alphaComplex(cloud(points), { weights }), first);
});
