/**
 * The triangulations and the k-fold cover's exact signs are exact only
 * within a range of magnitudes (research report 09, §2.7 and §9.3). Outside
 * it they must refuse the input, never return a wrong complex silently.
 *
 * - Weights far above the squared extent (the underflow window of the
 *   triangulation, tda-core's `heavy_weights_on_fine_lattices_are_exact_or_refused`)
 *   do not reach the triangulation through this API: the weighted alpha
 *   complex refuses them first, because its power-sphere values overflow
 *   (weights of 2^960 to 2^1022 on lattices of spacing 2^-100 to 2^-300 were
 *   tried). The Rust tests cover that window.
 * - Delaunay–Čech and alpha: coordinates near 2^1020, whose centroid
 *   overflows. Until 2026-10-16 every site came out hidden; until
 *   2026-10-17 the input was refused; since then (report 34) nothing is
 *   centred and the simplices are those of the unit cloud.
 * - Delaunay–Čech and alpha at 2^600 and 2^-600: the affine rank was
 *   computed from squared norms that overflow (from about 2^512) or
 *   underflow (below about 2^-537), so a 3D cloud came out as a line or a
 *   single point. The simplices must be those of the unit cloud (the
 *   values may overflow; a refusal is allowed, a wrong complex is not).
 * - k-fold cover: a coordinate whose lowest set bit lies 600 binary orders
 *   below the extent, beyond the bound within which its degree-6 exact
 *   signs are guaranteed not to underflow (the bound is sufficient, not
 *   tight; this input was accepted before without a guarantee).
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { alphaComplex, delaunayCechComplex, kFoldCoverComplex, load } from '@topolab/tda-wasm';

await load();

const refused = { name: 'RangeError', message: /outside the range of the exact predicates/ };
const cloud = (points) => ({ coords: Float64Array.from(points.flat()), d: 3 });

const simplices = (c) => {
  const out = [];
  for (let i = 0; i + 1 < c.offsets.length; i++) out.push(Array.from(c.vertices.subarray(c.offsets[i], c.offsets[i + 1])).join(','));
  return out.sort();
};

test('coordinates whose centroid overflows give the complex of the unit cloud', () => {
  const s = 2 ** 1020;
  const unit = [];
  for (let i = 0; i < 40; i++) unit.push([((i * 37) % 41) / 41, ((i * 13) % 43) / 43, ((i * 29) % 47) / 47]);
  const points = unit.map((p) => p.map((x) => x * s));
  assert.deepEqual(simplices(alphaComplex(cloud(points))), simplices(alphaComplex(cloud(unit))));
  assert.deepEqual(
    simplices(delaunayCechComplex(cloud(points), { maxRadius: Infinity })),
    simplices(delaunayCechComplex(cloud(unit), { maxRadius: Infinity })),
  );
});

test('the affine rank does not depend on the scale: 2^600 and 2^-600', () => {
  const unit = [];
  for (let i = 0; i < 30; i++) unit.push([((i * 37) % 41) / 41, ((i * 13) % 43) / 43, ((i * 29) % 47) / 47]);
  const want = {
    dcech: simplices(delaunayCechComplex(cloud(unit), { maxRadius: Infinity })),
    alpha: simplices(alphaComplex(cloud(unit))),
  };
  for (const k of [600, -600]) {
    const points = unit.map((p) => p.map((x) => x * 2 ** k));
    for (const [name, f] of [
      ['dcech', () => delaunayCechComplex(cloud(points), { maxRadius: Infinity })],
      ['alpha', () => alphaComplex(cloud(points))],
    ]) {
      let got;
      try {
        got = simplices(f());
      } catch (e) {
        assert.equal(e.name, 'RangeError', `${name} 2^${k}: ${e.message}`);
        continue;
      }
      assert.deepEqual(got, want[name], `${name} 2^${k}: another complex`);
    }
  }
});

test('k-fold cover: a coordinate below the range of its exact signs is refused', () => {
  const points = [];
  for (const x of [-1, 0, 1]) for (const y of [-1, 0, 1]) for (const z of [-1, 0, 1]) points.push([x, y, z]);
  points.push([2 ** -600, 0.5, 0.25]);
  assert.throws(() => kFoldCoverComplex(cloud(points), { k: 1 }), refused);
});

// Gemini finding 1: release builds silently discarded the interior vertices.
for (const k of [600, -537, -600, -1000]) {
  for (const weighted of [false, true]) {
    test(`collinear exact hull and values: 2^${k}, weighted=${weighted}`, () => {
      const points = [0, 1, 2, 3].map((i) => [i, i, i]);
      const bw = !weighted || k <= -600 ? 0 : k === 600 ? 2 ** -300 : 1;
      const w = !weighted || k <= -600 ? 0 : k === 600 ? 2 ** 900 : Number.MIN_VALUE;
      const base = alphaComplex(cloud(points), { weights: points.map(() => bw) });
      const got = alphaComplex(cloud(points.map((p) => p.map((x) => x * 2 ** k))), { weights: points.map(() => w) });
      assert.deepEqual(got.vertices, base.vertices);
      assert.deepEqual(got.offsets, base.offsets);
      const scaled = (v) => k === 600 ? v * 2 ** 600 * 2 ** 600
        : k <= -600 ? v * 0 : v * 2 ** -1022 * 2 ** -52;
      assert.deepEqual(Array.from(got.filtrations), Array.from(base.filtrations, scaled));
      assert.ok(Array.from(got.filtrations).every((v) => !Number.isNaN(v)));
    });
  }
}

for (const k of [600, -537, -600, -1000]) {
  test(`collinear finite equal weights at 2^${k}`, () => {
    const points = [0, 1, 2, 3].map((i) => [i, i, i].map((x) => x * 2 ** k));
    const got = alphaComplex(cloud(points), { weights: [1, 1, 1, 1] });
    assert.deepEqual(Array.from(got.vertices), [0, 1, 2, 3, 0, 1, 1, 2, 2, 3]);
    assert.deepEqual(Array.from(got.filtrations), [-1, -1, -1, -1, ...Array(3).fill(k > 0 ? Infinity : -1)]);
    const dc = delaunayCechComplex(cloud(points), { maxRadius: Infinity });
    assert.deepEqual(Array.from(dc.vertices), Array.from(got.vertices));
    assert.deepEqual(Array.from(dc.filtrations), [0, 0, 0, 0, ...Array(3).fill(Math.sqrt(3) / 2 * 2 ** k)]);
  });
}
