/**
 * The triangulations and the order-k mosaic's exact signs are exact only
 * within a range of magnitudes. Outside
 * it they must refuse the input, never return a wrong complex silently.
 *
 * - Weights far above the squared extent (the underflow window of the
 *   triangulation, tda-core's `heavy_weights_on_fine_lattices_are_exact_or_refused`)
 *   do not reach the triangulation through this API: the weighted alpha
 *   complex refuses them first, because its power-sphere values overflow
 *   (weights of 2^960 to 2^1022 on lattices of spacing 2^-100 to 2^-300 were
 *   tried). The Rust tests cover that window.
 * - Delaunay–Čech uses radii and alpha uses squared radii. Test
 *   coordinates where only the squared radii are out of range.
 * - order-k Delaunay mosaic: a coordinate whose lowest set bit lies 600 binary orders
 *   below the extent, beyond the bound within which its degree-6 exact
 *   signs are guaranteed not to underflow (the bound is sufficient, not
 *   tight).
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { alphaComplex, delaunayCechComplex, orderKDelaunayMosaic, load } from '@topolab/tda';

await load();

const refused = { name: 'RangeError', message: /outside the range of the exact predicates/ };
const cloud = (points) => ({ coords: Float64Array.from(points.flat()), d: 3 });

const simplices = (c) => {
  const out = [];
  for (let i = 0; i + 1 < c.offsets.length; i++) out.push(Array.from(c.vertices.subarray(c.offsets[i], c.offsets[i + 1])).join(','));
  return out.sort();
};

const overflow = { name: 'RangeError', message: /squared radius overflows.*rescale the points/ };
const underflow = { name: 'RangeError', message: /squared radius rounds to zero.*rescale the points/ };

test('coordinates whose centroid overflows have unrepresentable alpha values', () => {
  const s = 2 ** 1020;
  const unit = [];
  for (let i = 0; i < 40; i++) unit.push([((i * 37) % 41) / 41, ((i * 13) % 43) / 43, ((i * 29) % 47) / 47]);
  const points = unit.map((p) => p.map((x) => x * s));
  assert.throws(() => alphaComplex(cloud(points)), overflow);
  assert.deepEqual(
    simplices(delaunayCechComplex(cloud(points), { maxRadius: Infinity })),
    simplices(delaunayCechComplex(cloud(unit), { maxRadius: Infinity })),
  );
});

test('the affine rank does not depend on the scale: 2^600 and 2^-600', () => {
  const unit = [];
  for (let i = 0; i < 30; i++) unit.push([((i * 37) % 41) / 41, ((i * 13) % 43) / 43, ((i * 29) % 47) / 47]);
  const want = simplices(delaunayCechComplex(cloud(unit), { maxRadius: Infinity }));
  for (const k of [600, -600]) {
    const points = cloud(unit.map((p) => p.map((x) => x * 2 ** k)));
    assert.deepEqual(simplices(delaunayCechComplex(points, { maxRadius: Infinity })), want);
    assert.throws(() => alphaComplex(points), k > 0 ? overflow : underflow);
  }
});

test('order-k Delaunay mosaic: a coordinate below the range of its exact signs is refused', () => {
  const points = [];
  for (const x of [-1, 0, 1]) for (const y of [-1, 0, 1]) for (const z of [-1, 0, 1]) points.push([x, y, z]);
  points.push([2 ** -600, 0.5, 0.25]);
  assert.throws(() => orderKDelaunayMosaic(cloud(points), { k: 1 }), refused);
});

// Interior vertices must be retained in release builds.
for (const k of [600, -537, -600, -1000]) {
  for (const weighted of [false, true]) {
    test(`collinear exact hull and values: 2^${k}, weighted=${weighted}`, () => {
      const points = [0, 1, 2, 3].map((i) => [i, i, i]);
      const bw = !weighted || k <= -600 ? 0 : k === 600 ? 2 ** -300 : 1;
      const w = !weighted || k <= -600 ? 0 : k === 600 ? 2 ** 900 : Number.MIN_VALUE;
      const base = alphaComplex(cloud(points), { weights: points.map(() => bw) });
      const build = () => alphaComplex(cloud(points.map((p) => p.map((x) => x * 2 ** k))), { weights: points.map(() => w) });
      // In units of 2^(2k) the edge is 3/4 minus the scaled weight.
      if (k === -537 && !weighted) {
        const got = build();
        assert.deepEqual(got.vertices, base.vertices);
        assert.deepEqual(got.offsets, base.offsets);
        assert.deepEqual(Array.from(got.filtrations), Array.from(base.filtrations, x => x * Number.MIN_VALUE));
      } else {
        assert.throws(build, k > 0 ? overflow : underflow);
      }
    });
  }
}

for (const k of [600, -537, -600, -1000]) {
  test(`collinear finite equal weights at 2^${k}`, () => {
    const points = [0, 1, 2, 3].map((i) => [i, i, i].map((x) => x * 2 ** k));
    const build = () => alphaComplex(cloud(points), { weights: [1, 1, 1, 1] });
    const dc = delaunayCechComplex(cloud(points), { maxRadius: Infinity });
    assert.deepEqual(Array.from(dc.vertices), [0, 1, 2, 3, 0, 1, 1, 2, 2, 3]);
    if (k > 0) assert.throws(build, overflow);
    else {
      const got = build();
      assert.deepEqual(got.vertices, dc.vertices);
      assert.deepEqual(Array.from(got.filtrations), Array(7).fill(-1));
    }
    assert.deepEqual(Array.from(dc.filtrations), [0, 0, 0, 0, ...Array(3).fill(Math.sqrt(3) / 2 * 2 ** k)]);
  });
}
