// Run directly with Node 24, or open chromatic-alpha.html through Vite.
import {
  load,
  pointCloud,
  chromaticAlphaComplex,
  coupledAlphaComplex,
  chromaticSubcomplexIndices,
  materialize,
  flatten,
  persistence,
  bettiNumbers
} from '../../dist/index.js';
import type { Complex } from '../../dist/index.js';
import points from '../chromatic-alpha/points.json' with { type: 'json' };

// Source simplices have time 0, and the remaining target simplices have time 1.
// The F2 bars [0, infinity) count the image in each degree.
function imageRanks(k: Complex, row: Uint32Array, r: number, upper: number): number[] {
  const inside = new Set(row);
  const steps = materialize(k).flatMap((s, i) =>
    s.filtration <= upper
      ? [{ vertices: s.vertices, filtration: inside.has(i) && s.filtration <= r ? 0 : 1 }]
      : []
  );
  const bars = persistence(flatten(steps)).pairs;
  return [0, 1].map((d) => {
    let rank = 0;
    const pairs = bars[d] ?? [];
    for (let i = 0; i < pairs.length; i += 2) if (pairs[i] === 0 && pairs[i + 1] === Infinity) rank++;
    return rank;
  });
}

await load();
const p = pointCloud(points.circles);
const colors = points.circles.map((_, i) => i % 2);
const k = chromaticAlphaComplex(p, { colors });
const mono = chromaticAlphaComplex(p, { colors: colors.map(() => 0) });
const red = chromaticSubcomplexIndices(k, colors, [0]),
  blue = chromaticSubcomplexIndices(k, colors, [1]);
const circles = {
  monochromatic: mono.filtrations.length,
  chromatic: k.filtrations.length,
  red: red.length,
  blue: blue.length,
  ranks: [
    [0, 0],
    [0.2, 0.5],
    [0.2, 1.5]
  ].map(([r, upper]) => imageRanks(k, red, r, upper))
};

// Subsample every second site of the inner circle.
const inner = points.circles.filter((_, i) => i % 2 === 0);
const labels = inner.map((_, i) => i % 2);
const circle = pointCloud(inner);
const coupled = Object.fromEntries(
  (['subset-x-and-complement', 'subset-x-and-all-points'] as const).map((encoding) => {
    const upper = coupledAlphaComplex(circle, { colors: labels, encoding });
    const palette = encoding === 'subset-x-and-all-points' ? [...labels.filter((c) => c === 0), ...inner.map(() => 1)] : labels;
    const row = chromaticSubcomplexIndices(upper, palette, [0]);
    return [
      encoding,
      { simplices: upper.filtrations.length, source: row.length, ranks: imageRanks(upper, row, 0.6, 0.7) }
    ];
  })
);

const nested = chromaticAlphaComplex(pointCloud(points.sphere), { colors: [0, 0, 1, 1, 2, 2], layers: 3 });
const rows = nested.rows.map((row) => [...row].filter((i) => nested.complex.filtrations[i] <= 0.5));

const tetraColors = [0, 0, 1, 2];
const tetra = chromaticAlphaComplex(pointCloud(points.tetrahedron), { colors: tetraColors });
const cells = materialize(tetra);
const h2 = [
  [0, 1],
  [0, 2],
  [1, 2],
  [0, 1, 2]
].map((subset) => {
  const row = chromaticSubcomplexIndices(tetra, tetraColors, subset);
  const bars = persistence(flatten([...row].map((i) => cells[i])));
  return [2.8, 3].map((r) => bettiNumbers(bars, r)[2] ?? 0);
});

const output = JSON.stringify({ circles, coupled, rows, h2 });
if (typeof document === 'undefined') console.log(output);
else document.querySelector('pre')!.textContent = JSON.stringify(JSON.parse(output), null, 2);
