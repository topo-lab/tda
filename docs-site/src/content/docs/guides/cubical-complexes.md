---
title: Cubical complexes
description: Sublevel-set persistence of images and volumes in NumPy order, with the T-construction or the 2D V-construction.
---

## What is computed

`cubicalPersistence` computes the sublevel-set persistence diagram of an image or a volume, with homology up to the number of axes; `cubicalComplex` returns every cell of its cubical complex. Values are the image's own (scale `'value'`; there is no cutoff). The cubical boundary and its signs are those of Kaczynski, Mischaikow and Mrozek ([2004](/references/#kaczynski-mischaikow-and-mrozek-2004)); 2D and 3D grids run a union-find with Alexander duality (H1 of volumes by a cohomology reduction over `Z/coeff`), following the primal/dual union-find of Le Breton, Szustakowski and Piraud ([arXiv:2606.04801](/references/#le-breton-szustakowski-and-piraud)); other grids, up to 16 axes, run the persistence reducer over the cells. The T diagram is GUDHI's bitmap cubical complex's in every case, up to the sign of a zero on input holding both -0 and +0.

## Images and volumes

An image or volume is `{ values: Float64Array, shape }` in NumPy's order: the last axis varies fastest, so a `height × width` image is `shape: [height, width]`, its pixel `(row, column)` at `values[row · width + column]`, and a volume is `[depth, height, width]`. From 1 to 16 axes, each a positive integer; `values` has one finite value per cell of the shape. The cubical complex, ∏ (2 · `shape[i]` + 1) cells, must have fewer than 2^32 cells (cell positions are 32-bit): a larger grid is refused with a `RangeError` whose message starts with `input too large:`.

:::caution[A reversed shape on a non-square image runs and gives a wrong diagram]
It does not transpose the picture: it reads the flat array with the wrong stride. Only a square grid is safe from it, which is why such a mistake can pass tests on square images.
:::

```js
import { load, cubicalPersistence } from '@topolab/tda';

await load();

// 3 rows, 5 columns: a frame at 0 around two pixels at 9.
const values = Float64Array.of(
  0, 0, 0, 0, 0,
  0, 9, 0, 9, 0,
  0, 0, 0, 0, 0
);
console.log(Array.from(cubicalPersistence({ values, shape: [3, 5] }).pairs[1])); // [0, 9, 0, 9]
// The same values with the shape reversed: no error, and no H1 at all.
console.log(Array.from(cubicalPersistence({ values, shape: [5, 3] }).pairs[1])); // []
```

From a canvas, take one channel of the `ImageData`, whose pixels are in the same order, four bytes each:

```ts
const { data, width, height } = ctx.getImageData(0, 0, canvas.width, canvas.height);
const values = Float64Array.from({ length: width * height }, (_, i) => data[4 * i]); // red
const diagram = cubicalPersistence({ values, shape: [height, width] });
```

## The T-construction (default)

By default each value belongs to a top-dimensional cell (a pixel, a voxel), and every lower cell enters at the smallest value of the top cells containing it: the **top-dimensional-cell filtration**.

```js
import { load, cubicalComplex, cubicalPersistence, bettiCurve } from '@topolab/tda';

await load();

// 1D (a time series): the 5 values are 5 edges, with 6 vertices; the first cell is the vertex at 0.5.
const series = cubicalComplex({ values: Float64Array.of(1.0, 2.5, 1.5, 3.0, 0.5), shape: [5] });
console.log(series.cells.length, series.dims[0], series.filtrations[0]); // 11, 0, 0.5

// 2D (a grey-scale image, 5 × 5): a ring at 0 around a pixel at 100.
const ring = Float64Array.of(
  100, 100, 100, 100, 100,
  100,   0,   0,   0, 100,
  100,   0, 100,   0, 100,
  100,   0,   0,   0, 100,
  100, 100, 100, 100, 100
);
const D = cubicalPersistence({ values: ring, shape: [5, 5] });
console.log(D.pairs.map((p) => Array.from(p))); // [[0, Infinity], [0, 100], []]
// Classes persisting at each grey level (intervals are [birth, death)).
console.log(bettiCurve(D, [0, 50, 100]).map((c) => Array.from(c))); // [[1, 1, 1], [1, 1, 0], [0, 0, 0]]

// 3D (a volume, 3 × 3 × 3): a shell at 0 around a voxel at 7.
const shell = new Float64Array(27);
shell[13] = 7;
console.log(Array.from(cubicalPersistence({ values: shell, shape: [3, 3, 3] }).pairs[2])); // [0, 7]
```

### The cells

`cubicalComplex` takes the T-construction and returns `{ shape, cells, dims, filtrations, scale: 'value' }`, the cells, values and order of GUDHI's `Bitmap_cubical_complex`, computed without building a bitmap:

- `cells[i]` is the cell's position in the bitmap of `2 · shape[a] + 1` positions along axis `a`, numbered row-major (last axis fastest). A cell's coordinate is odd along the axes it spans; the pixel at `(p0, p1, …)` is the cell at `(2 p0 + 1, 2 p1 + 1, …)`.
- `dims[i]` is its dimension, the number of its odd coordinates.
- `filtrations[i]` is its value, the smallest value of the pixels containing it (-0 when those pixels carry both -0 and +0, the minimum in the IEEE total order).
- Cells are listed in the order (value, cell dimension, bitmap position).

## The V-construction (2D)

For a 2D **vertex lower-star filtration**, pass `construction: 'V'`: each value belongs to a grid vertex, and every edge and square enters at the largest value of its vertices. The construction names are those of Garin et al. 2020 and CubicalRipser. The implementation is a primal/planar-dual union-find over F₂ (Le Breton et al., §§3.1 and 4.1). It returns the positive-length H0 and H1 intervals and the essential H0 interval. It covers 2D images only (another shape is a `RangeError`) and does not implement the paper's 3D algorithm or its lookup-table optimizations.

The two constructions differ where pixels touch only at a corner:

```js
import { load, cubicalPersistence } from '@topolab/tda';

await load();

// Two pixels at 0 on a diagonal.
const image = { values: Float64Array.of(0, 9, 9, 0), shape: [2, 2] };
// T: the two closed pixels share a corner, one component from 0.
console.log(Array.from(cubicalPersistence(image).pairs[0]));                      // [0, Infinity]
// V: the two vertices at 0 are joined only by edges at 9.
console.log(Array.from(cubicalPersistence(image, { construction: 'V' }).pairs[0])); // [0, 9, 0, Infinity]
```

## Coefficients

`coeff` is the prime of the field `Z/p`, default 2. In 2D the field does not change the diagram; for volumes H0 and H2 are the same over every field, and H1 is computed over `Z/coeff`. Within a dimension the pairs come in the engine's order.

## Options

`cubicalComplex(image)` takes no options. `cubicalPersistence(image, opts?)` takes `CubicalPersistenceOptions`:

| Option | Type | Default | Meaning |
|---|---|---|---|
| `construction` | `'T'` or `'V'` | `'T'` | `'T'`: each value on a top-dimensional cell, every lower cell at the smallest value among the top cells containing it. `'V'` (2D only): each value on a vertex, every cell at the largest value among its vertices. |
| `coeff` | `number` | 2 | The prime `p` of the field `Z/p`, from 2 to 2^31 − 1. |
| `minPersistence` | `number` | 0 | Leave out the finite pairs with `death − birth <= minPersistence`; essential pairs are always kept. On images with tied values, bars one ulp long can appear. |

## Limits

Largest successful calls, `construction 'T'`, values uniform in [0, 1], measured on an Apple M2 Ultra; size is the side length. The conditions are on [Limits, errors and memory](/concepts/limits-errors-memory/).

| `cubicalPersistence` | Node 24 | Chrome | WebKit | Next size tried |
|---|---:|---:|---:|---|
| `shape: [side, side]` | 8,192 | 8,192 | 8,192 | 16,384: `TOO_LARGE` |
| `shape: [side, side, side]` | 256 | 256 | 256 | 512: `TOO_LARGE` |

## See also

- [Filtrations and scales](/concepts/filtrations-and-scales/): the `'value'` scale.
- [Vectorizations](/guides/vectorizations/): `bettiCurve` on an image diagram, as above.
- [Zigzag persistence](/guides/zigzag-persistence/): the other function on the caller's own values.
- [API reference](/api/js/): `cubicalComplex`, `cubicalPersistence`, `CubicalPersistenceOptions`, `CubicalComplex`, `Grid`.
