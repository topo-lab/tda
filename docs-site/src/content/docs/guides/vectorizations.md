---
title: Vectorizations
description: Betti numbers and Betti curves read off a diagram, persistence landscapes and persistence images of one dimension's pairs.
---

## What is computed

Four functions turn a diagram into numbers for plots or models. All run in the Rust core of the module, so `await load()` first, as for every other function.

| Function | Takes | Returns |
|---|---|---|
| `bettiNumbers(diagram, t)` | a diagram (`{ pairs }`) and a value | `Uint32Array`, one entry per dimension |
| `bettiCurve(diagram, grid)` | a diagram and a grid | `Uint32Array[]`, one curve per dimension |
| `persistenceLandscape(pairs, opts)` | one dimension's `[birth, death, …]` | `Float64Array[]`, one array per layer |
| `persistenceImage(pairs, opts)` | one dimension's `[birth, death, …]` | `{ values, shape, bounds }` |

## Betti numbers and curves

Entry `k` counts the pairs of `H_k` with `birth <= t < death`, an essential class (death `Infinity`) at every `t >= birth`, `t = Infinity` included: the rank of `H_k` of the complex of the simplices valued `<= t`. `bettiCurve(diagram, grid)` gives `curves[k][i] = bettiNumbers(diagram, grid[i])[k]`; the grid may be in any order and must not hold NaN. Both work by binary search in each dimension's sorted births and finite deaths.

```js
import { load, pointCloud, ripsPersistence, bettiNumbers, bettiCurve } from '@topolab/tda';

await load();

const rows = [];
for (let i = 0; i < 8; i++) rows.push([Math.cos((2 * Math.PI * i) / 8), Math.sin((2 * Math.PI * i) / 8)]);
const D = ripsPersistence(pointCloud(rows));

console.log(Array.from(bettiNumbers(D, 1)));    // [1, 1]
const curves = bettiCurve(D, [0, 0.5, 1, 1.5, 2]);
console.log(Array.from(curves[0]));             // [8, 8, 1, 1, 1]
console.log(Array.from(curves[1]));             // [0, 0, 1, 1, 0]
```

`t` and the grid are in the diagram's own scale: edge lengths for Rips, radii for Čech, squared radii for alpha. See [Filtrations and scales](/concepts/filtrations-and-scales/).

## Persistence landscapes

`persistenceLandscape(pairs, { grid, layers })` returns `layers` arrays, `landscape[k − 1][i] = λ_k(grid[i])`. λ_k(t) is the k-th largest of `max(0, min(t − birth, death − t))` over the finite pairs, counted with multiplicity (0 when fewer than k pairs hold `t` strictly inside). Essential pairs carry no tent. Each value is one tent evaluated as `min(t − birth, death − t)`, so the result does not depend on how the work is ordered.

```js
import { load, persistenceLandscape } from '@topolab/tda';

await load();

// Two nested pairs, (0, 4) and (1, 3).
const [first, second] = persistenceLandscape([0, 4, 1, 3], { grid: [0, 1, 2, 3, 4], layers: 2 });
console.log(Array.from(first));                 // [0, 1, 2, 1, 0]
console.log(Array.from(second));                // [0, 0, 1, 0, 0]
```

| Option | Type | Default | Meaning |
|---|---|---|---|
| `grid` | `Float64Array` or `number[]` | required | The points at which to evaluate, finite, any order. |
| `layers` | `number` | 1 | How many landscape functions, λ₁ … λ_layers, a positive integer (`layers · grid.length` at most 2^27). |

## Persistence images

`persistenceImage(pairs, { resolution, bounds, sigma, weightPower })` follows [Adams et al. 2017](/references/#adams-et-al-2017) (JMLR 18): each finite pair with `death > birth` adds `persistence^weightPower` times a Gaussian of standard deviation `sigma` centred at `(birth, persistence)`, evaluated at the pixel centres. Each pixel's terms are added in the order of the pairs.

The Gaussian is not normalised: each term is `persistence^weightPower · exp(−((x − birth)² + (y − persistence)²) / (2 sigma²))`. Adams et al. and GUDHI's `PersistenceImage` divide the Gaussian by `2π sigma²`, so their pixel values are these times `1 / (2π sigma²)`; the images differ only by that constant factor.

```js
import { load, persistenceImage } from '@topolab/tda';

await load();

const image = persistenceImage([0, 4, 1, 3], { resolution: [20, 20] });
console.log(image.shape, image.values.length);  // [20, 20], 400
console.log(image.bounds);                      // { birthMin: -0.1, birthMax: 1.1, persMin: 0, persMax: 4.4 }
```

`image.values` is a fixed-length feature vector (400 numbers here) for a learning pipeline.

| Option | Type | Default | Meaning |
|---|---|---|---|
| `resolution` | `number` or `[number, number]` | required | Pixels: `n` for `n × n`, or `[rows, columns]`, NumPy's order (rows along persistence, columns along birth); at most 2^27 pixels. |
| `bounds` | `'auto'` or `ImageBounds` | `'auto'` | The region covered, or `'auto'`: the finite pairs' births and persistences padded by 10 %, persistence from 0. |
| `sigma` | `number` | 0.1 | The standard deviation of the Gaussian at each pair, positive and finite. |
| `weightPower` | `number` | 1 | A pair weighs `persistence^weightPower`, finite. |

`ImageBounds` is `{ birthMin, birthMax, persMin, persMax }`, finite, with `birthMax > birthMin` and `persMax > persMin`. The result is `{ values, shape, bounds }`:

- `values`, row-major: row `r` at persistence `persMin + (r + ½)·(persMax − persMin)/rows` (row 0 the lowest), column `c` at birth `birthMin + (c + ½)·(birthMax − birthMin)/columns`;
- `shape`, `[rows, columns]`;
- `bounds`, the region used (the computed one under `'auto'`).

The result has the shape of an image, so `cubicalPersistence` takes it.

## Input checks

`persistenceLandscape` and `persistenceImage` take an even-length array whose every birth is finite and every death at least the birth or `Infinity` (no NaN); anything else is a `RangeError` naming the pair. `bounds: 'auto'` needs a finite pair: for a diagram without one, give the bounds. A landscape or an image returns at most 2^27 doubles (1 GiB).

## Conventions shared with other packages

The landscape and the image are computed as defined above. giotto-tda's persistence image, Betti curve and landscape use a fitted range and a normalised kernel, a different definition; the [benchmarks](/benchmarks/) do not use giotto-tda as a baseline for them for that reason.

API: [`bettiNumbers`, `bettiCurve`, `persistenceLandscape`, `persistenceImage`](/api/js/).
