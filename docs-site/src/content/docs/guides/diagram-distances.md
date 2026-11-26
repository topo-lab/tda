---
title: Diagram distances
description: The exact bottleneck and Wasserstein distances between two persistence diagrams of one homology dimension, with an optimal matching.
---

## What is computed

`diagramBottleneck(D, E)` and `diagramWasserstein(D, E, { order, internalP })` compare the pairs of one homology dimension, each a flat `[birth, death, …]` array (`A.pairs[k]` of a diagram), and return `{ distance, matching }`. Both are exact.

- **Bottleneck**: the exact bottleneck distance with the L∞ ground metric, with an optimal matching. The search follows §3 of [Kerber, Morozov and Nigmetov 2017](/references/#kerber-morozov-and-nigmetov-2017) (candidate values, augmenting paths over a k-d tree).
- **Wasserstein**: the exact Wasserstein distance of order q = `order`, solved as a transport problem with the diagonal as one extra node on each side, by network simplex (the pivot derived from [LEMON](/references/#lemon)). The result is the rooted q-distance, not its q-th power.

Both run the code of `@topolab/ot`'s diagram distances, copied verbatim, with its signatures, checks and messages: the two packages return the same values.

## Example

```js
import { load, diagramBottleneck, diagramWasserstein } from '@topolab/tda';

await load();

const D = [0, 2, 1, 3];
const E = [0, 2.5];

const b = diagramBottleneck(D, E);
console.log(b.distance);                        // 1
// D's (0, 2) goes to the diagonal, D's (1, 3) to E's (0, 2.5).
console.log(Array.from(b.matching));            // [0, -1, 1, 0]

// W2 with the L∞ ground metric: (0, 2) to (0, 2.5) costs 0.5, (1, 3) to the diagonal 1, so √(0.5² + 1²).
const w = diagramWasserstein(D, E, { order: 2 });
console.log(w.distance);                        // 1.118033988749895
console.log(Array.from(w.matching));            // [0, 0, 1, -1]
```

To compare two point clouds, compare their diagrams one dimension at a time, `diagramBottleneck(A.pairs[1], B.pairs[1])`.

## Result

| Field | Type | Meaning |
|---|---|---|
| `distance` | `number` | The distance; `Infinity` when the essential parts cannot be matched. |
| `matching` | `Int32Array` | Matched pairs as `[i0, j0, i1, j1, …]` (indices of points of `D` and `E`), `-1` for the diagonal. Empty when `distance` is `Infinity`. |

## Options of `diagramWasserstein`

| Option | Type | Default | Meaning |
|---|---|---|---|
| `order` | `number` | required | The Wasserstein order q, finite and ≥ 1. Required: GUDHI defaults to 1, Dionysus and giotto-tda to 2. |
| `internalP` | `number` | `Infinity` | The ground metric `L_p` between points, ≥ 1 or `Infinity`. Default `Infinity` (GUDHI's). |

`order: Infinity` is refused; the bottleneck distance is `diagramBottleneck`.

### When the powers do not fit

Distances between points and to the diagonal are computed without overflow or underflow wherever they are representable, so very large or very small coordinates keep their optimal matching: `diagramWasserstein([0, 2e200], [1e200, 3e200], { order: 1, internalP: 2 })` is √2 · 1e200, as the same diagrams at unit scale give √2.

The distance is returned only when the powers it is summed from are representable as doubles. A distance to the power `order` that overflows, or a sum of powers below 2⁻⁹⁴⁰ while the diagrams differ, throws a `RangeError` that says which:

- `a distance to the power order overflows: scale the diagrams down or lower order` (at order 1: `a distance overflows: scale the diagrams down`);
- `the distances to the power order underflow: scale the diagrams up or lower order`.

Because `W_q(kD, kE) = k · W_q(D, E)`, scaling the diagrams (down for an overflow, up for an underflow) or a lower `order` brings the powers into range. For example, `diagramWasserstein([0, 1e-300], [0, 2e-300], { order: 2 })` is refused, because the squares of distances near 1e-300 are below the smallest double, while the same diagrams scaled by 1e300, `[0, 1]` and `[0, 2]`, give 1.

## Essential points and invalid pairs

Essential points are matched among their own kind by their finite coordinate (death `Infinity`; birth `-Infinity`; both). Differing counts of a kind give `Infinity`, as in GUDHI and Hera, with an empty matching. A finite distance that a double cannot hold (matched essential points about `1e308` apart) throws a `RangeError` from both functions, rather than reading as `Infinity`. Pairs that are not persistence pairs (NaN, death below birth, a birth of +Infinity, a death of −Infinity) are refused with a `RangeError` by both functions.

## Memory

The Wasserstein solver builds the dense `(n + 1) × (m + 1)` cost matrix of the finite points. At most 16,777,216 entries are accepted (128 MiB of f64 costs, plus solver workspace; about 4,096 finite points per side); a larger request throws, before the matrix is allocated, a `RangeError` whose message starts with `input too large:` and gives the count and the limit: use fewer points, or `diagramBottleneck`, which builds no matrix. Essential-only and one-sided diagrams do not allocate that matrix and are not subject to this limit. Exactness is unchanged for accepted inputs. This is a fixed budget, not a promise that every accepted input fits on every device: an accepted one may still exhaust the module's memory on a small device (`TOO_LARGE`), and `unload()` releases an instance's high-water memory. See [Limits, errors and memory](/concepts/limits-errors-memory/).

## Checks

The Wasserstein values are compared with the independent exact SciPy assignment value at 1e-12 relative on 24 diagram pairs, and with GUDHI 3.12 + POT's exact solver and a brute force over partial matchings. Hera (an auction with a relative error bound) was above the exact values by up to 3.7e-4 relatively at its default bound. See [Numerical contracts](/concepts/numerical-contracts/).

In the [benchmarks](/benchmarks/) (one Apple M2 Ultra, Node 24.4.0, one thread, 2026-10-20), the bottleneck stage was 21.8× (n = 50) and 21.4× (n = 200) faster than GUDHI's CGAL bottleneck, and the Wasserstein-2 stage 2.77× and 2.74× faster than GUDHI's POT Wasserstein.

API: [`diagramBottleneck`, `diagramWasserstein`](/api/js/).
