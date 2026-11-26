---
title: Zigzag persistence
description: Persistence of a sequence of cell insertions and removals over Z/2, by the FastZigzag conversion of Dey and Hou, with bars on operation indices and, optionally, on values.
---

## What is computed

Zigzag persistence allows removals as well as insertions of cells. `zigzagPersistence(ops)` takes a sequence of operations and returns the bars of `H_k` for every `k` up to the highest cell dimension, over Z/2.

The engine is the FastZigzag conversion of [Dey and Hou 2022](/references/#dey-and-hou-2022) ("Fast Computation of Zigzag Persistence", ESA 2022, arXiv:2204.11080): the zigzag becomes one ordinary filtration of the cone over a non-repetitive copy of it, reduced over Z/2 by persistent cohomology and read back as zigzag intervals. Z/2 only; no representative cycles.

## Operations

`insertOp(cell, boundary, dim, value?)` inserts cell `cell` of dimension `dim` with faces `boundary`; `removeOp(cell, value?)` removes cell `cell`. Both return plain objects:

| Field | Type | Meaning |
|---|---|---|
| `type` | `'insert'` or `'remove'` | The kind of operation. |
| `cell` | `number` | The cell's id, a 32-bit integer. |
| `boundary` | `number[]` | Insertions only: the ids of the cell's faces one dimension down, in the complex at that moment (empty for a vertex). |
| `dim` | `number` | Insertions only: the cell's dimension. |
| `value` | `number` | Optional: the operation's value; when every operation has one, the diagram is on these values too. |

The operations must describe a zigzag of cell complexes, or the call is refused with a `RangeError` naming the operation:

- every face of an inserted cell is in the complex at that moment and has one dimension less; a vertex has no face, an edge two;
- the faces of a cell of dimension 2 or more form a cycle: over Z/2, every cell two dimensions down is a face of an even number of them (three edges of a triangle do, two edges of a path do not; two edges on the same two vertices do);
- a cell is not inserted while it is in the complex, nor removed while it is not or while a coface of it is;
- when the operations have values, the values are monotone (all non-decreasing or all non-increasing) and not NaN;
- either every operation has a value or none has (`ops[i].value is missing: give every operation a value, or none`).

Ids may be reused after a removal. The order of a boundary list is not significant.

## Example

```js
import { load, insertOp, removeOp, zigzagPersistence } from '@topolab/tda';

await load();

const ops = [
  insertOp(0, [], 0, 0.0),      // vertex 0 at 0.0
  insertOp(1, [], 0, 0.1),      // vertex 1 at 0.1
  insertOp(2, [0, 1], 1, 0.2),  // the edge {0, 1} at 0.2
  removeOp(2, 0.5)              // the edge goes at 0.5
];

const z = zigzagPersistence(ops);
// Vertex 1's component is destroyed when the edge joins it (operation 2) and is created again when the edge goes (operation 3).
console.log(Array.from(z.indexPairs[0]));       // [1, 2, 0, Infinity, 3, Infinity]
console.log(Array.from(z.pairs[0]));            // [0.1, 0.2, 0, Infinity, 0.5, Infinity]
console.log(z.scale, z.coeff);                  // 'value', 2
```

## How bars are reported

The result is `{ indexPairs, pairs?, scale: 'value', coeff: 2 }`.

- **`indexPairs[k]`**: the bars of `H_k` on operation indices, `[birth, death, …]`. The class exists after operation `birth` and no longer after operation `death`; `death` is `Infinity` when the class persists after the last operation. Indices are positions in the `ops` array counting removals, from 0 (not cell ids). In no particular order.
- **`pairs[k]`**, present only when every operation has a value: the same bars on those values, each endpoint the value of its operation (copied through), `Infinity` for a class that persists after the last operation. On non-increasing values the two endpoints are swapped so that birth ≤ death, and a bar between two operations of one value (length zero) is left out.

A class can be created by an insertion or by a removal (removing a p-cell creates a (p − 1)-class), and destroyed by either; the read-back of the cone filtration covers the four interval types of the paper.

## Packed input

For long sequences, `PackedZigzag` avoids one JavaScript object per operation: `{ records: Float64Array, withValues?: boolean }`, each record `[kind, cell, dim, value, boundaryLength, ...boundary]`, `kind` 0 for an insertion and 1 for a removal (removals use `dim = 0` and no boundary). Set `withValues` when the value column supplies the monotone operation values. The engine validates the same cell-complex and value rules as object input.

```js
import { load, zigzagPersistence } from '@topolab/tda';

await load();

// The zigzag above as packed records: kind 0 inserts, 1 removes.
const records = Float64Array.of(
  0, 0, 0, 0.0, 0,
  0, 1, 0, 0.1, 0,
  0, 2, 1, 0.2, 2, 0, 1,
  1, 2, 0, 0.5, 0
);
const z = zigzagPersistence({ records, withValues: true });
console.log(Array.from(z.indexPairs[0]));       // [1, 2, 0, Infinity, 3, Infinity]
console.log(Array.from(z.pairs[0]));            // [0.1, 0.2, 0, Infinity, 0.5, Infinity]
```

Object input is limited by a 1 GiB conversion budget (five doubles per operation, at least): above it the call throws a `RangeError` with `code: 'TOO_LARGE'` (phase `'input-conversion'`) and asks for packed records. See [Limits, errors and memory](/concepts/limits-errors-memory/).

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `minPersistence` | `number` | 0 | Leave out the finite bars with `death − birth <= minPersistence`, measured in the units the bars are reported in (GUDHI's `min_persistence`); bars that persist after the last operation are always kept. When every operation has a value, the bars of `pairs` are measured on those values and `indexPairs` keeps every bar; otherwise the bars of `indexPairs` are measured in operations (a bar is at least one operation long, so `1` leaves out the bars that last one operation). A finite number `>= 0`. Default 0: nothing more is left out. |

## Checks and speed

The JSON ground-truth fixture is insert-only; insertions and removals are checked against GUDHI's C++ documentation examples, 24 Dionysus 2 sequences, and barcodes recorded from GUDHI. In the [benchmarks](/benchmarks/) (one Apple M2 Ultra, Node 24.4.0, one thread, 2026-10-20), the zigzag stage of the dynamic Rips zigzag pipeline was 1.74× faster than Dionysus's `fast_zigzag`, the fastest other engine measured, at n = 200 and at n = 1,000.

The [ladder engine](/guides/commutative-ladders/) has a zigzag implementation of its own, over GF(p), that is not exposed as a function.

API: [`zigzagPersistence`, `insertOp`, `removeOp`](/api/js/).
