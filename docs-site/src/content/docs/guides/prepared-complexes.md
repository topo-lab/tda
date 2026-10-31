---
title: Prepared complexes
description: prepareComplex from @topolab/tda-wasm/experimental keeps a validated complex in the module's memory for repeated persistence queries over other fields or cutoffs.
---

:::caution[Experimental]
`@topolab/tda-wasm/experimental` holds the APIs that may change or go away in any release and that leave the plain-data contract of the root entry point. Today it holds only `prepareComplex`, whose handle owns memory inside WebAssembly.
:::

## What it does

`prepareComplex(complex)` makes the checks `persistence` makes, copies the complex into the module's memory, and puts it in the documented order with its facets, once. Each `persistence({ coeff, minPersistence })` on the handle then runs only the reduction and returns the same arrays, in the same order, as `persistence(complex, opts)` of the complex as it was when prepared. A complex that `persistence` refuses, `prepareComplex` refuses with the same error, and no handle is created.

It uses the module the root's `load()` loaded. The root entry point is unchanged and keeps no state: `persistence(complex)` caches neither a caller's object nor a result.

## Example

```js
import { load, flatten } from '@topolab/tda-wasm';
import { prepareComplex } from '@topolab/tda-wasm/experimental';

await load();

// A hollow triangle: three vertices at 0, edges at 1, 2 and 3.
const complex = flatten([
  { vertices: [0], filtration: 0 }, { vertices: [1], filtration: 0 }, { vertices: [2], filtration: 0 },
  { vertices: [0, 1], filtration: 1 }, { vertices: [1, 2], filtration: 2 }, { vertices: [0, 2], filtration: 3 }
]);
const prepared = prepareComplex(complex);
try {
  console.log(prepared.size, prepared.scale);               // 6, 'value'
  console.log(prepared.persistence().pairs[1]);             // [3, Infinity]
  console.log(prepared.persistence({ coeff: 3 }).coeff);    // 3
  console.log(prepared.persistence({ minPersistence: 1.5 }).pairs[0]); // [0, 2, 0, Infinity]
} finally {
  prepared.dispose();
}
console.log(prepared.disposed);                             // true
```

A typed array in a comment is written as an array.

## The handle

`PreparedComplex` is a frozen object:

| Member | Meaning |
|---|---|
| `size` | The number of simplices of the snapshot. |
| `scale` | The scale of the snapshot's values, copied from the input (`'value'` when it had none). |
| `disposed` | `true` once `dispose()` or `unload()` has released the native snapshot. |
| `persistence(opts?)` | The persistence diagram of the snapshot. Every call runs the reduction; no diagram is cached. Takes the options of `persistence` (`coeff`, `minPersistence`); a bad option throws as `persistence` does (`TypeError` or `RangeError`). Throws an `Error` once the handle is disposed. |
| `dispose()` | Releases the native snapshot. Idempotent: a second call does nothing. |

## Lifetime and ownership

The handle is the one object in the package that owns native memory.

- **The snapshot is a copy.** Changing the input arrays afterwards does not change it; a changed topology or filtration needs a new handle.
- **Diagrams are plain copies.** Every diagram is independent of the handle, stays valid after `dispose()` and `unload()`, and can be sent through `postMessage`.
- **The handle stays in its thread.** It belongs to the module instance (one per thread) that made it and cannot be transferred or cloned. Another worker prepares its own snapshot from the plain complex. See [Threads and workers](/concepts/threads-and-workers/).
- **Dispose each handle.** Until `dispose()`, the handle is held by the module's cleanup list, so dropping the last reference does not free it before `unload()`.
- **`unload()` disposes every outstanding handle**, and a later `load()` never revives one. So does a trap of the module (a call that runs out of memory), which replaces its instance.
- **Memory does not shrink.** Disposal frees the native allocations, but the wasm linear memory keeps its high-water mark until the module is unloaded and collected. See [Limits, errors and memory](/concepts/limits-errors-memory/).

## When it pays

Preparing and disposing cost a little less than one ordinary call, so a handle pays from the second query on the same complex. On one quiet Apple M2 Ultra (Node 24.4.0, 11 alternating rounds, 2026-10-14), on a 219-cell and a 59,660-cell complex:

| | 219 cells | 59,660 cells |
|---|---:|---:|
| Preparation and disposal | 24.9 µs | 7.22 ms |
| One `persistence` call | 32.4 µs | 9.36 ms |
| One reused query | 8.5 µs | 2.17 ms |
| Two queries with preparation and disposal, against two `persistence` calls | 1.5× faster | 1.6× faster |
| Five queries, likewise | 2.4× faster | 2.6× faster |

This compares the package with itself, not with another library, in an in-repository measurement.

## What may change

Being experimental, the entry point, its options, its result shape or its existence can change in any release; the package's `CHANGELOG.md` lists every change that affects a caller.

API: [`@topolab/tda-wasm/experimental`](/api/js/).
