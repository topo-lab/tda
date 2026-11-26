---
title: Limits, errors and memory
description: How a call fails, the TOO_LARGE capacity error and its recovery, the module's memory, and the measured largest inputs.
---

## Errors

A call fails in one of five ways, and each has its own signature:

| What happened | What is thrown | `code` |
|---|---|---|
| A bad argument: a value of the wrong type, or out of range, or an option the function does not take | `TypeError` or `RangeError`; the message names the parameter as the API calls it (`points.coords`, `maxEdgeLength`, `coeff`, `opts`), and an option the function does not take names the function and the key (`cechPersistence: unknown option "maxDim"`) | none |
| An input an engine refuses: a complex that is not closed, an operation that does not make a zigzag, a vineyard frame that is not monotone, coincident points for the k-fold cover | `RangeError` with the engine's message; where the engine names the routine that refused, the message names the API function | none |
| An input over a fixed size limit of an engine ([the limits](#fixed-limits)) | `RangeError` whose message starts with `input too large:` and says what to make smaller | none |
| **The input is too large for the module's memory** | `RangeError` with **`code: 'TOO_LARGE'`** and a `details` object ([below](#too_large-the-input-does-not-fit)) | `'TOO_LARGE'` |
| A failure inside an engine (for example an ellipsoid too thin to factor in double precision), or a call before `load()` | `Error` with the engine's message | none |

`TOO_LARGE` is the only error with a `code`; every error is a `TypeError`, a `RangeError` or an `Error`.

Every option object is checked for keys the function does not take, nested ones included (`representatives`, `bounds`); a key set to `undefined` is allowed. A key that differs from one the function takes only in case is named in the message: `ripsPersistence: unknown option "maxdim" (did you mean "maxDim"?)`. Every entry of an array of numbers must be a number: a string, `null`, `undefined`, a boolean or a hole is a `TypeError` naming the parameter and the index (`D[1] must be a number, got null`). Typed arrays made in another realm (an iframe, a `vm` context, a test runner's sandbox) are accepted as the same typed arrays of this one.

```js
import { load, pointCloud, ripsPersistence, persistence, zigzagPersistence, insertOp } from '@topolab/tda';

await load();

const square = pointCloud([[0, 0], [1, 0], [0, 1], [1, 1]]);
const error = (f) => { try { f(); } catch (e) { return `${e.name}: ${e.message}`; } };

console.log(error(() => ripsPersistence({ coords: [0, 0, 1, 0], d: 2 }))); // 'TypeError: points.coords must be a Float64Array, got an array; pointCloud(rows) builds a point cloud from one array of numbers per point'
console.log(error(() => ripsPersistence(square, { maxEdgeLength: -1 }))); // 'RangeError: maxEdgeLength must be non-negative, got -1'
console.log(error(() => persistence({ vertices: [0, 1], offsets: [0, 2], filtrations: [0] }))); // 'RangeError: invalid input: the complex is not closed: simplex 0 [0, 1] has the vertex 0, which is not a simplex of the complex'
console.log(error(() => zigzagPersistence([insertOp(0, [], 0), insertOp(1, [0], 1)]))); // 'RangeError: zigzag: operation 1 inserts the edge 1 with 1 face; an edge has two vertices'
```

A call before `load()` throws `Error('@topolab/tda is not loaded: await load() first')`.

## `TOO_LARGE`: the input does not fit

The module declares a 4 GiB maximum, but a browser or a device may grant less, and one allocation cannot exceed 2,147,483,647 bytes. When the module cannot allocate what a call needs, the call throws a `RangeError` whose `code` is `'TOO_LARGE'`. This is the expected way to learn that an input is too big: catch it, shrink the input and call again. TypeScript users can narrow it with the exported type `CapacityError`.

```ts
import { ripsPersistence, type CapacityError } from '@topolab/tda';

function isTooLarge(e: unknown): e is CapacityError {
  return e instanceof RangeError && (e as CapacityError).code === 'TOO_LARGE';
}

try {
  ripsPersistence(cloud, { maxDim: 1 }); // cloud: a very large point cloud
} catch (e) {
  if (!isTooLarge(e)) throw e;
  const { phase, requestedBytes, limitBytes, estimatedMaxInput, estimateUnit } = e.details;
  console.warn(`${e.message} (${phase}: ${requestedBytes} bytes asked, limit ${limitBytes})`);
  if (estimatedMaxInput !== undefined) console.warn(`about ${estimatedMaxInput} ${estimateUnit} should fit`);
}
// The module is still loaded: the next call needs no load().
```

Messages use binary sizes, such as `1.00 GiB requested; 1.00 GiB committed (live usage unknown) of a 4.00 GiB maximum`, or `this browser refused to grow WebAssembly memory beyond 2.00 GiB (declared maximum 4.00 GiB)`; the exact byte counts are in `details`.

### `CapacityDetails`

`e.details` says what was refused and what to try:

| Field | Meaning |
|---|---|
| `function` | the API function that failed |
| `phase` | the structure being built (`edge list`, `coboundary columns`, `Delaunay triangulation`, `filtration`, `boundary matrix` and so on); `'input-copy'`, `'output-copy'` or `'input-conversion'` for copying data in or out; `'allocator'` when the structure is not known |
| `requestedBytes` | the bytes the failed request asked for (the total buffer capacity, including on realloc); 2,147,483,648, a lower bound, when the message says `at least` ([below](#checked-capacity-overflow)) |
| `memoryBytes`, `committedBytes` | the WebAssembly memory committed when it failed; it includes free allocator space, so it is not the bytes in use |
| `inUseBytes` | always `null`: the bytes in use are not known |
| `limitBytes` | the ceiling that applied: the memory size the host reached, the module maximum, the single-allocation ceiling, or the budget for a JavaScript conversion buffer |
| `declaredMaxBytes`, `allocationLimitBytes` | the module's maximum (4 GiB), even when the host refused earlier, and the single-allocation ceiling (2,147,483,647 bytes) |
| `input`, `parameters` | the sizes and parameters of the call that failed |
| `estimatedMaxInput`, `estimatedInputShape`, `estimateUnit`, `estimateMethod` | when present: a rounded-down estimate of the largest input of the same kind that should fit in a fresh instance, and how it was derived. An estimate, not a guarantee, and absent where no whole-input estimate can be derived (the method field then gives the reason) |
| `capacityEstimate`, `capacityReference` | a single-buffer ceiling, and the measured success the estimate was checked against |
| `capacityOverflow` | `true` when a size computation overflowed before any allocation was tried |

Other fields (`alignment`, `elements`, `elementBytes`, `hostConversionBudgetBytes`, and the diagnostics `functionId`, `phaseId`, `recoveryMilliseconds`) are for bug reports and may change; `functionId`, `phaseId`, `recoveryMilliseconds` and `inUseBytes` are not part of the stable API.

When a recorded refusal happens below the declared maximum and the request still fits the remaining declared address space, `limitBytes` is the memory size reached and `declaredMaxBytes` remains the module maximum; estimates use the reached size. Reached pages are an observed retry budget, not an exact permanent host ceiling.

### Fit estimates

An estimate describes retrying in a fresh instance, with retained handles discarded and every other parameter unchanged except the estimated size. It is not an admission check or a promise for arbitrary data. Whole-input estimates exist where the storage has a growth law: `ripsPersistence` on points or a dense matrix with an infinite cutoff, `maxDim` at most 1 and `coeff` 2; `ripsComplex` with an infinite cutoff; `cubicalComplex` and `cubicalPersistence` in 1 to 3 dimensions; `diagramWasserstein`; `persistenceLandscape`; `persistenceImage`. They are omitted, with the reason in `estimateMethod`, where the working set depends on the data: finite-threshold Rips, Rips representatives and higher-dimensional Rips persistence; the alpha, Delaunay–Čech, Čech, coupled alpha, k-fold, witness, ellipsoid, wing and box builders; `persistence`, `prepareComplex` and `volumeOptimalCycles`; `zigzagPersistence`; `bettiNumbers` and `bettiCurve`; the ladder functions.

### Recovery

The instance that ran out of memory is replaced before the error is thrown, from the already compiled `WebAssembly.Module`, without fetching or compiling it again. The next call works without `load()`; results returned earlier stay valid; handles returned by `prepareComplex` are no longer valid. The ladder module behaves the same way. To retry, use a smaller input (fewer points, a coarser image, a smaller `maxEdgeLength`, `maxRadius` or `maxSimplexDim`) or the size in `estimatedMaxInput`.

Input-copy reservations and checked result-copy failures can throw the same error without replacing the instance.

### Checked capacity overflow

Large up-front reservations, repeated buffers, resizes and known-length collections check their byte count before the allocation is attempted, with wide arithmetic before any multiplication or narrowing. Such a refusal reports `TOO_LARGE` with `details.capacityOverflow: true` and the single-allocation ceiling of 2,147,483,647 bytes as `limitBytes` (or a lower declared module maximum), through the same recovery. The checked ceiling describes one buffer, not the whole live working set.

A buffer that grows past that ceiling where the package does not check its growth is refused by Rust's standard library before any allocation, without its size. A panic hook in the main and ladder modules records it, and it is reported the same way, with `details.capacityOverflow: true` and `requestedBytes` 2,147,483,648, the smallest size refused; the message says `at least 2.00 GiB requested`.

### Not covered

`TOO_LARGE` cannot help when the operating system kills the process, when the JavaScript heap runs out while you build a very large input (build large inputs as typed arrays, not as arrays of objects), when the browser terminates the page, or when the replacement instance cannot be allocated. A trap with no allocation record is an `Error` whose `cause` is the original `WebAssembly.RuntimeError`, thrown after recovery.

`zigzagPersistence` also accepts a packed form, `{ records: Float64Array, withValues?: boolean }`, which avoids building one object per operation; the object form refuses with `TOO_LARGE` (phase `'input-conversion'`) when even its lower bound exceeds a 1 GiB JavaScript conversion budget. See [Zigzag persistence](/guides/zigzag-persistence/).

## Memory

The main and ladder modules declare a **4 GiB** maximum (65,536 WebAssembly pages). A declared maximum is an address-space bound, not a promise that a browser or device can supply it. iOS 27.1 Simulator Safari loads the module and runs small calls; in the million-point 3D alpha check it refuses growth after reaching 2,581,528,576 bytes (2.40 GiB): `TOO_LARGE` reports that reached size and the next small call works. Physical iOS devices have not been measured. The single-allocation ceiling remains 2,147,483,647 bytes.

- Every result is a copy made when the call returns: typed arrays that own no WebAssembly memory. Nothing needs to be freed, and the root and `/ladder` entry points return no handles. The one exception is the experimental `prepareComplex`, whose handle holds a native snapshot until `dispose()` or `unload()` (see [Prepared complexes](/guides/prepared-complexes/)).
- Inside a call, every argument is copied in, every result copied out, and what the engine allocated is freed.
- WebAssembly memory grows on demand and never shrinks. `unload()` drops the module so that the whole memory can be reclaimed once nothing else refers to it; results already returned stay valid, and the functions that need the module throw until `load()` is called again.

A worker keeps the page responsive while a long call runs; it does not increase the memory available to WebAssembly (see [Threads and workers](/concepts/threads-and-workers/)).

## Input size limits

These are measured largest successful calls, not guaranteed limits. They were measured on 2026-10-19 with the 4 GiB maximum, in Node v24.4.0, Chrome for Testing and Playwright WebKit on an Apple M2 Ultra (macOS arm64): starting at each previous largest success and doubling to the first stop, with fresh processes, the same inputs and parameters, and a 60-second budget per call (300 seconds for setup). One-minute load readings below 18 gated each attempt. Rips cocycles, the diagram distances and the native column keep the measurements of 2026-10-17. The native column is the Rust engine built natively, for comparison. Cubical size is the side length; diagram-distance size is pairs per diagram.

| Workload and parameters | Node 24 | Chrome | WebKit | Native Rust |
|---|---:|---:|---:|---:|
| `ripsPersistence`, points uniform in the unit cube [0,1]³, maxDim 1, maxEdgeLength omitted (Infinity), coeff 2 | 8192 | 8192 | 8192 | 16384 |
| `ripsPersistence`, dense Euclidean distance matrix of a uniform unit-cube cloud, maxDim 1, maxEdgeLength omitted, coeff 2 | 8192 | 8192 | 8192 | 8192 |
| `ripsPersistence`, unit cube, maxDim 1, maxEdgeLength omitted, coeff 2, representatives `{ kind: 'cocycles' }` (dims 0 and 1) | 4096 | 4096 | 4096 | 4096 |
| `alphaPersistence`, unweighted, points (x, y, 0) with (x, y) uniform in the unit square, no cutoff, coeff 2 | 4194304 | 4194304 | 4194304 | 10000000 |
| `alphaPersistence`, weights uniform in [0, 0.01), points (x, y, 0), no cutoff, coeff 2 | 16777216 | 16777216 | 16777216 | 10000000 |
| `alphaPersistence`, unweighted, points uniform in the unit cube, no cutoff, coeff 2 | 1048576 | 1048576 | 1048576 | 2097152 |
| `alphaPersistence`, weights uniform in [0, 0.01), points uniform in the unit cube, no cutoff, coeff 2 | 8388608 | 8388608 | 8388608 | 10000000 |
| `cechPersistence`, points uniform in the unit square, maxRadius Infinity, maxSimplexDim 1, coeff 2 (in dimension 2, the Delaunay–Čech persistence) | 4194304 | 4194304 | 4194304 | 10000000 |
| `cechPersistence`, points uniform in the unit cube, maxRadius Infinity, maxSimplexDim 3, coeff 2 (in dimension 3, the Delaunay–Čech persistence of the whole triangulation) | 1048576 | 1048576 | 1048576 | 2097152 |
| `kFoldCoverPersistence`, points uniform in the unit cube, k 2, maxSquaredRadius omitted (Infinity), maxSimplexDim 2, coeff 2 | 65536 | 65536 | 65536 | 131072 |
| `cubicalPersistence`, construction `'T'`, values uniform in [0,1], shape [side, side] | 8192 | 8192 | 8192 | 16384 |
| `cubicalPersistence`, construction `'T'`, values uniform in [0,1], shape [side, side, side] | 256 | 256 | 256 | 256 |
| `witnessComplex`, witnesses uniform in the unit cube, landmarks max(4, min(n, round(√n))), maxSquaredRelaxation 0.05, maxSimplexDim 1 | 1048576 | 1048576 | 1048576 | 1048576 |
| `zigzagPersistence`, a path on n vertices: insert the vertices, insert the n − 1 edges, remove the edges in reverse, remove the vertices in reverse; every operation's value is its index. Size is n | 4194304 | 4194304 | 4194304 | 10000000 |
| `volumeOptimalCycles`, dim 2, the longest finite H2 pair of the unweighted 3D alpha complex of a unit-cube cloud (building the complex is setup). Size is the number of points | 1048576 | 1048576 | 1048576 | 2097152 |
| `diagramBottleneck` of two diagrams of n finite pairs each, birth uniform in [0,1], death = birth + 0.05 + 0.95 · uniform | 16384 | 16384 | 16384 | 32768 |
| `diagramWasserstein` of the same generator, order 2, internalP omitted (Infinity) | 2048 | 2048 | 2048 | 2048 |

The next tested size and why it stopped:

| Workload | Node | Chrome | WebKit | Native |
|---|---|---|---|---|
| Rips points | 16384 `TOO_LARGE` | 16384 `TOO_LARGE` | 16384 `TOO_LARGE` | 32768 timeout at 60 s |
| Rips dense distance matrix | 16384 `TOO_LARGE` | 16384 `TOO_LARGE` | 16384 `TOO_LARGE` | 16384 timeout at 60 s |
| Rips cocycles | 8192 refusal: dimension 1 cohomology exceeded 256 MiB | same | same | same |
| Alpha 2D unweighted | 8388608 timeout at 60 s | 8388608 timeout at 60 s | 8388608 timeout at 60 s | ceiling 10000000; returned |
| Alpha 2D weighted | 33554432 `TOO_LARGE` | 33554432 `TOO_LARGE` | 33554432 `TOO_LARGE` | ceiling 10000000; returned |
| Alpha 3D unweighted | 2097152 `TOO_LARGE` | 2097152 `TOO_LARGE` | 2097152 `TOO_LARGE` | 4194304 timeout at 60 s |
| Alpha 3D weighted | 16777216 `TOO_LARGE` | 16777216 `TOO_LARGE` | 16777216 `TOO_LARGE` | ceiling 10000000; returned |
| Čech 2D | 8388608 `TOO_LARGE` | 8388608 `TOO_LARGE` | 8388608 `TOO_LARGE` | ceiling 10000000; returned |
| Čech 3D | 2097152 `TOO_LARGE` | 2097152 `TOO_LARGE` | 2097152 `TOO_LARGE` | 4194304 timeout at 60 s |
| k-fold cover | 131072 timeout at 60 s | 131072 timeout at 60 s | 131072 timeout at 60 s | 262144 timeout at 60 s |
| Cubical 2D | 16384 `TOO_LARGE` | 16384 `TOO_LARGE` | 16384 `TOO_LARGE` | 32768 timeout at 60 s |
| Cubical 3D | 512 `TOO_LARGE` | 512 `TOO_LARGE` | 512 `TOO_LARGE` | 512 timeout at 60 s |
| Witness complex | 2097152 timeout at 60 s | 2097152 timeout at 60 s | 2097152 timeout at 60 s | 2097152 timeout at 60 s |
| Zigzag | 8388608 JavaScript heap exhausted (process abort) | 8388608 `TOO_LARGE` | 8388608 `TOO_LARGE` | ceiling 10000000; returned |
| Volume-optimal cycles | 2097152 `TOO_LARGE` during setup | 2097152 `TOO_LARGE` during setup | 2097152 `TOO_LARGE` during setup | 4194304 timeout at 60 s |
| Diagram bottleneck | 32768 timeout at 60 s | 32768 timeout at 60 s | 32768 timeout at 60 s | 65536 timeout at 60 s |
| Diagram Wasserstein | 4096 refusal: cost entries exceed the 16,777,216-entry budget | same | same | same |

At 16,777,216 weighted 3D alpha points, all three runtimes refuse with `TOO_LARGE` (the 3,758,096,384-byte Delaunay cell buffer, a checked capacity overflow). At 8,388,608 zigzag vertices given as objects, Node exhausts its default JavaScript heap and aborts the process; Chrome and WebKit reach a `TOO_LARGE` refusal, and the packed-record form refuses with `TOO_LARGE` in all three. Host termination is outside the recovery contract. Node's witness result at 1,048,576 points took 58.6 seconds.

## Fixed limits

Beyond memory, some engines have fixed limits. An input over one is refused with a `RangeError` whose message starts with `input too large:` (or, for an argument, names it), before the engine runs out of memory or time. Each guide gives the limits of its functions.

| Function | Limit | What to change |
|---|---|---|
| `ripsPersistence` | `maxDim` at most 9 | a smaller `maxDim` |
| `ripsPersistence` | a simplex of dimension `maxDim + 1` is keyed by the 32-bit colex index of its vertices off its longest edge, so C(n, `maxDim`) must be below 2^32 for n points: at most 92,682 points at `maxDim` 2, 2,954 at 3, 568 at 4, 222 at 5, 123 at 6, 83 at 7, 63 at 8 and 52 at 9 (when the filtration has an edge) | fewer points or a smaller `maxDim` |
| `ripsPersistence` with `representatives` | a working column of 256 MiB: past it, cocycles are refused and cycles are computed on the collapsed filtration | a `maxEdgeLength` below the enclosing radius, or fewer points |
| `ripsComplex`, `ripsVineyard`, `witnessComplex`, `cechComplex` (and `cechPersistence` above dimension 3), `ellipsoidCechComplex`, `ellipsoidCechPersistence`, the flag complexes and a complex given to `persistence` | 2^25 (33,554,432) simplices; `witnessComplex` with a relaxation of at least twice the squared diagonal of the points' bounding box (which witnesses every set of landmarks, `Infinity` included) is refused at once when its whole skeleton is larger, and so is `ellipsoidCechComplex` without `maxRadius`, or with one that the centroid of the points reaches from every ellipsoid (its complex is then every set of at most `maxSimplexDim` + 1 points) | a smaller cutoff or `maxSimplexDim`, fewer landmarks |
| `cubicalComplex`, `cubicalPersistence` | at most 16 axes, and the T-construction complex, ∏ (2 · `shape[i]` + 1) cells, below 2^32 | a smaller image or volume |
| `cubicalVineyard` | the T-construction complex below 2^31 cells | smaller images |
| `coupledAlphaComplex` | at most 24 points | |
| `ellipsoidCechComplex`, `ellipsoidCechPersistence` | `maxSimplexDim` at most 15 | |
| `boxFiltration`, `boxFiltrationPersistence`, with `boxes` `true` or `false` (the build holds every box at every step) | (`numSteps` + 1) · n · 2d box coordinates below 2^28 | a larger `stepSize` or a smaller `maxSteps` |
| `persistenceLandscape`, `persistenceImage` | at most 2^27 values | fewer layers or grid points, a smaller resolution |
| `diagramWasserstein` | at most 16,777,216 entries of the dense cost matrix (about 4,096 finite points per side) | smaller diagrams, or `diagramBottleneck` |
| `@topolab/tda/ladder` | `dim` at most 61, a simplex at most 64 vertices, `decomposeCL4` at most CL(4); `intervalApproximation` holds C(n + 3, 4) + n(n + 1) intervals and runs n(n + 1)/2 zigzag computations, so a long ladder ends in `TOO_LARGE` | a shorter ladder |

Memory can run out below these limits, and the call then ends in `TOO_LARGE`, as above. The full Čech complex keeps, for each simplex below its top dimension, the smallest ball enclosing it (13 numbers per simplex in the plane), which its cofaces read: in the plane with `maxSimplexDim` 3, the balls of the triangles of 467 points outgrow one 2 GiB buffer. The vineyards keep the decomposition D = RU, and U records every column addition of the reduction at time 0, which on tied or evenly spread values can outnumber the simplices many times: the vineyard of two constant 1500 × 1500 images (9 million cells) and the Rips vineyard of two 300-point planar clouds at `maxDim` 1 (4.5 million simplices) end in `TOO_LARGE` while building the boundary matrix. See [Vineyards](/guides/vineyards/#cost-and-checks).

The Rips, witness, ellipsoid and Rips-thinning builders compute distances from squared coordinate differences in double precision: a cloud with two points whose squared distance, computed so, overflows (points about 1.3e154 apart) is refused with a `RangeError` that names the two points and says to rescale the cloud. No other cloud is refused: the pairs are checked only when the squared diagonal of the bounding box overflows, which every overflowing pair needs. The Čech, Delaunay–Čech, alpha and k-fold builders keep accepting such clouds.
