---
title: Getting started (Python)
description: Install topolab-tda from PyPI, compute a first diagram, and read the conventions every function follows (names, NumPy arrays, results, errors, threads and memory).
---

## Install

```bash
pip install topolab-tda
```

The package is `topolab-tda` 0.1.0, imported as `topolab_tda`. It needs CPython 3.10 or later and NumPy 1.23 or later, its only dependency. It calls the Rust engine of the npm package `@topolab/tda` 0.4.0 through a compiled module; there is nothing to load before the first call.

| | |
|---|---|
| Wheels | one per platform, for every CPython from 3.10 on (abi3): macOS arm64 and x86-64, Linux x86-64 and aarch64 (manylinux_2_28), Windows x86-64 |
| Source distribution | pip builds it where no wheel fits; it needs a Rust toolchain, 1.85 or later |
| Tested | Python 3.10 (NumPy 1.23.5) and 3.14 (NumPy 2.5.5), on macOS arm64 |

## First computation

The twin of the [JavaScript first computation](/getting-started/#first-computation).

```python
import topolab_tda as tda

# The corners of a unit square. The four components merge as the edges
# appear at distance 1; the loop they close is created then and is filled at
# the diagonal, 2^(1/2).
points = [[0, 0], [1, 0], [1, 1], [0, 1]]
diagram = tda.rips_persistence(points, max_dim=1)

print(diagram.scale)  # edge_length
print(diagram.pairs[0].tolist())  # [[0.0, 1.0], [0.0, 1.0], [0.0, 1.0], [0.0, inf]]
print(diagram.pairs[1].tolist())  # [[1.0, 1.4142135623730951]]
```

`pairs[k]` is an `(n, 2)` float64 array of `(birth, death)` rows for the homology of dimension `k`. A death of `inf` means the class still persists at the end of the computed filtration; with a finite cutoff, it may be destroyed at a larger scale. The comment after each `print` is what it prints. Rips values are edge lengths, twice the radius of the balls (see [Filtrations and scales](/concepts/filtrations-and-scales/)).

## Names and options

Every npm function has a Python function of the same name in snake_case (`ripsPersistence` is `rips_persistence`), with the same options as keyword-only arguments, in snake_case, with the same defaults: `rips_persistence(points, max_dim=2, coeff=3)`. Option objects of the npm package (`representatives`, a line of `fibered_barcode`, the `bounds` of `persistence_image`) are dicts or the package's dataclasses. Scales are snake_case strings: `'edge_length'`, `'radius'`, `'squared_radius'`, `'squared_relaxation'`, `'epsilon'`, `'growth_radius'`, `'value'`. The guides show each example in both languages; the [API reference (Python)](/python/api/) lists every function, option and class.

The modules mirror the npm entry points:

| npm | Python |
|---|---|
| `@topolab/tda` | `topolab_tda` |
| `@topolab/tda/ladder` | `topolab_tda.ladder` |
| `@topolab/tda/experimental` | `topolab_tda.experimental` |

`load`, `unload` and `isLoaded` have no Python twin: importing the package loads its compiled module. `version()` is the package's version.

## NumPy in, NumPy out

- A point cloud is an `(n, d)` array, anything `numpy.asarray` reads as one (a list of rows), or a `PointCloud`. A distance matrix is a `DistanceMatrix`; a bare `(n, n)` array is a point cloud of `n` points in `n` dimensions.
- An image or a volume is an array in NumPy's axis order: a `height × width` image has shape `(height, width)`.
- Input is converted to float64 once.
- A complex is `Complex`: `vertices` (int32), `offsets` (uint32, CSR: simplex `i` is `vertices[offsets[i]:offsets[i + 1]]`), `filtrations` (float64) and `scale`. A function that takes a complex also takes a mapping with these three fields, each simplex's vertices in any order.
- A diagram is `Diagram`: `pairs`, a tuple with one `(n, 2)` float64 array per homology dimension, empty ones included; `scale`; `coeff`.

```python
import numpy as np
import topolab_tda as tda

rng = np.random.default_rng(0)
cloud = rng.random((50, 3))
complex = tda.rips_complex(cloud, max_edge_length=0.3, max_simplex_dim=2)
print(complex.vertices.dtype, complex.offsets.dtype, complex.filtrations.dtype)  # int32 uint32 float64

diagram = tda.persistence(complex)
print(type(diagram).__name__, len(diagram.pairs), diagram.pairs[0].shape[1])  # Diagram 3 2
```

## Results

Results are frozen dataclasses of NumPy arrays, numbers and strings, with the fields of the npm package's result objects in snake_case: `Complex`, `Diagram`, `RipsPersistence` (a diagram with `representatives`), `ZigzagPersistence`, `Vineyard`, `Presentation`, `BigradedBetti` and the others of the [API reference](/python/api/#types). They pickle whole, and nothing in them refers to native memory. `materialize` turns the arrays of a complex, of Rips representatives or of volume-optimal cycles into lists of objects, and `flatten` turns a list of simplices into a `Complex`.

The two classes of `topolab_tda.experimental`, `PreparedComplex` and `AugmentedArrangement`, are the exception: each holds native memory until its `with` block ends, `dispose()` is called, or it is collected.

## Errors

| Exception | When |
|---|---|
| `TypeError` | a value of the wrong type, an unknown option |
| `ValueError` | a value out of range, NaN where none is accepted, input the engine refuses (the message starts `invalid input:`), or an input over a documented size limit (the message starts `input too large:`); the message names the parameter |
| `MemoryError` | a request the package can tell is too large before it allocates: a size that overflows a buffer's capacity, or a list of zigzag operations whose packed copy would pass the 1 GiB conversion budget (pass a `PackedZigzag`); these are the npm package's `TOO_LARGE` refusals |
| `RuntimeError` | any other failure inside an engine, and a call on a disposed handle |

The messages are the npm package's, with the parameter names in snake_case.

```python
import topolab_tda as tda

square = [[0, 0], [1, 0], [0, 1], [1, 1]]

def error(f):
    try:
        f()
    except Exception as e:
        return f"{type(e).__name__}: {e}"

print(error(lambda: tda.rips_persistence("square")))
# TypeError: points must be a point cloud (an (n, d) array or a PointCloud), got str 'square'
print(error(lambda: tda.rips_persistence(square, max_edge_length=-1)))
# ValueError: max_edge_length must be non-negative, got -1
print(error(lambda: tda.persistence({"vertices": [0, 1], "offsets": [0, 2], "filtrations": [0]})))
# ValueError: invalid input: the complex is not closed: simplex 0 [0, 1] has the vertex 0, which is not a simplex of the complex
print(error(lambda: tda.zigzag_persistence([tda.insert_op(0, [], 0), tda.insert_op(1, [0], 1)])))
# ValueError: zigzag: operation 1 inserts the edge 1 with 1 face; an edge has two vertices
```

## Threads

Every engine call releases the GIL: while one call runs, other Python threads keep running, and calls in several threads run at the same time.

```python
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import topolab_tda as tda

clouds = [np.random.default_rng(seed).random((200, 2)) for seed in range(4)]
with ThreadPoolExecutor(max_workers=4) as pool:
    diagrams = list(pool.map(lambda c: tda.rips_persistence(c, max_dim=1), clouds))
print(len(diagrams), [d.scale for d in diagrams])  # 4 ['edge_length', 'edge_length', 'edge_length', 'edge_length']
```

## Memory

The engines allocate native memory, outside Python's allocator. A request the package can tell is too large before it allocates is a `MemoryError` (above). An allocation that the operating system refuses in the middle of a computation ends the Python process: native Rust code cannot turn that into an exception. The measured limits of the npm package ([Limits, errors and memory](/concepts/limits-errors-memory/)) come from WebAssembly's 4 GiB of memory, which the Python package does not have; the fixed input size limits, refused with messages starting `input too large:`, are the same.

## The same results as npm

The package's tests run every covered function of the npm package and of the Python package on the same inputs, generated from fixed seeds, and compare the outcomes: results value for value, every double bit for bit and every array with its dtype; refusals by class (`RangeError` → `ValueError`, `RangeError` with `code: 'TOO_LARGE'` → `MemoryError`, `Error` → `RuntimeError`, `TypeError` → `TypeError`) and, for every class but `TypeError`, by message, the npm names in snake_case.

## Next

- The [guides](/guides/alpha-complex/) show each computation in JavaScript and in Python; the language you pick is kept from page to page.
- The [API reference (Python)](/python/api/) documents every function and class from its docstring.
