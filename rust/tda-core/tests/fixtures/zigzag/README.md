# Zigzag fixtures: the C++ engine's bars

`cases.txt` holds what the C++ zigzag engine of the module (the FastZigzag
conversion of `archive/cpp:test/native/zigzag_fast.hpp`, reduced by the C++ reducer of
`archive/cpp:test/native/twist_persistence.hpp`, behind `zigzagPersistenceFlat` in
historical `src/persistent_cohomology.cpp`) returned, for `rust/tda-core/tests/zigzag.rs`,
which checks that the Rust port (`tda_core::zigzag`) gives the same bars in
the same order, the same values bit for bit and the same error texts.

## Contents

210 cases, 404 KB:

- 102 calls of the public API of @topolab/tda-wasm 0.3 (`zigzagPersistence`)
  that return bars: GUDHI's two documented examples, one zigzag per
  interval type of the read-back rule, a cell that comes back, ids at both
  ends of the 32-bit range, a square 2-cell, the 20- and 300-sphere with two
  cells per dimension built up and taken down (a cone of dimension 301),
  sliding-window, oscillating and insert-only Rips zigzags of jittered
  circles, and 40 random zigzags of random flag complexes and of random
  cell complexes (squares on 4-cycles, tetrahedra), with random ids and
  boundaries in random order. A zigzag with values is recorded twice:
  without its values (the `indexPairs` path) and with them; the values are
  non-decreasing with ties, non-increasing, signed zeros, infinities at both
  ends, and values near 1e300.
- 45 refusals through the API: every way an operation sequence is not a
  zigzag of cell complexes, in the C++'s order of checks, including which
  coface a refused removal names (the C++ keeps looking past a coface with
  a negative id), and every way the values are refused (a NaN, a change of
  direction, with the values spelled as `std::to_string` spells a double:
  ties to even, signed zeros, infinities, every digit of 1e300).
- 63 calls of the module's raw export with flat records the API never
  writes (60 refused, 3 accepted): records cut short, fields that are not
  32-bit integers (NaN, infinities, fractions, values past the 32-bit
  range), op_type out of range, negative dimensions, and the records it
  accepts as they are (the 32-bit ends, `-0` fields, a removal's dimension
  and boundary ignored).

Per case: the records (`records`, as `zigzagPersistence` writes them: a
removal has dimension 0 and no boundary, an operation without a value has
value 0), whether values were asked for (`call index` or `call values`), and
either the raw export's output in its own order (`indices`
[dimension, birth, death (-1: essential)] per bar and, for a values call,
`values` [dimension, birth, death] per bar) or the error (`error <class>
<message>`, as the package throws it). For an API case also the API's own
result, one `api index <d>` (`indexPairs`, Infinity for an essential bar) or
`api values <d>` (`pairs`) line per dimension; the generator checks that it
is the raw output split by dimension, and that the API and the raw export
refuse with the same text. Values that must survive bit for bit are the
shortest decimal that reads back to the same double, with `inf`, `-inf`,
`-0` and `nan` spelled out.

## Provenance

Recorded on 2026-10-11 by

```bash
npm ci && npm run build:wasm && npm run build:ts   # BUILD_MODE=release
node rust/tda-core/tests/fixtures/zigzag/generate.mjs dist \
  "tda-wasm 333ecb76 (main), npm run build:wasm (release) && npm run build:ts"
```

from a build of tda-wasm at commit `333ecb76a2163b74e08c12374d8f68de92ec586b`
(main after the Rust reducer, PR #25; the zigzag engine and the C++ reducer
it reduces with as they are there) with Emscripten 4.0.15, rustc 1.98.1 and
Node v24.4.0. The same lines head `cases.txt`. Every input comes from a
seeded generator: a second run on the same build wrote the same bytes.
Regenerate only from the generator, and only against a build of the C++
engine (main at `333ecb76`: since 2026-10-11 the module runs the Rust port,
and the C++ engine and reducer were `archive/cpp:test/native/zigzag_fast.hpp` and
`archive/cpp:test/native/twist_persistence.hpp`, outside the module; since 2026-10-16
they are on the branch `archive/cpp`, as `archive/cpp:test/native/…`).
