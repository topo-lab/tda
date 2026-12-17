# tda-wasm (Rust crate): the WebAssembly module

The module `@topolab/tda` ships (`dist/tda.wasm` and its glue
`dist/pkg/tda_wasm.js`): this crate, built with wasm-bindgen for
`wasm32-unknown-unknown` over the engine crates (`topolab-tda` in `tda-core`, and
`musl-math`).

## Layout

| File | What it is |
|---|---|
| `src/api.rs`, `src/api/<family>.rs` | The logic of every binding without `JsValue`: the argument checks and the result layout. Natively unit-tested. |
| `src/lib.rs`, `src/bind_geometry.rs`, `src/bind_builders.rs` | `#[wasm_bindgen]` adapters only: slices in; `Vec<T>` (a typed array) or a plain object of typed arrays out; an `api::Failure` thrown as a `RangeError` or an `Error`. |
| `build.rs` | `version()` from `package.json`. |

Build: `scripts/build_wasm.sh` (`npm run build:wasm`): cargo (`+simd128`,
`--max-memory=4294967296`, path remapping) → `wasm-bindgen --target web` →
checked glue patches (result copies by the typed-array copy constructor; the
glue's own loaders, which read `fetch`, `Response`, `Request` and
`import.meta.url`, removed; the glue wrapped in a factory) → `wasm-opt -O3`.
Loader: `src/load.ts`.

## What is bound

The 42 entry points: `version`,
`PreparedComplex` (constructor, `persistence`, `liveCount`, `delete`), the
builders' flat and fused forms (`ripsComplexFlat`,
`ripsComplexFromMatrixFlat`, `weightedAlphaComplexFlat`,
`weightedAlphaPipeline`, `orderKDelaunayMosaicFlat`, `orderKDelaunayMosaicPipeline`,
`cechComplexFlat`, `cechPipeline` (dimensions 1 to 3 through the
Delaunay–Čech complex), `delaunayCechComplexFlat`,
`ripsTypeEllipsoidComplexFlat`, `ripsTypeEllipsoidPipeline`,
`ellipsoidalCechComplexFlat`, `ellipsoidalCechPipeline`, `wingComplexFlat`,
`wingPipeline`, `boxFiltrationFlat`, `boxFiltrationPipeline`,
`euclideanWitnessComplexFlat`, `chromaticAlphaComplexFlat`,
`cubicalComplexFlat`), the drawing geometry (`computeEllipsoidGeometry`,
`computeWingGeometry`), persistence (`persistenceFlat`,
`cubicalPersistenceFlat`, `cubicalVertexPersistenceFlat`,
`ripsPersistenceFlat`, `ripsPersistenceFromDistanceMatrixFlat`,
`ripsRepresentativesFlat`, `ripsRepresentativesFromDistanceMatrixFlat`,
`zigzagPersistenceFlat`, `volumeOptimalCyclesFlat`), the diagrams
(`diagramBottleneckFlat`, `diagramWassersteinFlat`,
`persistenceLandscapeFlat`, `persistenceImageFlat`, `bettiCurveFlat`,
`bettiNumbersFlat`, `longPairsFlat`), and the test hook
`getPersistentPairs` (not part of the package API).

### One module object per instance

wasm-bindgen's glue (`--target web`) keeps one instance in module-level
variables. `scripts/build_wasm.sh` wraps it in a factory, `__tda_create()`,
that returns `{ exports, imports(), finalize(instance, module) }`: each
`load()` instantiates the module with its own glue instance, and an object kept across `unload()`
keeps working for whoever holds it (its memory goes when nothing refers to
it).

### Behaviour below the TypeScript API

- Flags are read by JavaScript truthiness: they
  arrive as `JsValue` and go through `is_truthy()` (a wasm-bindgen `bool`
  would read 'x', 0.5, 2^32, {} and [] as ToInt32(x) != 0).
- A refusal is thrown by the module itself as the final `RangeError` or
  `Error`; `call()` in `src/load.ts` passes it through. A trap (a Rust panic,
  which aborts) makes `call()` drop the instance and throw an `Error`.
- `PreparedComplex`: a second `delete()` or a use after `delete()` throws
  `Error("null pointer passed to rust")`; a handle that is never deleted is freed when it is
  garbage-collected.
  `src/prepared.ts` deletes every handle once.

## The tests

The oracles are the recorded fixtures (`test/fixtures/**`, the `*_oracle`
tests, `rust/*/tests/fixtures`): `npm test` runs the whole suite on this
module, including the two raw edge corpora (`test/raw_edges.test.mjs`,
`test/raw_builders.test.mjs`), which check that no input traps.
`cargo test -p tda-wasm` tests `api` natively.

### libm: musl-math

Rust's `f64::exp`, `ln`, `powf` and `hypot` are the platform's libm
natively and compiler_builtins' libm on `wasm32-unknown-unknown`; the
recorded fixtures carry musl's bits. The engines call `rust/musl-math`, a bit-for-bit port of musl's
`exp`, `log`, `pow` and `hypot` (checked against musl's recorded results by
`rust/musl-math-oracle`, natively and on `wasm32-unknown-unknown`).
`rust/musl-math-oracle/tests/no_platform_libm.rs` fails if the shipped Rust
calls `exp`, `ln`, `log`, `powf`, `hypot`, `cbrt`, `exp2`, `log2` or `cosh`
of `f64` again; `sin`, `cos`, `tan`, `atan2` and the other functions measured
gave musl's bits on `wasm32-unknown-unknown`.

## Adding a binding

1. `src/api/<family>.rs` (one `pub mod <family>;` line in `api.rs`): a
   function that checks its arguments and returns `Out<T>`, with
   `status(e)` for an engine error shown with its prefix ("invalid input: "
   / "input too large: "), `payload(e)` for the engine's text alone, and
   `Failure::range` / `Failure::error` for the `RangeError` / `Error`
   classes. Native unit tests beside it.
2. `src/bind_<family>.rs`: the `#[wasm_bindgen(js_name = ...)]` adapter,
   returning `Vec<T>` for one typed array or `object(&[...])` for several.
3. Recorded fixtures first, then the TypeScript function, then
   `test/raw_*.test.mjs` cases for the arguments the TypeScript layer never
   passes.
