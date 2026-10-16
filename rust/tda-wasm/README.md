# tda-wasm (Rust crate): the WebAssembly module

The module `@topolab/tda-wasm` ships (`dist/tda.wasm` and its glue
`dist/pkg/tda_wasm.js`): this crate, built with wasm-bindgen for
`wasm32-unknown-unknown` over the engine crates (`tda-core`, `ot-diagram`,
`musl-math`). No C++, no Emscripten, no C ABI. Until 2026-10-16 the package
shipped an Emscripten module (C++ glue in historical `src/persistent_cohomology.cpp`
over the same Rust engines through the C ABI crate `archive/cpp:rust/tda-core-c`, now
on the branch `archive/cpp`); this crate was built
and compared with it as a "shadow" until every outcome was identical, then
replaced it. Plan: `research/rust-port-2026-10/05-build-and-bindings.md`;
results: `15-wasm-bindgen-shadow.md`, `19-switch-to-bindgen.md`.

## Layout

| File | What it is |
|---|---|
| `src/api.rs`, `src/api/<family>.rs` | The logic of every binding without `JsValue`: the checks of the Embind entry point it replaced and of the C ABI under it, word for word, and the result in the same layout. Natively unit-tested. |
| `src/lib.rs`, `src/bind_geometry.rs`, `src/bind_builders.rs` | `#[wasm_bindgen]` adapters only: slices in; `Vec<T>` (a typed array) or a plain object of typed arrays out; an `api::Failure` thrown as a `RangeError` or an `Error`. Each export has the Embind name, arguments and result, so the TypeScript layer (`src/*.ts`) calls it as it called the Emscripten module. |
| `build.rs` | `version()` from `package.json`. |

Build: `scripts/build_wasm.sh` (`npm run build:wasm`): cargo (`+simd128`,
`--max-memory=2147483648`, path remapping) → `wasm-bindgen --target web` →
checked glue patches (result copies by the typed-array copy constructor; the
glue's own loaders, which read `fetch`, `Response`, `Request` and
`import.meta.url`, removed; the glue wrapped in a factory) → `wasm-opt -O3`.
Loader: `src/load.ts`.

## What is bound

The 42 entry points the Emscripten module registered: `version`,
`PreparedComplex` (constructor, `persistence`, `liveCount`, `delete`), the
builders' flat and fused forms (`ripsComplexFlat`,
`ripsComplexFromMatrixFlat`, `weightedAlphaComplexFlat`,
`weightedAlphaPipeline`, `kFoldCoverComplexFlat`, `kFoldCoverPipeline`,
`cechComplexFlat`, `cechPipeline` (dimensions 1 to 3 through the
Delaunay–Čech complex), `delaunayCechComplexFlat`,
`ellipsoidRipsComplexFlat`, `ellipsoidRipsPipeline`,
`ellipsoidCechComplexFlat`, `ellipsoidCechPipeline`, `wingComplexFlat`,
`wingPipeline`, `boxFiltrationFlat`, `boxFiltrationPipeline`,
`euclideanWitnessComplexFlat`, `coupledAlphaComplex2DFlat`,
`cubicalComplexFlat`), the drawing geometry (`computeEllipsoidGeometry`,
`computeWingGeometry`), persistence (`persistenceFlat`,
`cubicalPersistenceFlat`, `cubicalVertexPersistenceFlat`,
`ripsPersistenceFlat`, `ripsPersistenceFromDistanceMatrixFlat`,
`ripsRepresentativesFlat`, `ripsRepresentativesFromDistanceMatrixFlat`,
`zigzagPersistenceFlat`, `volumeOptimalCyclesFlat`), the diagrams
(`diagramBottleneckFlat`, `diagramWassersteinFlat`,
`persistenceLandscapeFlat`, `persistenceImageFlat`, `bettiCurveFlat`,
`bettiNumbersFlat`, `longPairsFlat`), `mapperFlat`, and the test hook
`getPersistentPairs` (not part of the package API).

### One module object per instance

wasm-bindgen's glue (`--target web`) keeps one instance in module-level
variables. `scripts/build_wasm.sh` wraps it in a factory, `__tda_create()`,
that returns `{ exports, imports(), finalize(instance, module) }`: each
`load()` instantiates the module with its own glue instance, as Embind gave
each instance its own module object, and an object kept across `unload()`
keeps working for whoever holds it (its memory goes when nothing refers to
it).

### Behaviour below the TypeScript API

- Flags are read by JavaScript truthiness, as Embind read its `bool`: they
  arrive as `JsValue` and go through `is_truthy()` (a wasm-bindgen `bool`
  would read 'x', 0.5, 2^32, {} and [] as ToInt32(x) != 0).
- A refusal is thrown by the module itself as the final `RangeError` or
  `Error`; `call()` in `src/load.ts` passes it through. A trap (a Rust panic,
  which aborts) makes `call()` drop the instance and throw an `Error`.
- `PreparedComplex`: a second `delete()` or a use after `delete()` throws
  `Error("null pointer passed to rust")` (Embind threw its `BindingError`,
  "... already deleted"); a handle that is never deleted is freed when it is
  garbage-collected, so `liveCount` can be lower than Embind's was.
  `src/prepared.ts` deletes every handle once.

## The tests

Since the switch, the oracles are the recorded fixtures (`test/fixtures/**`,
the `*_oracle` tests, `rust/*/tests/fixtures`; since 2026-10-16 also the
fixtures recorded from the C++ oracles before they moved to the branch
`archive/cpp`): `npm test` runs the whole suite on this module, including
the two raw edge corpora (`test/raw_edges.test.mjs`,
`test/raw_builders.test.mjs`) that the parity runs used, which now check
that no input traps. `cargo test -p tda-wasm` tests `api` natively; the
number spelling of its messages is checked against a recording of
tda-core-c's (`tests/fixtures/js_number.txt`) and of JavaScript's
`String(x)` (`tests/fixtures/js_number_javascript.txt`).

Before the switch, `scripts/test_wasm_bindgen.sh` (deleted with the
Emscripten build; in the git history) ran the whole suite with every call
of every entry point sent to both modules: 50,405 calls, every outcome
identical (report 19).

### libm: musl-math

Rust's `f64::exp`, `ln`, `powf` and `hypot` are the platform's libm
natively and compiler_builtins' libm on `wasm32-unknown-unknown`; the
Emscripten module linked Emscripten's musl, and the recorded fixtures carry
its bits. The engines call `rust/musl-math`, a bit-for-bit port of musl's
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
3. Recorded fixtures first (the outputs and refusals of what it replaces,
   through the public API), then the TypeScript function, then
   `test/raw_*.test.mjs` cases for the arguments the TypeScript layer never
   passes.
