# tda-wasm (Rust crate): the wasm-bindgen shadow module

`@topolab/tda-wasm` ships one Emscripten module (`dist/tda.wasm`: the C++ in
`src/` plus the Rust engines through the C ABI in `rust/tda-core-c`). This
crate is the module that replaces it once no C++ is left: the same functions,
built with wasm-bindgen for `wasm32-unknown-unknown`, no Emscripten, no C++,
no C ABI. Until then it is a **shadow**: built and tested in CI on every pull
request, never shipped (`package.json` `files` does not list its output).
Plan: `research/rust-port-2026-10/05-build-and-bindings.md` (option
"A + shadow"); first results: `15-wasm-bindgen-shadow.md`.

## Layout

| File | What it is |
|---|---|
| `src/api.rs` | The logic of every binding without `JsValue`: the checks of the Embind entry point in `src/persistent_cohomology.cpp` and of the C ABI under it, word for word, and the result in the same layout. Natively unit-tested. |
| `src/lib.rs` | `#[wasm_bindgen]` adapters only: slices in; `Vec<T>` (a typed array) or a plain object of typed arrays out; an `api::Failure` thrown as a `RangeError` or an `Error`. Each export has the Embind name, arguments and result, so the TypeScript layer calls either module unchanged. |
| `build.rs` | `version()` from `package.json`. |
| `js/load.ts` | `src/load.ts` for the shadow (`dist-bindgen/load.js`). |
| `js/parity-load.ts` | `src/load.ts` for the parity build (`dist-parity/load.js`): every call of a bound function runs on both modules and the outcomes are compared. |
| `js/parity_report.mjs` | Adds up the parity records; the gate. |

Scripts: `scripts/build_wasm_bindgen.sh` (`npm run build:bindgen`, after
`build:wasm` and `build:ladder`) builds `dist-bindgen/` and `dist-parity/`;
`scripts/test_wasm_bindgen.sh` (`npm run test:bindgen`) runs the two test
runs below. The scope is `test/bindgen-scope.json`.

## What is bound (2026-10-15)

Every Embind function whose computation is Rust end to end on main
`24595652`: `version`, `ripsComplexFlat`, `ripsComplexFromMatrixFlat`,
`cubicalComplexFlat`, `persistenceFlat`, `PreparedComplex` (constructor,
`persistence`, `liveCount`, `delete`), `cubicalPersistenceFlat`,
`cubicalVertexPersistenceFlat`, `ripsPersistenceFlat`,
`ripsPersistenceFromDistanceMatrixFlat`, `ripsRepresentativesFlat`,
`ripsRepresentativesFromDistanceMatrixFlat`, `zigzagPersistenceFlat`,
`volumeOptimalCyclesFlat`, `diagramBottleneckFlat`, `diagramWassersteinFlat`,
`persistenceLandscapeFlat`, `persistenceImageFlat`, `bettiCurveFlat`,
`bettiNumbersFlat`, `longPairsFlat`, `mapperFlat`; and since main
`ba12c998` (PR #38) `cechComplexFlat`, `euclideanWitnessComplexFlat` and
`cechPipeline` for points in dimension 0 or 4 and above (`src/api/geometry.rs`,
`src/bind_geometry.rs`); since `71407982` (PR #40) `coupledAlphaComplex2DFlat`
(`src/api/coupled_alpha.rs`).

Partly bound: `cechPipeline` for points in dimension 1 to 3 goes to the C++
Delaunay–Čech builder in the shipped module; the shadow declines those calls
with an `Error` starting "@topolab/tda-wasm: not in the wasm-bindgen shadow
module" (`api::NOT_IN_SHADOW`), and the scope's `partial` lists the function.

Not bound: the builders C++ still computes (alpha, Delaunay–Čech, k-fold
cover, ellipsoid, wing, box and their `*Pipeline` forms,
`computeEllipsoidGeometry`, `computeWingGeometry`);
`getPersistentPairs` (a test hook taking Embind vectors; replaced at the
switch by Rust tests on the same recorded inputs); `getCoverageProfile`
(coverage builds only).

Known gaps against Embind, all below the TypeScript API:

- Flags (Embind `bool`) are read by JavaScript truthiness, as Embind reads
  them: they arrive as `JsValue` and go through `is_truthy()` (a
  wasm-bindgen `bool` would read 'x', 0.5, 2^32, {} and [] as ToInt32(x) != 0).
- `PreparedComplex`: a second `delete()` or a use after `delete()` throws
  `Error("null pointer passed to rust")` where Embind throws its
  `BindingError` ("... already deleted"); wasm-bindgen also frees a handle
  that is never deleted when it is garbage-collected, so `liveCount` can be
  lower than Embind's. `src/prepared.ts` deletes every handle once.
- Licences: js-sys, wasm-bindgen and the futures-* crates linked into the
  shadow (MIT and/or Apache-2.0) are not in `THIRD_PARTY_LICENSES.md` yet;
  they must be before the switch ships the module.

## The tests

1. **Parity** (`scripts/test_wasm_bindgen.sh parity`): the whole suite
   (`test/*.test.mjs`) and `test/bindgen/*.test.mjs` (raw-binding edge cases
   below the TypeScript checks) run on `dist-parity/`. Each call of a bound
   function goes to the Emscripten module and to the shadow; results must
   have the same type, keys in the same order and every element equal by
   `Object.is`; refusals must have the same class (`RangeError` or `Error`)
   and message. Callers get the Emscripten outcome, so the suite still tests
   the shipped module. The gate fails unless every scoped function was
   called and every outcome was identical, except for functions listed in
   the scope's `knownDifferences` (empty since 2026-10-16; see "libm"
   below); calls a `partial` function declines are counted, not compared.
2. **Shadow** (`scripts/test_wasm_bindgen.sh shadow`): the scope's `files`
   on `dist-bindgen/` alone, i.e. the package as it will be after the switch.

Arguments: `scripts/test_wasm_bindgen.sh parity test/rips.test.mjs ...` runs
only those files (the gate then also reports the functions they never call).
`TDA_PARITY_DIR=<dir>` keeps the records and `parity-summary.json`; each
differing case there has its arguments' fingerprint, and the first three of
each function per process their arguments in full (`replay`).

### libm: musl-math (no known differences)

Rust's `f64::exp`, `ln`, `powf` and `hypot` are the platform's libm
natively and compiler_builtins' libm on `wasm32-unknown-unknown`; the
shipped module linked Emscripten's musl. The two differ by 1 ulp on about
10% of `exp` and `pow` arguments and 2% of `log` arguments (musl's is the
correctly rounded result in 99.75% of the differing cases), which made
`persistenceImageFlat` and `diagramWassersteinFlat` differ. Since
2026-10-16 the engines call `rust/musl-math`, a bit-for-bit port of musl's
`exp`, `log`, `pow` and `hypot` (checked against musl's recorded results by
`rust/musl-math-oracle`, natively and on `wasm32-unknown-unknown`), in both
modules, so `knownDifferences` is empty and
`test/representations_oracle.test.mjs` passes on the shadow alone.
`rust/musl-math-oracle/tests/no_platform_libm.rs` fails if the shipped Rust
calls `exp`, `ln`, `log`, `powf`, `hypot`, `cbrt`, `exp2`, `log2` or `cosh`
of `f64` again; `sin`, `cos`, `tan`, `atan2` and the other functions measured
gave musl's bits on `wasm32-unknown-unknown`.

## Adding a binding (a port PR)

When a function becomes Rust end to end:

1. `src/api.rs`: a function with the Embind entry point's arguments (`i32`
   for Embind `int`, checked with `non_negative(value, "name")` where the
   glue called `rustcore::u32`; `u32` for `unsigned`; slices for arrays;
   `bool`; `f64`) that does what the glue and the C ABI did, check for check,
   with the same messages: `status(e)` where the C ABI used `err` (message
   with "invalid input: " / "input too large: "), `payload(e)` where it used
   `err_payload` (the engine's text alone), `Failure::range` /
   `Failure::error` for the glue's own `std::invalid_argument` /
   other exceptions. Prefer a new file `src/api/<family>.rs` (one
   `pub mod <family>;` line in `api.rs`) so that rebases stay trivial.
2. `src/lib.rs`: a `#[wasm_bindgen(js_name = <Embind name>)]` adapter
   (or a `src/bind_<family>.rs` with one `mod` line), returning `Vec<T>` for
   one typed array or `object(&[...])` for several, keys in the order the
   glue sets them.
3. `test/bindgen-scope.json`: the Embind name in `functions`; edge cases in
   `test/bindgen/raw_edges.test.mjs` (or a new `test/bindgen/<family>.test.mjs`)
   for the arguments the TypeScript layer never passes; and every test file
   that now passes on the shadow alone in `files`.
4. `npm run build:bindgen && npm run test:bindgen` must pass. A difference
   is not added to `knownDifferences` without its cause, measured.

Run the parity tests before writing the binding: the new name is reported
as "reached no shadow binding" until it exists.
