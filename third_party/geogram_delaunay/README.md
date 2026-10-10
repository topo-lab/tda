# Geogram Delaunay PSM

Standalone Delaunay "Pluggable Software Module" extracted from Geogram.

- **License:** BSD-3-Clause (see LICENSE)
- **Source:** https://github.com/BrunoLevy/geogram.psm.Delaunay
- **Pinned commit:** `0bcf18b30d828a6840cf573220f88d2fdcf18631`
- **Components used:** `RegularWeightedDelaunay3d` (factory `"BPOW"`) for the
  weighted (regular) triangulation backing the permissive weighted alpha
  complex path; robust predicates (PCK) included in the PSM.

Replaces CGAL's GPL-3 dD Triangulations package.

## Local patches

Three, none changing what a triangulation is. Two are in the random-number
helpers (tda-wasm, 2026-10-05):

- `GEO::random_shuffle` (the BRIO insertion order of the weighted alpha path):
  one `std::mt19937` per thread, seeded once from `std::random_device`, instead
  of a `std::random_device` and a freshly seeded `std::mt19937` at every call.
  Under Emscripten each `random_device` read calls out to JS crypto; at 10
  points the shuffle's setup was about a tenth of a weighted alpha call. The
  orders stay uniformly random from call to call (for input in general
  position the triangulation does not depend on them).
- `GEO::Numeric::random_reset()`: assigns the state of a default-constructed
  `std::mt19937_64` made once, instead of constructing (seeding) a new one at
  every call. The same state, so the deterministic Morton-order path
  (`regular_triangulation.hpp`) walks exactly as before.

Both edits are in `Delaunay_psm.h` and `Delaunay_psm.cpp` (the shuffle is
defined in both), marked `tda-wasm patch`.

The third removes Geogram's node.js file-system mount from `GEO::initialize()`
(tda-wasm, 2026-10-10, issue #21). Upstream, the library singleton's
constructor ran this `EM_ASM` block:

```js
if(typeof module !== 'undefined' && this.module !== module) {
    FS.mkdir('/working');
    FS.mkdir('/root');
    FS.mount(NODEFS, { root: '.' }, '/working');
    FS.mount(NODEFS, { root: '/' }, '/root');
}
```

Emscripten emits it as an arrow function in the ES module, where `this` is
undefined, so every call that reached `GEO::initialize()` threw "Cannot read
properties of undefined (reading 'module')" whenever a global `module` existed
(Vitest's module runner, CommonJS wrappers, some bundler shims). No host
directory was mounted: in the ES module the body cannot run (with a global
`module` the test throws first), and the module is not linked with NODEFS
(`scripts/build_ph.sh` has never passed `-lnodefs.js` or `NODERAWFS`). Had the
test passed, `FS.mount(NODEFS, …)` would have thrown a ReferenceError after
creating the two directories in the in-memory file system. The block is
deleted, not guarded: a library does not mount the host's working directory or
root directory. It was the only `EM_ASM`, `EM_JS` or `emscripten_run_script`
in `Delaunay_psm.cpp`, `Delaunay_psm.h`, `src/` and `rust/`. The edit is in
`Delaunay_psm.cpp`, marked `tda-wasm patch`.
