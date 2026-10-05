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

Two, both in the random-number helpers, neither changing what a triangulation
is (tda-wasm, 2026-10-05):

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
