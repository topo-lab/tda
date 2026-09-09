# Ripser (vendored)

Lean Vietoris–Rips persistence barcode engine by Ulrich Bauer.

- **License:** MIT (`COPYING.txt`) plus the enhancement-grant clause in
  `CONTRIBUTING.txt` (also reproduced in the `ripser.cpp` header comment).
- **Upstream:** https://github.com/Ripser/ripser
- **Pinned commit:** see `RIPSER-COMMIT.txt`
  (`01add51ff64aaf40889483260cc5c3b7d0f2a1e7`)
- **Robin-hood hashmap submodule:** not vendored; we use the default
  `std::unordered_map` path (no `USE_ROBINHOOD_HASHMAP`).

## Local delta (library embed)

`ripser.cpp` is upstream plus a minimal library facade compiled with
`-DRIPSER_AS_LIB`:

1. `#define USE_COEFFICIENTS` so the modulus parameter works.
2. Under `RIPSER_AS_LIB`, persistence pairs are pushed to a thread-local
   collector instead of printed to stdout (`PRINT_PERSISTENCE_PAIRS` is
   left enabled only for non-library CLI builds).
3. `main` / `print_usage_and_exit` are omitted under `RIPSER_AS_LIB`.
4. A small `tda_ripser::` API is appended (`ripser_lib.hpp`) that accepts
   dense point clouds or distance matrices and returns
   `(dimension, birth, death)` triples (essential death = `+infinity`).
5. Ripser's `static` simplex boundary/coboundary enumerators in
   `get_zero_pivot_*` / apparent-pair helpers are made non-static. The
   CLI only constructs one `ripser` instance per process; the statics
   keep references into that instance and dangle across library calls.

These enhancements are published under the same MIT terms as this package.
Per Ripser's `CONTRIBUTING.txt`, making them available without a separate
written license also grants Ulrich Bauer a perpetual non-exclusive license
to those enhancements — the same style of clause already accepted for the
vendored Hera components.

Do not compile this translation unit into the WASM module without
`-DRIPSER_AS_LIB` (that would pull in `main`).
