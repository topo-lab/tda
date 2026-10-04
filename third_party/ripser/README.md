# Ripser (vendored)

Lean Vietoris–Rips persistence barcode engine by Ulrich Bauer.

- **License:** MIT (`COPYING.txt`) plus the enhancement-grant clause in
  `CONTRIBUTING.txt` (also reproduced in the `ripser.cpp` header comment).
- **Upstream:** https://github.com/Ripser/ripser
- **Pinned commit:** see `RIPSER-COMMIT.txt`
  (`01add51ff64aaf40889483260cc5c3b7d0f2a1e7`)
- **Second upstream pin:** the representative-cycle code is back-ported from
  the `tight-representative-cycles` branch,
  `f5452008659775f4d8d7b57b60e3b11349b9bb90` (2021-05-15). That branch forked
  from master at `4fc9585` and is **not** a descendant of the pin above, so
  its diff does not apply; every line of it that survives here is listed
  below.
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

## Local delta (double filtration values, 2026-10-05)

- `typedef float value_t;` is `typedef double value_t;`, so the filtration
  values (diameters, thresholds, the enclosing radius) are the doubles GUDHI
  and the Rust core compute, and the pairs of the representative-cycle entry
  points equal `computeRipsPersistence`'s. Ripser's README offers this switch;
  nothing else depends on the type's width (a `diameter_entry_t` is 16 bytes
  either way).
- The pairs-only library entry points (`run_ripser`,
  `compute_rips_persistence_from_points`,
  `compute_rips_persistence_from_distance_matrix`) were removed: Rips
  persistence runs the Rust core. The representative-cycle entry points are
  the only users of this file.

## Local delta (representative cycles)

Back-ported from the `tight-representative-cycles` branch
(`f5452008659775f4d8d7b57b60e3b11349b9bb90`) onto the 2023 master pin. The
branch predates master's apparent-pair machinery in `compute_pairs` and its
`set_simplex` enumerators, so the code was rewritten against the current
names rather than cherry-picked. The pairs-only path is untouched:
`compute_barcodes()`, `compute_pairs()` and every helper they call are
byte-identical to what they were, and `test/ripser_differential.test.mjs`
still passes unchanged.

Every line added, in file order:

6. `ripser_lib_detail::OutputRepresentative` + `g_representatives` +
   `emit_representative` — the collector the CLI does not need, because
   upstream prints chains to an `ostream`.
7. `smaller_diameter_or_greater_index` and its `_comp` wrapper: the
   homology-side reduction walks the filtration forwards, so its priority
   queues are ordered the other way round from the cohomology side.
   Upstream: same names, same bodies.
8. `normalize_coefficient` (upstream `normalize`): report field coefficients
   in `(-modulus/2, modulus/2]`.
9. `compute_dim_0_pairs` takes a defaulted `with_representatives` flag and,
   when set, emits the H0 0-cycle on the two component roots the edge
   merges. Upstream prints the same two vertices. The flag defaults to
   `false`, so the existing call site is unchanged.
10. `collect_chain` — upstream's `print_chain`, writing to the collector
    instead of a stream. Takes the queue **by value**, which is upstream's
    own fix (commit `5cca596` on `representative-cocycles`, "fixed
    print_chain to not consume the working column").
11. `init_boundary_and_get_pivot`, `add_simplex_boundary`, `add_boundary` —
    the homology-direction twins of the three coboundary helpers. Upstream
    instead templatizes the existing three on a `BoundaryEnumerator`
    parameter; separate functions keep the cohomology path textually
    untouched, which is the whole point of this delta.
12. `compute_representative_cycles` — upstream's
    `compute_pairs<simplex_boundary_enumerator, smaller_..., false>`.
    Reduces the boundary matrix over the columns the cohomology pass paired,
    then keeps reducing past the pivot ("exhaustive reduction", what upstream
    calls tight). The `get_zero_apparent_cofacet` branch is upstream's
    `get_apparent_cofacet` case and is *load-bearing here*: master's
    `assemble_columns_to_reduce` drops apparent pairs, so their columns are
    missing from the set and have to be reconstructed on demand.
13. `compute_barcodes_with_representatives` — upstream's modified
    `compute_barcodes`, kept as a second entry point so `compute_barcodes()`
    is unchanged. Takes a per-dimension mask, so a caller pays for the
    homology pass only in the dimensions it asks for.
14. `run_ripser_with_representatives`,
    `dense_distance_matrix_from_points` and the two
    `compute_rips_representatives_*` entry points in `tda_ripser::`
    (no upstream equivalent; the library facade).

Deliberately NOT taken from that branch: the `--out` / `std::ostream&`
plumbing, `prettyprint.hpp`, `INDICATE_PROGRESS`, the non-tight chain print,
and the disabling of the cohomology-side emergent-pair check (upstream sets
`check_for_emergent_pair = false` unconditionally, which would slow the
pairs-only path down).

These enhancements are published under the same MIT terms as this package.
Per Ripser's `CONTRIBUTING.txt`, making them available without a separate
written license also grants Ulrich Bauer a perpetual non-exclusive license
to those enhancements — the same style of clause already accepted for the
vendored Hera components.

Do not compile this translation unit into the WASM module without
`-DRIPSER_AS_LIB` (that would pull in `main`).
