# Ripser Vietoris–Rips persistence path

## Goal

Offer a second Rips **persistence** backend that follows Ripser's implicit
cofacet algorithm: barcodes without materializing a full GUDHI simplex tree.
The existing GUDHI `computeRipsComplex` / `computePersistence` pipeline stays
intact.

## Layout

| Piece | Role |
| --- | --- |
| `third_party/ripser/` | Vendored Ripser (`ripser.cpp` + MIT `COPYING.txt` + `CONTRIBUTING.txt`) |
| `third_party/ripser/ripser_lib.hpp` | Small `tda_ripser::` C++ API |
| `scripts/build_ph.sh` | Compiles `ripser.cpp` with `-DRIPSER_AS_LIB` into the WASM module |
| `computeRipsPersistenceRipser*` | Embind + TypeScript entry points |

## API

```ts
gudhi.computeRipsPersistenceRipser(
  points,          // flat number[]
  dimension,       // ambient dim
  maxDim,          // homology up to this dimension (Ripser --dim)
  threshold?,      // diameter cutoff; Infinity => enclosing radius
  modulus?         // prime in [2, 251], default 2
): PersistenceResult

gudhi.computeRipsPersistenceRipserFromDistanceMatrix(
  distanceMatrix,  // dense n*n row-major
  numPoints,
  maxDim,
  threshold?,
  modulus?
): PersistenceResult
```

## Semantics vs GUDHI Rips

- Filtration is Vietoris–Rips diameter (= max pairwise distance on a simplex),
  same combinatorial filtration as GUDHI `Rips_complex` edge-length expansion.
- Ripser stores filtrations as `float`; compare with a small absolute tolerance.
- Pair emission order is not part of the contract; sort before comparing.
- **Cofacets:** Ripser `maxDim = k` still reduces against (k+1)-cofacets
  internally. Matching GUDHI H1 therefore needs
  `computeRipsComplex(..., maxSimplexDimension >= 2)` before
  `computePersistence`.
- Coefficient field: Ripser modulus (prime); GUDHI path uses
  `computePersistence(..., coeffField)`.

## License

Ripser is MIT with an extra enhancement-grant clause (`CONTRIBUTING.txt`).
Documented in `THIRD_PARTY_LICENSES.md` and `WASM_HONESTY.md`. Local library
facade changes are MIT and, by that clause, also licensed back to Ulrich Bauer
when published without a separate agreement — same pattern already accepted for
Hera.

## Library-embed fix

Upstream Ripser keeps `static` boundary/coboundary enumerators that
reference the current `ripser` instance. That is fine for the CLI
(one instance per process) but dangling across library calls. The
vendored copy makes those enumerators non-static.

## Deferred

- Apparent-pair / clearing tuning knobs beyond upstream defaults.
- Optional robin-hood hashmap (`USE_ROBINHOOD_HASHMAP`) — not vendored.
- Sparse triplet matrix input (Ripser CLI `sparse` format).
- Ratio filtering (`--ratio`); fixed at 1.0 (drop zero-persistence pairs only
  via Ripser's `death > birth * ratio` check).
- Separate WASM module split (still linked into `persistent_cohomology.wasm`).
- Representative COCYCLES (upstream `representative-cocycles`): not vendored.
  See "Representative cycles" below for why cycles were taken instead.
- Representatives for ESSENTIAL classes: upstream's branch carries a
  `// TODO: essential indices missing` and so does this port.

## What is checked

`test/ripser.test.mjs` covers the API and a four-point square.
`test/ripser_differential.test.mjs` compares the two paths' whole diagrams on
the committed fixtures — the noisy circle, the ellipse and the dogbone at
several thresholds, and the sphere in H1 and (subsampled) in H2 — plus the
distance-matrix entry point against the point-cloud one. It encodes the four
conventions above, so a change to any of them fails a test rather than silently
producing a different diagram. The comparison restricts to dimensions 0..maxDim:
at the (k+1)-cap GUDHI also reports H_(k+1) classes that cannot die for want of
(k+2)-simplices, and those are artifacts of the cap, not features.
