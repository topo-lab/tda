# Persistence preparation investigation — 2026-10-13, revisited 2026-10-20

The original local branch was based on `0657e6e6`. Its dense-edge candidate
was `03342462`; `b2c25b98` recorded the investigation. The current review
starts at `570596fc` after the Rust-only migration. The old branch also
contains an in-place small stable-sort experiment (`542cff12`) and its
revert (`85b9643c`). That experiment stays rejected: the original public
WASM comparison did not establish an improvement.

## Findings retained from the original investigation

- PHAT's cross-language adapter starts with prepared boundary columns, while
  `persistence` starts with vertices, offsets and values and validates closure
  and monotonicity, orders simplices, finds facets, reduces, and materializes
  a diagram. Compare prepared reduction with prepared reduction, and compare
  whole construction pipelines separately. The original phase diagnostics
  suggested preparation mattered, but were collected under load.
- A triangular edge-position table can replace binary searches while finding
  triangle boundaries. Limit it to 65,536 u32 slots (256 KiB) and at most four
  slots per actual edge; larger or sparse blocks keep packed-key search.
  Missing edges must still cause the same closure refusal.
- The original alternating public-WASM measurements ran at host load around
  14, above that experiment's quiet-machine threshold. They establish no
  speed claim. In particular zigzag did not use the candidate edge table;
  its small apparent changes were a noise control.
- Explicit ownership and disposal are necessary for prepared complexes;
  silently caching a caller's mutable arrays is unsafe. This direction has
  since landed as experimental `prepareComplex`: see
  [the prepared-complex investigation](PREPARED-COMPLEX-INVESTIGATION.md).
- Portable GPU work needs feature detection and a supported fallback; the
  earlier subgroup-matrix experiment depended on experimental browser flags.
  The separate OT near-convergence Sinkhorn experiment changed zero-tolerance
  status and cannot be treated as an exact cleanup.

## Current dense-edge implementation and evidence

The fresh implementation uses the existing fallible, memory-instrumented
allocator. It replaces the edge block's first/tail search arrays rather than
keeping duplicate indexes. Other dimensions keep their current search. Edge boundaries emit their two
vertex ordinals directly, preserving the vertex-only path outside general
facet lookup.
No floating-point operations, filtration values, ordering, or field arithmetic
change. Sparse and over-budget blocks use the existing binary-search path.

`dense_edge_index_budget_and_exact_lookup` checks every pair against an
independent map of rows at 0, 1, 2, 3, 10, 32, 362, 363 and 1,024 vertices,
including absent edges and both budget cutovers. Its representation requirement
failed before implementation. `dense_edge_missing_facet_matches_linear_reference`
checks the selected missing simplex/facet against row scans. Existing brute-force
complex and recorded persistence tests remain in the native suite.

The repeatable native probe is
`rust/tda-core/examples/dense_edge_instructions.rs`. It measures construction,
closure validation (explicit path), ordering and facet preparation together,
including allocation/destruction; inputs are generated outside the counter.
Its optional output argument writes all prepared arrays for exact A/B comparison.
The shared flag builder is also exercised at the smaller sizes.

Current measurements and gate evidence are recorded by the local review under
Rust-port report `55-dense-edge-facet-lookup` in the workspace research folder.
Native retired instructions are not a public-WASM latency measurement.

Seven interleaved native A/B rounds on Apple M2 Ultra / Rust 1.98.1 count
retired process instructions, not elapsed time. The 60-case fixed corpus uses
10/32/100/200/362/363 vertices, requested edge densities 20/25/33/100%, explicit
complexes with and without sampled triangles, and flag 2-skeletons at n<=100.
Values tie within each dimension; input generation is outside the counter,
construction and preparation inside. Every prepared array matched exactly
(26,465,807 bytes). Median instructions per call for complete inputs:

| Path | Vertices | Baseline | Candidate | Reduction |
| --- | ---: | ---: | ---: | ---: |
| explicit + prepare | 10 | 227,551.5 | 209,212.1 | 8.06% |
| explicit + prepare | 32 | 6,317,405.6 | 5,475,208.9 | 13.33% |
| explicit + prepare | 100 | 28,752,089.7 | 24,098,170.0 | 16.19% |
| explicit + prepare | 200 | 40,534,729.3 | 34,426,686.3 | 15.07% |
| explicit + prepare | 362 | 75,214,528.0 | 65,089,857.7 | 13.46% |
| explicit + prepare (over cap) | 363 | 75,504,088.0 | 72,480,114.3 | 4.01% |
| flag + prepare | 10 | 130,113.7 | 111,264.4 | 14.49% |
| flag + prepare | 32 | 3,825,149.2 | 2,983,946.3 | 21.99% |
| flag + prepare | 100 | 124,298,528.7 | 90,590,866.0 | 27.12% |

All 60 medians were lower, by 0.64–27.12%; the smallest differences are close
to measurement variability. These figures describe this fixed native corpus,
not an input distribution or public-WASM latency. The final gains include the
vertex-boundary path. The table-only version did save 6.6–14.4% on the eligible
complete explicit inputs and 11.8–26.4% on complete flag inputs, but introduced
about 2% extra instructions in sparse/over-cap controls: its larger lookup
changed LLVM's loop shape, losing the hoisted vertex-only case. Forcing lookup
inlining alone did not fix it. Both rejected variants' raw counts were recorded
during the investigation. The final explicit vertex path removes that regression
in this corpus. No stable-sort change is included.
