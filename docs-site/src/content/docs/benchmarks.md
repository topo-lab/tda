---
title: Benchmarks
description: Whole-pipeline timings of @topolab/tda-wasm against the fastest measured configuration of other packages that give the same outputs, at two sizes, on one machine.
---

These are the only speed figures the package states. Each is a whole pipeline, from the input to the last output, timed end to end on one machine, against the fastest measured configuration of another package that produces the same outputs. They are not a promise for other sizes, inputs, machines or browsers.

## What was measured

- **Machine:** one Apple M2 Ultra (24 cores, 128 GiB), macOS, arm64.
- **This package:** `@topolab/tda-wasm` as WebAssembly in Node 24.4.0, **one numerical thread**. (The same runs also timed Chrome and native Rust; they are not summarised here.)
- **Dates:** Stage S (the smallest size of each pipeline) and Stage M (the middle size) were run on 2026-10-20, with the competitor configurations re-measured after a fairness audit on 2026-10-20 and 2026-10-21 (below). Larger sizes have not been run.
- **Method:** each number is the median of five interleaved rounds after a warm-up of at least 200 ms in a fresh worker, with the order of the implementations reversed on odd rounds. A call was only timed while the machine's one-minute load was below 18. Imports and reading the input are not timed. A call over 120 seconds counts as a stop, not as a time.
- **Checks:** every output is compared with the reference outputs before a ratio is allowed (diagrams, distance matrices, volume-optimal cycle objectives and chains, zigzag barcodes), with a tolerance chosen per output kind and per package. A different definition, or a failed check, gets no ratio. Agreement on these inputs is not a proof for all inputs.
- **Baseline:** for each row, the fastest *other* package, in the fastest configuration measured for it, among the packages whose every stage gives the same output. This includes each package's documented alternative algorithms and APIs (for example GUDHI's `INTRUSIVE_LIST` zigzag columns, Dionysus's `fast_zigzag` with clearing reduction, HomCloud's in-memory `PHTrees` route, CubicalRipser's best option set, giotto-tda's direct bindings). The package's own builds are never the baseline. The configuration sweeps were not certified exhaustive, so a package may have a faster setting that was not found.
- **Excluded totals:** a package that is faster but computes a different definition (giotto-tda's persistence image, Betti curve and landscape use a fitted range and a normalised kernel) is not a baseline; its time is named in the full report next to the ratio.

The full benchmark report (every implementation, stage, configuration choice and tolerance, and the evidence files) is kept with the benchmark harness, not in the package.

## Whole-pipeline results

"Ours" is `@topolab/tda-wasm` in Node 24, one thread.

### Stage S: the smallest size of each pipeline (2026-10-20)

| Pipeline (stages) | Size | Ours | Baseline | Baseline time | Result |
|---|---|---:|---|---:|---|
| P1 ML features (Rips persistence, persistence image, landscape) | 200 points | 20.76 ms | GUDHI (Python) | 115.8 ms | 5.58× faster |
| P2 alpha complex and ten H2 volume-optimal cycles | 10,000 points | 404.8 ms | HomCloud (PHTrees, in memory) | 1785 ms | 4.41× faster |
| P3 cubical persistence, Betti curve, image: T construction | 512 × 512 image | 90.44 ms | GUDHI (Python) | 459.6 ms | 5.08× faster |
| P3, V construction | 512 × 512 image | 53.44 ms | GUDHI (Python) | 534.8 ms | 10× faster |
| P3, T construction | 64 × 64 × 64 volume | 62.07 ms | GUDHI (Python) | 740.6 ms | 11.9× faster |
| P3, V construction | 64 × 64 × 64 volume | not available | | | no result |
| P4 diagram distances (bottleneck, Wasserstein 1 and 2) | n = 50 | 393.4 ms | GUDHI (Python; CGAL bottleneck, POT Wasserstein) | 2104 ms | 5.35× faster |
| P6 dynamic Rips zigzag | n = 200 | 383.3 ms | GUDHI (C++) | 987.1 ms | 2.58× faster |
| A2 full Čech complex | n = 10 | 0.04783 ms | GUDHI (C++) | 0.07237 ms | 1.51× faster |
| A3 persistence, scope "vertex lists" | n = 10 | 0.03123 ms | PHAT (C++) | 0.05965 ms | 1.91× faster |
| A3 persistence, scope "prepared boundary" | n = 10 | 0.008378 ms | PHAT (C++) | 0.01098 ms | 1.31× faster |

### Stage M: the middle size of each pipeline (2026-10-20)

| Pipeline | Size | Ours | Baseline | Baseline time | Result |
|---|---|---:|---|---:|---|
| P1 | 1,000 points | 292.5 ms | GUDHI (Python) | 951.8 ms | 3.25× faster |
| P2 | 100,000 points | 13.25 s | HomCloud (PHTrees, in memory) | 26.15 s | 1.97× faster |
| P3, T construction | 2048 × 2048 image | 1541 ms | GUDHI (Python) | 8592 ms | 5.57× faster |
| P3, V construction | 2048 × 2048 image | 988.5 ms | GUDHI (Python) | 11.77 s | 11.9× faster |
| P3, T construction | 128 × 128 × 128 volume | 1292 ms | GUDHI (Python) | 10.47 s | 8.11× faster |
| P3, V construction | 128 × 128 × 128 volume | not available | | | no result |
| P4 | n = 200 | 6521 ms | GUDHI (Python; CGAL bottleneck, POT Wasserstein) | 34.48 s | 5.29× faster |
| P6 | n = 1,000 | 2958 ms | Dionysus (`fast_zigzag`, clearing reduction) | 17.8 s | 6.02× faster |
| A2 full Čech complex | n = 200 | 18.03 ms | GUDHI (C++) | 14.04 ms | **1.28× slower** |
| A3 persistence, scope "vertex lists" | n = 200 | 9.076 ms | PHAT (C++) | 28.06 ms | 3.09× faster |
| A3 persistence, scope "prepared boundary" | n = 200 | 2.167 ms | PHAT (C++) | 11.03 ms | 5.09× faster |

The baseline of a row can change with the size (for P6, GUDHI's zigzag at n = 200, Dionysus's at n = 1,000), because the fastest package changes.

## Where this package is slower

Single stages, in the same runs, where the fastest other package was faster than this one:

| Stage | Size | Ours | Fastest other | |
|---|---|---:|---|---|
| Cubical persistence of an image (T construction), inside P3 | 512 × 512 | 19.37 ms | GUDHI (Python) | 1.72× slower |
| Cubical persistence of an image (T construction), inside P3 | 2048 × 2048 | 327.5 ms | GUDHI (Python) | 1.69× slower |
| Rips construction, inside P6 | n = 200 | 69.06 ms | GUDHI (C++) | 2.7× slower |
| Rips construction, inside P6 | n = 1,000 | 438.8 ms | GUDHI (C++) | 2.3× slower |
| Ten H2 volume-optimal cycles, inside P2 | 100,000 points | 11.86 s | HomCloud (PHTrees) | 1.23× slower (at 10,000 points: 2.26× faster) |
| Full Čech complex (whole A2 pipeline) | n = 200 | 18.03 ms | GUDHI (C++) | 1.28× slower |

The whole P3 and P6 pipelines are faster than the baseline in spite of these stages, because the other stages of the pipeline are faster by more.

Some single stages where it is faster than the fastest other package, for comparison with the table above:

| Stage | Size S | Size M |
|---|---|---|
| Rips persistence, inside P1 | 5.95× faster than GUDHI (Python) | 3.28× faster |
| Zigzag persistence, inside P6 | 1.74× faster than Dionysus (`fast_zigzag`) | 1.74× faster |
| Bottleneck distance, inside P4 | 21.8× faster than GUDHI (CGAL) | 21.4× faster |
| Wasserstein 2 distance, inside P4 | 2.77× faster than GUDHI (POT) | 2.74× faster |

## What these numbers do not show

- Sizes other than the two above (the largest planned sizes have not been run).
- Another machine, another operating system, x86-64, or a browser other than the Chrome column of the full report. Safari, Firefox and phones were not timed.
- Several threads: every package was held to one numerical thread.
- A pipeline other than the ones named. Per-function figures from earlier in-repository runs (the 0.2 builds, the size sweeps of October 2026) were taken before the fastest-configuration rule and are not repeated here. Earlier in-repository measurements, which also predate that rule, found small inputs (below about 15 to 61 points, depending on the function) where the module was slower than the native library.
- Optimal transport (P5) is the subject of `@topolab/ot-wasm`, not of this package.

## What changed with the fairness audit

Before the audit of 2026-10-20 several competitors had been timed in configurations that were not their fastest. After it, these were re-measured and the ratios restated (the earlier larger ratios are not claimed):

| Pipeline | Before the audit | After |
|---|---|---|
| P2, 10,000 points | 5.29× faster than HomCloud | 4.41× faster than HomCloud's in-memory PHTrees route |
| P6, n = 200 | 2.93× faster than GUDHI (C++) | 2.58× faster than GUDHI (C++, `INTRUSIVE_LIST` columns) |
| P3 64³, cubical stage | 1.91× faster than CubicalRipser | 1.65× faster than CubicalRipser's best option set |

## Module size

`tda.wasm`, the module of every function except the commutative ladders, is about 1.6 MB (about 0.6 MB gzipped); the ladder engine, `ladder.wasm`, is about 0.19 MB. Both are built with Rust 1.98.1, wasm-bindgen 0.2.129 and Binaryen 132 in release mode.

## Other measurements in these docs

Some guides quote in-repository measurements of a single function, each with its date and conditions: the [commutative ladders](/guides/commutative-ladders/#speed) and the [prepared complexes](/guides/prepared-complexes/#when-it-pays). They were not part of the reviewed runs above.
