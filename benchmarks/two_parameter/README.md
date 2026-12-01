# Two-parameter persistence against other implementations

One task: the minimal presentation of H₁ of a function-Rips bifiltration over
Z/2, from the points and the function values to the generators, the relations
and the matrix. `compare.py` runs it with

- the Rust core, native, one thread (`rust/tda-core/examples/two_parameter_bench.rs`), by the
  function-Rips route (from the distances) and by the general route (the
  explicit complex with all its triangles, as any bifiltration is reduced);
- the WebAssembly module in Node (`wasm.mjs`, the public `functionRipsPresentation`);
- 2pac (Bauer, Lenzen, Lesnick), by its cohomology route with coning and by its
  homology route, on its native input (a distance matrix and the function);
- RIVET's console (Lesnick, Wright and the RIVET developers), on the points with
  the function;
- mpfree (Kerber, Rolle), sequential build, on the chain complex written in
  scc2020 format.

The other programs are run as programs. Nothing of theirs is linked, vendored
or copied; they are built outside this repository (`TWO_PARAMETER_TOOLS`).

## Input

`n` points in the plane: four in five on a circle of radius 1 with radial
noise of ±0.05, one in five uniform in the square [−1.2, 1.2]², from a fixed
xorshift seed. The function is the distance to the 5th nearest neighbour.
Every pair is an edge (no threshold), so the complex has `C(n, 3)` triangles.
The example writes the points (`POINTS=`), the chain complex (`SCC=`) and the
grades of its presentation (`BETTI=`), so every program gets the same input.

## What is timed

| Program | Timed | Not timed |
|---|---|---|
| Rust core, native | the call from points to presentation: distances, cancellations, reduction, minimisation | making the points and the function |
| Rust core, general route | `minimal_presentation` of the explicit complex: checks, chunk reduction, reduction, minimisation | building the complex |
| WebAssembly | `functionRipsPresentation` (the same, plus the copies across the boundary), after one warm-up call | loading the module |
| 2pac | its own total of the route: `Compute H^3(N*(K))` (cohomology) or `Compute H_1(K)` (homology) | reading the file, building the matrices |
| RIVET | `computing the unminimized presentation` plus `minimizing the presentation` | reading the points, building the bifiltration |
| mpfree | its `Presentation timer` | reading the 9 MB to 260 MB text file |

So the other programs are given their best case: only their algorithm, with
the complex already in memory. Each number is the best of the repeats.
2pac is run with its own threads and with `OMP_NUM_THREADS=1`; mpfree's
OpenMP build crashed in most runs on the machine of RESULTS.md, so the
sequential build is used.

## Checks

A ratio is printed only next to a verdict on the output:

- mpfree: the multisets of the generators' and the relations' grades are equal
  to ours, bit for bit;
- 2pac: equal after rounding to the 6 digits 2pac prints, with the terms the
  cone adds (an infinite coordinate) dropped;
- RIVET: equal within 2·10⁻⁶ (RIVET keeps 7 digits of a distance);
- WebAssembly: the same numbers of generators and relations.

Equal grades do not prove equal matrices; minimal presentations of one module
have the same grades, and the Rust tests check the module itself against the
definitions (`rust/tda-core/src/two_parameter/tests.rs`).

## Running

```sh
cargo build --release --manifest-path rust/Cargo.toml -p tda-core --example two_parameter_bench
npm run build
TWO_PARAMETER_TOOLS=<folder with 2pac/, rivet/, mpfree/> python benchmarks/two_parameter/compare.py 200 3
```

`--no-mpfree`, `--no-rivet` and `--no-general` leave those out (they read or
build every triangle: at 500 points, 20,708,500 of them). Scratch files go to `work/`
(git-ignored); the chain complex file is deleted after use.

## Barcodes along lines against RIVET

`rivet_fibered.py` checks the augmented arrangement (`Arrangement::barcode`)
against RIVET's: RIVET builds its augmented arrangement of the same
function-Rips module (no coarsening) and answers the same line queries with
`--barcodes`. The inputs are metric spaces with integer distances and integer
function values, so every grade is exact in both programs; a line goes to
RIVET as its angle and offset and to us as the point RIVET measures from and
its direction, so both barcodes are in the same parameter. RIVET prints 6
significant digits, and endpoints are compared within 1e-4 relative. Our side
(the example `fibered_barcodes`) also checks every barcode against the
reduction along the line.

```sh
cargo build --release --manifest-path rust/Cargo.toml -p tda-core --example fibered_barcodes
TWO_PARAMETER_TOOLS=<folder with rivet/> python benchmarks/two_parameter/rivet_fibered.py 20 200
DIST=80 FUNC=40 POINTS=45 TWO_PARAMETER_TOOLS=<folder with rivet/> python benchmarks/two_parameter/rivet_fibered.py 16 400
```

2026-11-28, RIVET console 1.1.0 (32ce9e80): the first run (8 to 24 points,
distances 1 to 9, function 0 to 5, degrees 0 and 1) agreed on 4,000 of 4,000
lines (28,450 intervals); the second (8 to 45 points, distances 1 to 80,
function 0 to 40; arrangements of up to 580 anchors and 48,634 cells) on
6,400 of 6,400 lines (81,023 intervals). Every case has 5% horizontal and 5%
vertical lines through grades.

`BINS=b` coarsens both modules first: RIVET with `-x b -y b`, ours with
`Presentation::coarsen` onto the same grids (b bins over the range of the
function values and over [0, largest distance]; an axis with at most b
distinct grades is left as it is, as RIVET does). With the second run's
inputs, BINS=5, 12 and 30 each agreed on 6,400 of 6,400 lines (45,352,
55,695 and 70,937 intervals).

## RIVET input files against RIVET

`rivet_inputs.mjs` writes random RIVET input files and compares the bigraded
Betti numbers RIVET prints for each (`rivet_console <file> --betti -H <degree>`)
with `bigradedBetti(rivetPresentation(file, { degree }))`, grade by grade to a
relative 1e-6. Every sixth file is a point cloud or a metric space with one of
RIVET's built-in functions (`--function balldensity[r]`, `gaussian[σ]`,
`eccentricity[p]`, given or default parameters) or `--bifil function` alone; the
others have integer data, a third of the `metric_fn` files tenths instead. Half
of the files with exact data set `--xbins` or `--ybins` or both (1 to 6 bins),
and a third of all files set `--homology` to the degree, with which both
programs are run without a degree. RIVET ignores `--function` inside a `points`
or `metric` file, so for those it is passed on the command line.

```sh
npm run build
TWO_PARAMETER_TOOLS=<folder with rivet/> node benchmarks/two_parameter/rivet_inputs.mjs 200
```

2026-12-01, RIVET console 1.1.0 (32ce9e80), `rivet_inputs.mjs 1200`: 1,200 of
1,200 files gave the same Betti numbers (200 each of `metric_fn`, `metric`,
`bifiltration` with one grade a simplex, `bifiltration` with up to two,
`firep`, and built-in functions; degrees 0 and 1).

## RIVET's sample files against RIVET

`rivet_samples.mjs` runs both programs on the input files RIVET ships in its
repository (every file under `src/data` and `src/test/output_test/test_data`
but pictures, a script and two citation lists), read at run time from
`TWO_PARAMETER_TOOLS/rivet/src`; none of them is copied here (RIVET is GPL,
and some are third-party data sets). Each file is run in degrees 0 and 1, and
with no degree when it sets `--homology`, and the bigraded Betti numbers are
compared grade by grade to a relative 2e-6. Each run of this package is a
child process of its own; RIVET writes its output to a file in `work/`.
Every run is classified:

| Class | Meaning |
|---|---|
| agree | the same Betti numbers |
| agree, 7 digits | a point cloud whose Betti numbers differ, the same when both programs read its metric space with every distance rounded to 7 significant digits (RIVET computes them to 7 digits) |
| RIVET failed | RIVET stopped without a result; for a bifiltration with one grade a simplex, RIVET is run on the FIRep of the same chain complex and compared with ours |
| we refuse | this package refuses the file and RIVET does not (it gives a result, runs into the time or memory limit, or crashes); a `metric` file is also read as `metric_fn` by both |
| both refuse | both refuse the file (RIVET stops with an error message) |
| too large | refused as too large for WebAssembly memory; RIVET is not run |
| differ | anything else (exit status 1) |

```sh
npm run build
TWO_PARAMETER_TOOLS=<folder with rivet/> node benchmarks/two_parameter/rivet_samples.mjs
TWO_PARAMETER_TOOLS=<folder with rivet/> node benchmarks/two_parameter/rivet_samples.mjs Test_Bifiltrations
```

The argument keeps the files whose path contains it. `RIVET_TIMEOUT` sets
RIVET's time limit per run in seconds (default 1800), and `RIVET_MEMORY` its
memory limit in GiB of resident size (default 40), past which RIVET is
stopped: RIVET 1.1.0 needs 30 GiB and 10 minutes for
`circle_data_600pts_codensity.txt` in degree 1, and in degree 1 reaches 40 GiB
within a minute on `Avian_Recomb_500_Codensity_20th_Percentile.txt`, a
`metric_fn` file labelled `metric` that it reads as a 501-point metric space.

rivet_samples: 108 runs of 53 files: 95 agree, 3 agree with the distances rounded to 7 significant digits, 2 RIVET failed (2 agree through a FIRep), 2 refused by us and not by RIVET (2 agree read as metric_fn), 2 refused by both, 4 too large for WebAssembly; 0 differ
