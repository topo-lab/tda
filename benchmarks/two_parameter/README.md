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
