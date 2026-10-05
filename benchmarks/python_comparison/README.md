# tda-wasm against Python, function by function

Times every public function of a tda-wasm build against its Python counterpart
on the same input files, and checks that the two outputs agree. Results are in
[RESULTS.md](RESULTS.md); the raw numbers, per-run times and every agreement
detail are in `results/<label>.json`.

Four runs are recorded:

| run | build | results |
|---|---|---|
| `fast-alpha` | `feat/fast-alpha` 6ef3a905, plus the separate Rust core build (`feat/rust-core` aa3da51e) | `results/fast-alpha.json` (its report is RESULTS.md as of commit 3f97204f; `report.py results/fast-alpha.json` renders it again) |
| `engine-routing` | `feat/engine-routing` 3580c3c8 (Rust core linked into the module, 68 public methods) | `results/engine-routing.json` (its report is RESULTS.md as of commit db3889f9, with a column comparing every row with `fast-alpha`) |
| `integrated` | `integrate/engine-2026-10` (feat/flat-api, feat/delaunay-cech, feat/witness-voc and feat/rust-representatives merged; one typed-array API, 62 public methods) | `results/integrated.json` (its report is RESULTS.md as of commit 31c807f9, with a column comparing every row with `engine-routing`) |
| `no-gudhi` | `feat/no-gudhi` (GUDHI and Boost out of the module; 60 public methods: the zigzag `*Fast` twins folded in) | `results/no-gudhi.json`, rendered in RESULTS.md with a column comparing every row with `integrated`. The functions this harness cannot time against Python are compared before / after in `benchmarks/no_gudhi/RESULTS.md` |

## Files

| file | what it does |
|---|---|
| `gen_inputs.py` | Writes every input both sides read (`data/*.bin` + `data/manifest.json` with dtype, shape, sha256) and the parameters both sides share. Deterministic (numpy `default_rng(20261005)`). |
| `cases.py` | The plan: groups (one input at one size), which of our functions is paired with which Python call, how outputs are compared, the Python call descriptions, and the functions with no counterpart and why. `plan(public)` keeps the pairs that apply to the build being measured (see below). |
| `adapter.mjs` | **The only file that names tda-wasm API calls**: a map from implementation id to a `prepare` that converts inputs (outside the timer) and returns the closure to time. Also lists the build's public functions from its `.d.ts` files. |
| `js_worker.mjs` | Our side: a persistent Node worker. Loads the build once, times closures from `adapter.mjs`, reads results for the agreement check. |
| `py_worker.py` | Python side: a persistent worker with every Python call. |
| `run_bench.py` | Orchestrator: starts both workers, interleaves the runs, checks agreement, writes `results/<label>.json`. |
| `report.py` | Renders `RESULTS.md` from a results JSON. Hand-written investigation notes for disagreements live in its `INVESTIGATIONS` list; a disagreement no entry covers is printed as NOT YET INVESTIGATED. |
| `investigate.py` | The checks behind those notes: our alpha values and diagrams against GUDHI `precision='exact'`, our k-fold radii against the exact reference. Reads the output files a run leaves in `tmp/<label>/`. |

## Running

```sh
S=<scratch dir>
~/anaconda3/envs/AI/bin/python -m venv --system-site-packages $S/benchvenv   # gudhi, ripser, cripser, persim, POT come from AI
CPATH=/opt/homebrew/include LIBRARY_PATH=/opt/homebrew/lib $S/benchvenv/bin/pip install dionysus homcloud==5.4.0 PuLP==3.3.0
export PATH=/Users/hina/.nvm/versions/node/v24.4.0/bin:$PATH

$S/benchvenv/bin/python gen_inputs.py
$S/benchvenv/bin/python run_bench.py --label <label> \
    --dist <tda-wasm>/dist \
    [--rust-core <tda-rust>/dist/rust_core.js] \
    [--ladder <tda-ladder>/dist/ladder/tda_ladder.js] \
    [--only '<regex on group ids>']
$S/benchvenv/bin/python report.py results/<label>.json [--previous results/<earlier>.json]   # -> RESULTS.md
```

`--dist` is the build under test; nothing else in the harness depends on which
build it is. The k-fold rows need the `geoo89/rhomboidtiling` CLI (built by
`scripts/prepare_rhomboid_oracle.py`); set `RHOMBOID_ORACLE` if it is not at
`/private/tmp/topolab-rhomboid-provenance-20261004/oracle`. On the M2 Ultra a full
run took 40 minutes on the fast-alpha build (40 groups) and 30 minutes on the
engine-routing build (43 groups).

### Re-running on a build with renamed or merged methods

Edit `adapter.mjs` (the closure each id calls) and, if an id itself goes away
or a new function appears, the `ours` side of the matching pairs in `cases.py`.
Nothing else changes. `run_bench.py` asks the worker for the build's public
functions (class methods from `persistent_cohomology.d.ts`, Rust core exports
from `rust_core.d.ts`) and `report.py` lists every public function that is
neither timed nor in `cases.NO_COUNTERPART` as **NOT COVERED**, so a renamed
method cannot drop out of the table silently.

The plan is build-aware, so one harness measures both APIs: `cases.plan(public)`
keeps a pair only if the build exports its function, and a pair tagged
`api="old"` or `api="routed"` only on the feat/fast-alpha API or the
engine-routing API (told apart by `computeRipsPersistence`). For the routing
this meant:

- new names: `computeRipsPersistence` and `computeRipsPersistenceFromDistanceMatrix`
  replace the Ripser pairs-only methods and the Rust core functions;
- methods that now take a plain array or a `Float64Array`
  (`computeRipsPersistence*`, `computeCubicalPersistence`, `computeCubicalPersistence2D`,
  `computeCubicalPersistenceFromVertices2D`) are timed both ways: the plain-array row
  continues the earlier object-API row, the `(typed)` row the removed `*Flat` and
  Rust core rows;
- the removed `computeRipsComplexPersistence` and `computeAlphaComplexPersistence`
  are replaced by `computeRipsPipeline` / `computeWeightedAlphaPipeline` with
  `{ withSimplices: true }` (same Python counterparts), and the diagram-only
  replacement `computeRipsPersistence(pts, d, k - 1, r)` gets its own group
  (`rips_thr`: H0-H2 at the Rips-tree thresholds, against GUDHI's
  `RipsPersistence`, ripser.py and GUDHI's simplex tree);
- the exact Wasserstein solver is checked to 1e-12 against POT's exact solver and
  timed against POT and against Hera at a 1e-6 bound; Hera at its default 1% is
  kept as a reference row and not counted. The solver refuses more than 2^24
  arcs (4,095 points a side), so the 5,000-pair rows fail on that build by
  design and a 4,000-pair group (`wasserstein.L4000`) gives the largest size it
  takes.

`report.py --previous results/<earlier>.json` adds a column with the earlier
run's ratios and marks every row whose comparison changed (renamed or replaced
method, a different engine behind the same name, a different check) and every
comparison the earlier run did not make.

### The integrated build (`integrated`)

The typed-array API (every builder returns `{ vertices, offsets, filtrations }`,
every persistence method a Float64Array, the functions that take a complex take
typed arrays, the volume-optimal cycles and the Rips representatives come back as
typed arrays) needed three sets of changes, all kept build-aware so the earlier
runs can be repeated:

- `benchmarks/flat_api/python_comparison.patch` (feat/flat-api): readers that
  take typed results, `:typed` rows for the builders (the same method given a
  Float64Array; they continue the removed `*Flat` rows), the complex-taking
  functions given typed arrays.
- feat/witness-voc's edits: `computeEuclideanWitnessComplex:typed` (Float64Array
  in) and `:objects` (the object list built inside the timer, for reference, not
  counted), and the `features` reply (`voc-flat`: the build's volume-optimal-cycle
  methods take a typed-array complex) that `cases.plan()` reads for pairs tagged
  with a feature.
- The integration: `computeCechComplex:typed` (continues `computeCechComplexFlat`)
  and the Delaunay–Čech rows (`computeDelaunayCechComplex(:typed)`,
  `buildDelaunayCechComplexHandle`, `computeDelaunayCechPipeline`, against GUDHI's
  `DelaunayCechComplex`, the same complex); `buildCechComplexHandle` counted
  like-for-like on the routed builds, since it holds the Delaunay–Čech complex
  there; the Rust representatives (`computeRipsPersistenceWithRepresentatives*`,
  cycles and `:cocycles`, against ripser.py's cocycles; the cycles row continues
  the vendored-Ripser row); `computeKFoldCoverComplex:typed`; the VOC rows take
  the alpha complex's typed arrays as they come, and `:typed` rows take the
  points as a Float64Array (feature `voc-typed-out`); readers for
  `VolumeOptimalCycles` and `RipsRepresentatives`. `report.py` maps the new rows
  to the ones they continue (`PREDECESSORS`, `REPLACED`) and marks every row whose
  call or engine changed between the engine-routing build and this one
  (`FLAT_NOTES`).

## Protocol

Each rule below comes from a mistake made in an earlier comparison.

- **Same input, same parameters.** Both workers read the same files from
  `data/`; every pair shares the field (Z/2), maximum dimension, threshold and
  precision class. Inputs are converted once, outside the timer, to the type
  each API takes: NumPy arrays for Python; plain arrays for our object methods,
  `Float64Array` for the flat/pipeline/handle forms, `Point3D[]`, `Simplex[]`,
  `PersistencePair[]` and `ZigzagOperation[]` where the method takes those.
- **Only the library call is timed**, together with the object it returns:
  NumPy arrays, lists or a `SimplexTree` from the Python libraries; typed arrays
  or the result object from ours (embind marshalling included, since it is part
  of our API). Summaries, sorting and file writes for the agreement check
  happen after the timer stops. Where a Python call returns a lazy object
  (`get_filtration()`), the timed code materializes it with `list()`, because
  our method returns the materialized simplices.
- **Complete Rips has no threshold on any side.** Ripser (ours, ripser.py) and
  GUDHI's `RipsPersistence` then cut at the enclosing radius, which changes no
  pair; passing `thresh=inf` explicitly is the same call.
- **GUDHI `AlphaComplex` at `precision='fast'`**, our precision class (exact
  predicates, double values); `'safe'` is reported too. `DelaunayCechComplex`
  also runs at `'fast'`.
- **CubicalRipser's T-construction is `tcripser`, its V-construction is
  `cripser`.** `cripser.computePH(..., top_dim=True)` is not used.
- **Single-threaded Python**: OMP/OPENBLAS/MKL/VECLIB/NUMEXPR threads = 1 in
  the worker's environment. Both workers also record CPU time per call, and
  RESULTS.md reports the CPU/wall ratio: it found that CubicalRipser starts a
  `std::thread` of its own (about 1.25 on 1024x1024 images), which no
  environment variable reaches, and that V8's garbage collector uses helper
  threads on our object-heavy calls (up to 1.4).
- **Warmups and alternation.** Every implementation runs once unmeasured (twice
  if under 1 s), then 7 measured runs (3 if a warmup took over 3 s). Within a
  round all implementations of a group run one after the other, Python and
  ours interleaved, and the order reverses every round, so each side goes first
  in alternate rounds and a load spike lands on both. A full garbage collection
  (`gc()` in Node with `--expose-gc`, `gc.collect()` in Python) runs before
  every timed call, outside the timer. Min and median are reported.
- **Agreement**, on the output of the last measured run, which the worker reads right after that run
  returns (outside the timer) and then releases, so no kept result is alive while
  other implementations are timed:
  - diagrams: per dimension, the essential classes and their births, the
    number of finite pairs longer than the tolerance, total persistence, and
    the largest deviation between matched pairs (sorted match, else the
    bottleneck distance). Tolerance: exact for cubical inputs, 1e-12 of the
    largest value for double-precision paths, 1e-6 where a side computes in
    float32 (ripser.py and our vendored Ripser);
  - complexes: simplices per dimension, then every simplex matched by its
    vertex set and its filtration value compared, 1e-12 relative per value
    (cubical cells carry no vertex labels and are compared as sorted values,
    exactly);
  - distances: 1e-12 relative for exact methods; Hera's Wasserstein (ours and
    GUDHI's, relative error 0.01) against the exact POT value, within 1%;
  - vectorizations: value by value after the documented convention factor
    (GUDHI's landscapes carry sqrt(2); GUDHI's images normalize the Gaussian);
  - zigzag: the multiset of bars, exactly; the filtered forms after mapping
    Dionysus' operation indices to the operation's filtration value;
  - k-fold cover: the set of order-k mosaic vertices and their radii;
  - volume-optimal cycles: every (birth, death) pair, its volume simplices and
    its boundary simplices.
- **Load** (1-minute average) is recorded before and after every group.

## Counterpart choices that need a word

- **Cech.** GUDHI's Python API has no full Cech complex; its
  `DelaunayCechComplex` is the Delaunay-restricted subcomplex, which has the
  same persistence diagram. The builder rows are timed against it but marked
  not comparable (different complexes); the Pipeline row compares diagrams
  (H0-H2: the dimension-3 truncation of the full Cech complex has spurious H3).
- **Representatives.** Ours returns representative *cycles*; ripser.py's
  `do_cocycles=True` returns *cocycles*. Pairs are compared; the
  representatives are different objects and only their number is recorded.
- **Greedy Wasserstein** is a different algorithm (not optimal transport). It is
  timed against Hera, what a Python user would call for the same purpose, and
  the agreement column shows how far it is from the exact distance.
- **k-fold cover.** No Python implementation exists; the reference is the
  `geoo89/rhomboidtiling` C++/CGAL CLI, timed as a process (it builds orders
  1..k and writes them as text with 17 digits, which is part of its time).
- **Volume-optimal cycles.** HomCloud's PH-tree path takes points, not a
  complex, so those rows time points in, cycles out on both sides (ours:
  `computeWeightedAlphaComplex` plus the VOC call). The VOC call alone is
  listed under the table.
- **persim's bottleneck** is roughly cubic (9.1 s at 500 pairs, 31 s at 1,000,
  100 s at 2,000 here) and is only run on the small diagrams.
- **Cubical cells.** GUDHI's `all_cells()` returns the cell values in grid
  order; ours returns cell objects in filtration order. Same cells and values.

## A pitfall found on the way

`list(gudhi.RipsComplex(...).create_simplex_tree(...).get_filtration())` reads
freed memory with GUDHI 3.12 (nanobind): the iterator does not keep its
`SimplexTree` alive, and the call crashes with SIGSEGV (reproduced in isolation). The worker keeps
a reference to the tree while the generator is consumed (`filtration_of`).
