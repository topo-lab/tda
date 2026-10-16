# tda-wasm against Python, function by function

Times every public function of a tda-wasm build against its Python counterpart
on the same input files, and checks that the two outputs agree. Results are in
[RESULTS.md](RESULTS.md) (two sizes per function, S and L) and
[SWEEP.md](SWEEP.md) (every function over 6 to 9 sizes, from tiny inputs to L
or beyond; see [Size sweeps](#size-sweeps)); the raw numbers, per-run times and
every agreement detail are in `results/<label>.json`.

Five S/L runs and three size sweeps are recorded:

| run | build | results |
|---|---|---|
| `fast-alpha` | `feat/fast-alpha` 432f4b43, plus the separate Rust core build (`feat/rust-core` 06394716) | `results/fast-alpha.json` (its report is RESULTS.md as of commit 942b38ae; `report.py results/fast-alpha.json` renders it again) |
| `engine-routing` | `feat/engine-routing` 07d79435 (Rust core linked into the module, 68 public methods) | `results/engine-routing.json` (its report is RESULTS.md as of commit 678877aa, with a column comparing every row with `fast-alpha`) |
| `integrated` | `integrate/engine-2026-10` (feat/flat-api, feat/delaunay-cech, feat/witness-voc and feat/rust-representatives merged; one typed-array API, 62 public methods) | `results/integrated.json` (its report is RESULTS.md as of commit d12b3a7d, with a column comparing every row with `engine-routing`) |
| `no-gudhi` | `feat/no-gudhi` (GUDHI and Boost out of the module; 60 public methods: the zigzag `*Fast` twins folded in) | `results/no-gudhi.json` (its report is RESULTS.md as of commit a0addb98, with a column comparing every row with `integrated`). The functions this harness cannot time against Python are compared before / after in `benchmarks/no_gudhi/RESULTS.md` |
| `sweep-a0addb98` | `feat/no-gudhi` at a0addb98, every family at 6 to 9 sizes ([Size sweeps](#size-sweeps)) | `results/sweep-a0addb98.json` (its report is SWEEP.md as of commit 982283a3) |
| `sweep` | `feat/sweep-and-landscape` (the landscape rewritten; the alpha and Delaunay–Čech builders' small-input costs) | `results/sweep.json`, rendered in SWEEP.md with the ratios of `sweep-a0addb98` beside it |
| `sweep-and-landscape` | the same build, S and L | `results/sweep-and-landscape.json`, rendered in RESULTS.md with a column comparing every row with `no-gudhi` |
| `sweep-2026-10-11` | `main` at 333ecb76 (the 0.3 API; persistence by the Rust reducer), every family at 6 to 9 sizes, the same inputs and protocol; the zigzag groups re-measured on `main` at 859c62bb (the Rust zigzag engine) as run `sweep-2026-10-11-zigzag` and merged in | `results/sweep-2026-10-11.json`, rendered in SWEEP.md with the ratios of `sweep` beside it (each 0.3 row beside the 0.2 row it continues: `PREVIOUS_02` in `sweep_report.py`) |

## Files

| file | what it does |
|---|---|
| `gen_inputs.py` | Writes every input both sides read (`data/*.bin` + `data/manifest.json` with dtype, shape, sha256) and the parameters both sides share. Deterministic (numpy `default_rng(20261005)`). |
| `cases.py` | The plan: groups (one input at one size), which of our functions is paired with which Python call, how outputs are compared, the Python call descriptions, and the functions with no counterpart and why. One function per input family builds a group at a given size; the S/L plan (`GROUPS`) and the size sweeps (`SWEEP_GROUPS`) both call them. `plan(public[, groups])` keeps the pairs that apply to the build being measured (see below). |
| `adapter.mjs` | **The only file that names tda-wasm API calls**: a map from implementation id to a `prepare` that converts inputs (outside the timer) and returns the closure to time. Also lists the build's public functions from its `.d.ts` files. |
| `js_worker.mjs` | Our side: a persistent Node worker. Loads the build once, times closures from `adapter.mjs`, reads results for the agreement check. |
| `py_worker.py` | Python side: a persistent worker with every Python call. |
| `run_bench.py` | Orchestrator: starts both workers, interleaves the runs, checks agreement, writes `results/<label>.json`. `--plan sweep` runs the size sweeps. Paths are recorded relative to this checkout; a build or Python environment outside it is recorded as `<dist>`, `<rust-core dist>`, `<ladder dist>` or `<python env>`. |
| `report.py` | Renders `RESULTS.md` from a results JSON. Hand-written investigation notes for disagreements live in its `INVESTIGATIONS` list; a disagreement no entry covers is printed as NOT YET INVESTIGATED. |
| `sweep_report.py` | Renders `SWEEP.md` from a sweep results JSON: per function a table of size, ours, every counterpart and the ratios, the crossover size where a ratio crosses 1, and every (function, size) where ours is not faster. |
| `investigate.py` | The checks behind those notes: our alpha values and diagrams against GUDHI `precision='exact'`, our k-fold radii against the exact reference. Reads the output files a run leaves in `tmp/<label>/`. |

## Running

```sh
S=<scratch dir>
<python> -m venv --system-site-packages $S/benchvenv   # a Python 3.13 with gudhi, ripser, cripser, persim and POT installed
CPATH=/opt/homebrew/include LIBRARY_PATH=/opt/homebrew/lib $S/benchvenv/bin/pip install dionysus homcloud==5.4.0 PuLP==3.3.0
# node on PATH: the recorded runs used Node v24.4.0

$S/benchvenv/bin/python gen_inputs.py
$S/benchvenv/bin/python run_bench.py --label <label> \
    --dist <tda-wasm>/dist \
    [--rust-core <tda-rust>/dist/rust_core.js] \
    [--ladder <tda-ladder>/dist/ladder/tda_ladder.js] \
    [--only '<regex on group ids>']
$S/benchvenv/bin/python report.py results/<label>.json [--previous results/<earlier>.json]   # -> RESULTS.md

$S/benchvenv/bin/python run_bench.py --plan sweep --label <label> --dist <tda-wasm>/dist [--only '<regex>']
$S/benchvenv/bin/python sweep_report.py results/<label>.json [--previous results/<earlier sweep>.json]   # -> SWEEP.md
```

### Re-running a subset into an earlier sweep

When one engine changes after a full sweep, its groups can be measured again on
the new build and merged into the same results file, so SWEEP.md keeps one
table per function. For example, the zigzag series (`zigzagPersistence`, with
values and on operation indices) after an engine change:

```sh
$S/benchvenv/bin/python run_bench.py --plan sweep --dist <tda-wasm>/dist \
    --label sweep-2026-10-11-zigzag --only '^zigzag\.' \
    --merge-into results/sweep-2026-10-11.json
$S/benchvenv/bin/python sweep_report.py results/sweep-2026-10-11.json --previous results/sweep.json
```

The subset run writes its own `results/<label>.json` (keep it or not), then
replaces the matching groups of the `--merge-into` file and keeps every other
group as it was. Every group records the engine build it was measured on
(`build`, the commit of the dist's tree, `+dirty` with uncommitted changes),
and the merged run is listed under `meta.merged_runs` with its wasm sha256,
versions and load. SWEEP.md names the build of every table and of every row
of the overview, and lists each merged run under Run, so rows from two builds
are told apart. Measure the subset under the same conditions as the rest (the
same Python environment and Node; check the load first): the merged rows are
compared with Python on their own run only, but the file is read as one sweep.

`--dist` is the build under test; nothing else in the harness depends on which
build it is. The k-fold rows need the `geoo89/rhomboidtiling` CLI (built by
`scripts/prepare_rhomboid_oracle.py --work-dir <dir>`); set `RHOMBOID_ORACLE` to
the `oracle` binary it builds in `<dir>`. On the M2 Ultra a full
run took 40 minutes on the fast-alpha build (40 groups) and 30 minutes on the
engine-routing build (43 groups).

### Re-running on a build with renamed or merged methods

Edit `adapter.mjs` (the closure each id calls) and, if an id itself goes away
or a new function appears, the `ours` side of the matching pairs in `cases.py`.
Nothing else changes. `run_bench.py` asks the worker for the build's public
functions (those declared by `dist/index.d.ts`, `dist/ladder.d.ts` and
`dist/mapper/index.d.ts`) and `report.py` lists every public function that is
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

## Size sweeps

S and L are two points; a function can be faster at both and slower in between,
or slower on the tiny inputs where the fixed cost of a call (argument checks,
crossing into wasm, allocating the result) dominates. `run_bench.py --plan
sweep` runs every family on 6 to 9 sizes, roughly log-spaced, from tiny inputs
to the L size or beyond (162 groups, 761 comparisons on the no-GUDHI build):

| family | sizes (x) |
|---|---|
| Rips builders, Rips persistence with a threshold, Čech / Delaunay–Čech, persistence of a given complex | 10, 20, 50, 100, 200 (S), 500, 1,000, 2,000 (L) points |
| complete Rips (Ripser path) | 10 ... 1,000 (L), 2,000 points |
| alpha | 10, 30, 100, 300 (S), 1,000, 3,000, 10,000, 30,000, 100,000 (L) points |
| witness | 10, 30, 100, 300 (S), 1,000, 3,000, 10,000 (L) points |
| landscape, image | 10, 30, 100, 200 (S), 1,000, 3,000, 10,000 (L), 30,000 pairs |
| bottleneck | 10, 30, 100, 200 (S), 500, 1,000, 2,000, 5,000 (L) pairs a side (persim up to 500) |
| Wasserstein | 10, 30, 100, 200 (S), 500, 1,000, 2,000, 4,000 pairs a side (the exact solver refuses more than 4,095) |
| cubical cells | 2D sides 8 ... 512 (L); 3D sides 4, 6, 10, 16 (S), 24, 40, 64 (L) |
| cubical persistence | 2D sides 8 ... 1,024 (L); 3D sides 4, 8, 16 (S), 32, 64, 128 (L) |
| zigzag | 15, 25, 50, 100, 200 (S), 400 points (27 to 41,485 operations; Dionysus takes 65 s at L) |
| k-fold cover (reference) | 10, 20, 50, 100 (S), 200, 500, 1,000 (L) points |
| volume-optimal cycles | 10, 20, 50, 100, 200 (S), 500, 1,000, 2,000, 5,000 (L) points |

How the inputs were chosen:

- **Same generators, same seed.** `gen_inputs.py` draws the sweep inputs after
  every S/L input, continuing the same `default_rng(20261005)` stream with the
  same generators (noisy torus, uniform cube, diagram, smooth field, noisy
  circle), so no S/L input changed. At the S and L sizes a sweep reads the S and
  L files themselves: those points of a sweep are the S/L groups' inputs.
- **Scale parameters on a power law through S and L.** Where S and L use
  different parameters (the Rips edge length 0.7 at 200 points and 0.3 at
  2,000; the Čech radius; the witness landmarks and alpha^2; the landscape grid;
  the image side), the sweep uses v(x) = v_S (x / x_S)^a through both, exact at
  S and L and rounded to 3 significant digits elsewhere (`power_law` in
  gen_inputs.py; the values are in `manifest.json` under `params.sweep`).
  The zigzag window and radius keep S's shape (radius 0.3, a window of a fifth
  of the points) below S, so the small zigzags are small (27 operations at 15
  points), and follow the power law between S and L above it.

The protocol is the one below, with three additions for the range of sizes
(`run_bench.py` docstring):

- **Batches below 25 ms.** One call of a few microseconds right after a full
  garbage collection measures cold caches and timer granularity more than the
  call. A call that takes less than 25 ms is timed as a batch of back-to-back
  calls lasting about 25 ms (calibrated per implementation after the warmups),
  on both sides, and the time per call is the batch time divided by the number
  of calls. Each result is released when the next one has been returned
  (Python's reference count does that; the Node worker disposes handles), so
  freeing results is inside the timer on both sides. Calls of 25 ms or more are
  single calls, as in the S/L runs.
- **Fewer rounds for big sizes.** 7 measured rounds, 5 when a warmup took over
  1 s, 3 over 3 s.
- **A time cap of about 10 s per call.** An implementation whose warmup took
  over 10 s is run once more (for its result) and not measured further, and it
  is skipped at the larger sizes of its family. Sizes known from the S/L runs to
  be past the cap are not in the plan: persim's bottleneck above 500 pairs
  (9.1 s at 500), Dionysus above 400 zigzag points (65 s at L).

The agreement check runs at every size, outside the timer, with the S/L
tolerances. The per-group result files are deleted after the check
(`--keep-tmp` keeps them). Three sweeps are recorded: `results/sweep-a0addb98.json`
(the no-GUDHI build, before the changes it found), `results/sweep.json`
(after; both on the 0.2 API) and `results/sweep-2026-10-11.json` (the 0.3
API on `main`); SWEEP.md renders the last with the ratios of `sweep` beside
it.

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
  or the result object from ours (the wasm-bindgen glue's marshalling included,
  since it is part of our API). Summaries, sorting and file writes for the agreement check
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
