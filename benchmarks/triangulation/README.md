# Triangulation insertion order

The native Rust benchmark compares the complete wrapper (centering, BPOW
lifting, merging, priority assignment, spatial ordering, triangulation, and
mapping back to input ids), using the workspace release profile: `opt-level=3`,
fat LTO, one codegen unit. It adds no crate and uses no FMA.

```sh
cargo run --manifest-path rust/Cargo.toml -p tda-core --release \
  --example triangulation_order -- --check-only
cargo run --manifest-path rust/Cargo.toml -p tda-core --release \
  --example triangulation_order
```

`--check-only` checks all 18 pairs without collecting timings. The inputs are
uniform and uniformly weighted clouds at 10, 300, 10,000, and 100,000 sites,
and the integer grid 22³, each with input-index and Morton-rank perturbation
priorities. The clouds use the same seeds, xorshift generator, arithmetic, and
weight range `[0, 0.002]` as the historical Geogram benchmark. Cells are compared
as sorted vertex tuples, with multiplicity retained; hidden flags must match
exactly. Insertion order never changes the symbolic perturbation priorities.

The timing command first checks those outputs, then polls `uptime` every two
minutes for at most two hours. It requires three consecutive one-minute load
averages below 6. It runs on one thread, alternates which order goes first in
11 rounds, and prints median milliseconds per call. Small inputs are batched
for approximately 20 ms per side per round. The output is TSV; diagnostics and
load readings go to stderr. A high load during the timing run discards all
collected timings. Failure to obtain a quiet window prints `not measured`.

Correctness commands:

```sh
cargo test --manifest-path rust/Cargo.toml -p tda-core --release triangulation
cargo test --manifest-path rust/Cargo.toml -p tda-core --release --test triangulation_geogram
cargo test --manifest-path rust/Cargo.toml -p tda-core --release --lib \
  insertion_order_full_fuzz -- --ignored --nocapture
```

The first command also runs all recorded Geogram triangulations through both
orders in the unit-test build. The last regenerates the full historical
180,000-case 3D corpus and 80,000-case 2D corpus and requires equality between
Morton and BRIO, including lattice ties. Original raw-engine tests still
certify regularity. Duplicate positions are merged before BRIO: maximum
weight wins, then smallest input index. Raw-engine repeated-site statistics
are insertion-dependent and are not a public result; unique-position raw
inputs compare their repeated count too. Hidden-on-insert and walk/predicate
counters describe work, so they are expected to vary.

The original Geogram runtime is absent from this tree. A benchmark against
that runtime requires restoring the test-only oracle from commit `8d31980e`
under a private scratch directory. Do not restore it to the shipped module or
change any recorded fixture. A Morton/BRIO ratio alone does not establish
parity with Geogram, and native measurements do not establish wasm speed.


## Small-input preparation probe

From `rust/`, run `cargo run -p tda-core --release --example triangulation_small`.
On macOS this reads the process's retired-instruction count with
`proc_pid_rusage(RUSAGE_INFO_V4)` before and after each batch. It warms up
100 calls and reports the median and min–max of seven batches of 2,000 calls
at 10, 30, 100 and 300 weighted sites. Inputs use the same xorshift and seed
as the historical weighted Geogram comparison; weights lie in [0, 0.002).
The measured operation is the public 3D regular-triangulation wrapper,
including preparation, allocation and result destruction. Input generation
and printing are outside the counter interval. The counter-read overhead is
included (two reads per 2,000 calls); no wall-clock timing is reported.
Save a binary for each revision and run them in alternating order.

The `triangulation_small_order` integration test compares the complete,
uncanonicalized outputs for every size 4..64: both priority modes' ordered
tetrahedra and hidden flags, plus alpha simplices, facets and f64 value bits.
Families include random weighted, cospherical cube corners, coplanar,
repeated-position and collinear inputs. `--snapshot` on the example emits
the corpus for inspection; tests never regenerate the recorded fixture.
The fixture was recorded before the preparation optimizations.
See [small-input-2026-10-17.md](small-input-2026-10-17.md) for measurements.
