# GUDHI upstream test harvest — codex-gudhi

This batch is useful but **not an exhaustive harvest**. The manifest distinguishes
converted inputs from genuine API exclusions and unconverted inventory.
No engine code was changed, and no upstream code or comments were imported.

Package: GUDHI, latest release `tags/gudhi-release-3.13.0`.
Release commit: `5dbe510bed5d8d700ec7243fd915769fb67964a2`.
The default Python had no GUDHI; a research-local venv runs GUDHI 3.13.0.
Tutorial HEAD is pinned in the manifest/source inventory.

Found: 585 source files and 505 named tests in the release/tutorial inventory.
Observed: 484 runtime outputs from 157 passing upstream Python tests, plus
supplementary examples, tutorial states, C++ data and bundled synthetic datasets.
Deduplicated: 266 case records — 232 runnable cases (231 agreeing, one explicit
known disagreement), and 34 out-of-scope input records.

| Concept | Runnable cases |
| --- | ---: |
| alpha | 10 |
| betti | 2 |
| bottleneck | 90 |
| cech | 3 |
| cubical | 36 |
| delaunayCech | 6 |
| image | 1 |
| landscape | 4 |
| persistence | 37 |
| rips | 9 |
| wasserstein | 24 |
| witness | 9 |
| zigzag | 1 |

Weighted and unweighted alpha are both included. Betti fixtures exercise both
`bettiNumbers` and `bettiCurve`. The one known disagreement is the Delaunay–Čech
square diagonal: both triangulations satisfy the exact definition and their
persistence diagrams agree. Full input, both outputs and the rational analysis
are in `test/fixtures/upstream/gudhi/DISAGREEMENTS.md`.

Expected outputs are recorded from GUDHI, except zigzag's exact C++ assertions.
The Čech adapter is original glue compiled against pinned upstream headers.
The witness adaptations explicitly change independent landmark/witness sets to
a common cloud compatible with our API; the original unsupported inputs remain
in the manifest. Radius, landscape and image convention changes are stated per case.
Persistence endpoints, combinatorics, Betti/zigzag indices and exact bottleneck
critical values are compared exactly. Alpha/Čech/Delaunay–Čech values use 2^-44
relative tolerance with exact zero. Other floating calculations use 1e-12 relative.

Only small synthetic bundled datasets covered by the repository MIT licence
were retained. COIL and other unreviewed external/tutorial collections were not
redistributed. Source-specific example licences and the upstream MIT notice are
retained. Upstream checkouts and the venv are ignored local research inputs.

Coverage limits: 28 source files have converted cases; 17 source files are
classified outside our API; 540 inventory entries have not yet been converted.
Those 540 include documentation/build files as well as remaining numerical
sources; they are not a count of missing numerical cases. Most remaining C++
unit tests, documentation examples, other tutorial notebooks and paper numbers
still need case-level review. HAL denied access to the original GUDHI paper;
no numerical paper claims were inferred. This batch does not satisfy the request
for exhaustive source-by-source conversion.

Validation: `node scripts/run_test_files.mjs test/upstream_gudhi.test.mjs`
passed 233 tests (232 cases plus manifest integrity). The required full gate runs
at the final checked-out commit, with the absolute gate path supplied in the task.
No push or PR was made.

Head SHA and gate result: [final-head.txt](codex-gudhi/final-head.txt) and
[gate-result.json](codex-gudhi/gate-result.json) are written after the report
commit, so they can contain the exact final SHA without a self-referential commit.
These local evidence files are deliberately ignored; the full gate transcript is
`codex-gudhi/gate.log`. A successful handoff requires `exit_code: 0` in that result.
The final response also records the exact SHA and gate outcome.

Reproduction (from the repository root): create the venv under this research
folder; install `gudhi==3.13.0 numpy scipy POT scikit-learn pytest eagerpy matplotlib`;
clone the release and tutorial repositories at the recorded commits into the ignored
`upstream` and `tutorials` directories; run `build_cech.py`, `harvest.py`,
`supplement.py`, `convert.py`, `check.mjs`, and `finalize.py`, in that order.
Use `MPLBACKEND=Agg` for Python runs. Then use the repository test-file runner.
The C++ adapter build currently uses Homebrew's CGAL/Eigen/GMP/MPFR include and
library prefixes; this is local recording infrastructure, not a test dependency.
