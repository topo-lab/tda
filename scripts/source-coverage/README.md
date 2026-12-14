# Source coverage in the local gate

Run the local gate on a clean commit with the full test flags and reference environments. In addition to the build toolchain it needs cargo-llvm-cov, rustup's llvm-tools-preview, Python 3.10 and 3.14 via uv, and a macOS Python shared library for the embedding tests. The wasm32 reader checks the pinned LLVM 22 data layout with two controls. Only those isolated Wasm profiles use rustc's unstable switch to omit the unavailable profiler runtime.

The gate writes coverage/report.json and coverage/summary.txt in its logs. A passing collection means the tests and consistency checks succeeded. The separate **complete** field requires exact equality for lines, regions or branches, and functions in all four scopes. No rounded percentage determines eligibility.

The original workspace and extension summaries supply the denominators. Per source function, reproduce the tool's best single instantiation and compare to the exported totals for every file. Then accept a hit from any instantiation at the same file and owner. Keep repeated region occurrences distinct. For different target maps require matching unique spans down to both columns. The input tree is checked against Git, including symlink targets. Extra test-only code is kept in its own exports. Each source profile runs in the same clone.

See instantiations.tsv for partially executed or uncalled compiled copies, witnesses.tsv for each original miss and its evidence, and residual.tsv for remaining counts. TypeScript uses the c8 report including the generated ladder module. Negative CLI tests run on byte-checked disposable copies. Python uses coverage.py across both ABIs.

V8 can divide a branch differently when recording a standalone invocation.
Keep both the standalone CLI report and a second c8 report that includes
the original executions of the same three scripts, mapped to the byte-identical
fixture paths. Require unique matching branch coordinates in at least one
report. Neither map changes the primary denominator.

The native step also runs the entire core library test suite in release
mode. This exercises behavior specific to builds without debug assertions,
including the binary field's implicit nonzero coefficient. The original
debug suite is still mandatory. The optimized run can supply a hit under
the same source matching rules as the other additional profiles.

The separate diagram_limits export tests propagation of solver refusal.
Its test executable compiles the pinned files unchanged and injects the
public one-pivot option at construction for one test thread only. A normal
solve on either side verifies the zero-distance answer. This demonstrates
that the error reaches both Wasserstein callers. It does not demonstrate
that production's automatic pivot budget can be exhausted. The regular
oracle and workspace profiles still run independently with their defaults.

LLVM can report a larger covered count from one compilation and a
larger total from another. The baseline uses both maxima. Where they
come from different copies, require the shorter map to be a subset of
the wider one. Preserve all shorter-map hits, initially mark the extra
coordinates as misses, and use the ordinary witness check for each.
Reject incompatible layouts and verify every baseline against LLVM's
own file totals before computing any merged coverage.
