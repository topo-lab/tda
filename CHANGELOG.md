# Changelog

All notable changes and fixes to this project are documented in this file.

## [0.2.0] - 2026-08-27

Minor bump: the license change is a breaking change for consumers who relied on
the GPL terms, and pre-1.0 the repo's convention is a minor bump for that.

### Changed
- **License: GPL-3.0-or-later → MIT.** CGAL has been removed entirely — from
  the alpha, Čech, bottleneck *and* witness paths. No CGAL header is included
  or compiled, and the build no longer accepts a `CGAL_INCLUDE_DIR`. The
  weighted (regular) triangulation now comes from the vendored, BSD-3-Clause
  [Geogram Delaunay PSM](https://github.com/BrunoLevy/geogram.psm.Delaunay)
  (`third_party/geogram_delaunay`), and the remaining geometry — min
  enclosing balls (Welzl), weighted alpha filtration values, Čech complex,
  an exact bottleneck distance, farthest-point subsampling and the weak
  witness complex — is original MIT code in `src/geom/`, developed test-first
  against the previous CGAL-backed binary as oracle (identical simplices,
  filtration values agreeing to ~3e-10 relative; 78 native tests under
  ASan/UBSan plus the full JS suite).
- The Euclidean weak witness complex is now `src/geom/witness_complex.hpp`, a
  transcription of GUDHI 3.11.0's `Witness_complex` enumeration onto flat
  coordinates (source headers cited in the file), driven by the
  farthest-point subsampling in `src/geom/sampling.hpp`. Output is unchanged:
  495 differential configurations against the CGAL build — ambient dimension
  1-4, 12-120 points, 3-15 landmarks, relaxation 0-5, dimension caps 1-3,
  integer grids and lattices where every squared distance is an exact tie, and
  duplicate-heavy clouds — produce identical simplex lists, ordering and
  filtration values.
- `computeBottleneckDistance` is now always exact; the `epsilon`
  approximation parameter is accepted but ignored (an exact result satisfies
  any requested tolerance).
- Degenerate weighted-alpha inputs (coplanar, collinear, coincident, fewer
  than 4 points) are handled by dedicated lower-dimensional code paths
  (Geogram `BPOW2d`, a 1D regular triangulation, max-weight vertex),
  matching the previous CGAL behavior.
- The default `computeWassersteinDistance` and
  `computeWassersteinDistanceForDimension` methods now use the selectively
  vendored Hera auction solver for optimal-transport matching. The former
  one-sided approximation remains available through explicitly named
  `computeWassersteinDistanceGreedy` and
  `computeWassersteinDistanceForDimensionGreedy` methods.
- The legacy Wasserstein fixture goldens did not change: q=1 remains `0.3`
  (change `0`) and q=2 remains `sqrt(0.03)` (change `0`) because its greedy
  matching was already optimal. A new adversarial fixture distinguishes the
  algorithms: Hera `4` vs greedy `6` for q=1 (difference `2`), and Hera
  `sqrt(10)` vs greedy `sqrt(26)` for q=2 (difference
  `1.936741853424405`).
- The default point-cloud and distance-matrix Rips methods now instantiate
  GUDHI 3.11.0 `Rips_complex` under Emscripten 4.0.15. The previously claimed
  Boost/Emscripten compile failure did not reproduce. The former manual
  simplex-tree expansion remains available through explicitly named `*Manual`
  methods and is differential-tested against the GUDHI-native path.

### Fixed
- `onRuntimeInitialized` is no longer invoked a second time manually after
  Emscripten has already called it.
- Wasserstein exponents below 1 (including `NaN`) are rejected in the
  TypeScript wrapper before allocating WASM vectors; the C++ entry points keep
  the same validation for direct embind callers.

### Docs
- SPEC.md NFR-1 now requires MIT and forbids reintroducing a copyleft
  dependency; it previously mandated GPL-3.0-or-later and forbade MIT.
  README, CLAUDE.md and WASM_HONESTY.md updated to describe `src/geom/` and
  Geogram instead of CGAL, and CGAL removed from the documented build
  prerequisites.
- Honesty pass: public package unpublished (no working registry install).
  Only GitHub Release v0.1.0 exists; asset is tda-wasm-dist.tar.gz
  (not v0.1.1 / tda-wasm-release.tar.gz). Rips remains labeled experimental.
  Wasserstein documented as Hera-backed OT with explicitly named greedy
  fallbacks. Removed all-GUDHI-algorithms claim.
  Quick Start uses stable weighted alpha, not unlabeled Rips.
  Zigzag JSON ground-truth fixture labeled insert-only (no deletions).
  Rips construction ratio labeled slower / marshalling-bound (not a speed boast).

### Tests
- Added differential tests between GUDHI-native and manual Rips construction,
  including dimension-zero and validation paths.
- Added an LLVM-instrumented Emscripten coverage build. The WASM module exports
  its raw profile bytes only in `BUILD_MODE=coverage`; `llvm-profdata` and
  `llvm-cov` report `src/persistent_cohomology.cpp` without treating wrapper
  coverage as C++ coverage.
- Added c8 source-map coverage for `src/*.ts`, including wrapper validation,
  initialization, backend-error wrapping, and cleanup paths.
- Added Hera-vs-greedy Wasserstein differential tests on identical inputs.
- Zigzag insert-only sequences labeled insert-only (not true zigzag).
- Alpha golden is weighted 3D (points + weights), not unweighted 4D.
- `test/native/`: zero-dependency C++ TDD harness for the geometry module
  (`run.sh`; ASan/UBSan; oracle fixtures generated from the prior release's
  binary via `gen_*_fixture.mjs`). 78 tests, including 12 for the witness
  complex against 20 recorded oracle cases (457 simplices).

### CI
- CI runs Node **20** only (not an 18/20 matrix; no dist-sync step).
  `package.json` engines remains `>=18`; SIMD/runtime floor is Node 16.4+.
  C++ headers in CI are GUDHI **3.11.0**; Python `ground_truth.json` for
  rips/bottleneck/zigzag was generated with GUDHI **3.12.0** — not the same.
- CI no longer downloads or stages CGAL headers, and runs `test/native/run.sh`
  before the WASM build.

## [0.1.0] - 2026-07-07

### 2026-06-12

#### Fixed
- **Essential classes in the complex's top dimension were dropped** (#2).
  All simplex-tree persistence computations (`computePersistence`,
  `computeBettiNumbers`, `computePersistentBettiNumbers`,
  `getPersistentPairs`, `computeBettiCurve`) now construct GUDHI's
  `Persistent_cohomology` with `persistence_dim_max=true`. Previously a
  3-cycle reported no H1 and an octahedron Rips complex no H2.
- **`computeBettiNumbers` returned wrong values below max filtration** (#3).
  Same root cause: the truncated simplex tree's top dimension was skipped
  entirely (a vertices-only tree reported `[0]` instead of `[3]`).
- Regenerated `test/ground_truth.json` with `persistence_dim_max=True`
  (GUDHI Python 3.12.0; CI C++ headers are GUDHI 3.11.0) — the old reference data had the same bug baked in
  (e.g. the unit square at threshold 1.0 was missing its essential H1 pair,
  and threshold 0.5 had no H0 pairs at all).

#### Added
- Regression tests for #2/#3 (`test/dim_max_regression.test.mjs`).
- **Containerized comparative benchmark suite** (`benchmarks/Dockerfile.bench`):
  tda-wasm vs native Python GUDHI vs ripser.py, all in one container on
  bit-identical datasets (shared LCG) with identical methodology. Report in
  `benchmarks/RESULTS_COMPARISON.md`; README Performance section now states
  honest cross-package ratios instead of wasm-only numbers.

#### Changed (build)
- **Release builds are now properly optimized**: `ASSERTIONS=0`, no
  `STACK_OVERFLOW_CHECK`, native WASM exceptions (`-fwasm-exceptions`
  replacing the JS-emulated catching path), and WASM SIMD (`-msimd128`).
  1.25–1.8x faster across all benchmarked operations; binary 1.0 MB → 788 KB.
  Debug builds keep assertions and stack checks. Browser floor rises to
  WASM-SIMD support: Chrome 91+, Firefox 89+, Safari 16.4+, Node 16.4+.

#### Fixed (wrapper)
- Stack overflow in `computePersistence` result assembly on diagrams with
  ~100k+ pairs (`Math.max(...spread)` replaced with a linear reduce). Hit in
  practice now that the #2 fix surfaces large essential-H2 families on
  complete 2-skeletons.

### 2026-06-11

#### Changed (Important)
- **License corrected from MIT to GPL-3.0-or-later.** The distributed WASM
  binary statically links CGAL's dD Triangulations package (GPL-3.0-or-later),
  used by the alpha complex, so the binary is a GPL derivative work and cannot
  be released under MIT. Added THIRD_PARTY_LICENSES.md with full attribution
  (GUDHI MIT, CGAL GPL/LGPL, Boost BSL-1.0, Eigen MPL-2.0, Emscripten MIT).
- Moved `typescript` from runtime dependencies to devDependencies.

#### Fixed
- **Memory leaks in the TypeScript wrapper.** All compute functions now release
  Emscripten vectors via try/finally on both success and error paths; loop
  temporaries (`SimplexData`, `VectorInt` handles) are explicitly deleted.
- `initialize()` now validates that all required WASM exports are present and
  throws a clear error listing missing exports instead of failing on first call.

#### Added
- Heap-growth regression test (`test/memory.test.mjs`).
- CI workflow (typecheck, build, tests on Node 20). Not a Node 18/20 matrix; no dist-sync step in the current workflow.

### 2025-11-15

#### Added
- **[demos/alpha_complex_visualization.html]** New interactive Plotly visualization demo
  - Computes alpha complex for circle and sphere samples using WebAssembly
  - Interactive 3D visualization with Plotly showing points and edges
  - Adjustable parameters: geometry type (circle/sphere/both), number of points, radius, weights
  - Real-time statistics showing simplex counts by dimension (0-3 simplices)
  - Responsive gradient UI with detailed result analysis
  - Demonstrates WASM computation on meaningful geometric samples
  - Note in demo clarifies that persistent homology is NOT included in WASM module

### 2025-11-12

#### Removed (Breaking Changes)
- **[demos/wasm_comparison_demo.html → demos/wasm_demo.html]** Removed mock Python comparison
  - Eliminated fake Python results that were simulating computation with hardcoded data
  - Removed misleading "Python vs WebAssembly" comparison UI
  - Converted to pure WebAssembly demo showcasing real computation
  - The demo now only shows actual WASM results, not fake comparisons
  - This was misleading users into thinking they were seeing real performance comparisons

- **[package.json]** Removed placeholder lint and format scripts
  - Removed `"lint": "echo 'Linting not configured yet...'"` placeholder
  - Removed `"format": "echo 'Formatting not configured yet...'"` placeholder
  - These scripts provided no value and cluttered the scripts section
  - If linting/formatting is needed in the future, proper tools should be configured

#### Changed
- **[demos/wasm_demo.html]** Completely redesigned demo to focus on WebAssembly capabilities
  - Updated title from "Python vs WebAssembly" to "WebAssembly Demo"
  - Simplified layout to single-column design
  - Updated chart to show simplex distribution instead of fake comparison
  - Improved styling for better chart readability with dark theme
  - Updated "About" section to accurately describe what the demo does

#### Rationale
The mock Python comparison was fundamentally dishonest - it pretended to show performance
comparisons between Python and WebAssembly, but the "Python" side was just hardcoded fake
data with a setTimeout delay. This could mislead users about actual performance characteristics.
The demo now honestly showcases WebAssembly computation without false comparisons.

### 2025-10-12

#### Added
- Created LICENSE file (MIT License)
- Added comprehensive .gitignore with proper patterns for:
  - Node.js dependencies
  - Build artifacts
  - TypeScript outputs
  - Editor configurations
  - OS-specific files
  - Environment variables
  - Testing and temporary files
- Added new npm scripts:
  - `build:ts` - Build TypeScript only
  - `clean` - Clean build artifacts and dependencies
  - `lint` - Placeholder for future ESLint integration
  - `format` - Placeholder for future Prettier integration

#### Fixed
- **[src/index.ts:8]** Corrected import path from `../../dist/alpha_wasm.mjs` to `../dist/alpha_wasm.mjs`
  - The previous path was incorrect and would fail module resolution
  - The correct relative path from src/ to dist/ is one level up, not two

- **[src/types.ts:37-39]** Added type declarations for WebAssembly module export
  - Added `createModule` function declaration
  - Added default export for better type inference
  - This provides proper TypeScript typing for the generated WASM module

- **[demos/python_alpha_demo.py:74]** Fixed Python f-string formatting errors:
  - Line 74: `{filtration".4f"}` → `{filtration:.4f}`
  - Line 129: `{point[0]".1f"}` → `{point[0]:.1f}` (and similar for other coordinates)
  - Line 148: `{i+1"2d"}. {dim"1d"}` → `{i+1:2d}. {dim:1d}`
  - These syntax errors would have caused runtime failures

- **[demos/ts_wrapper_demo.ts:1]** Removed invalid shebang `#!/usr/bin/env ts-node`
  - ts-node is not a standard shell interpreter
  - The script should be run via `npm run demo:ts` instead
  - Added clarifying comment about proper usage

- **[package.json:10-20]** Improved npm scripts:
  - Fixed `build:wasm` to include `chmod +x` for build.sh
  - Simplified `demo:wasm` command (removed echo that would never execute)
  - Added missing convenience scripts for development workflow

- **[.gitignore]** Completely rewrote .gitignore for comprehensive coverage:
  - Was missing many important patterns
  - Now properly ignores TypeScript build outputs
  - Includes editor and OS-specific files
  - Follows modern Node.js project best practices

#### Repository Structure Issues Identified

The following issues were identified but not automatically fixed:

1. **Not a Git Repository**: The directory is not initialized as a git repository despite having a .gitignore file
   - Fix: Run `git init` to initialize the repository

2. **Missing node_modules**: Dependencies are not installed in the root project
   - Fix: Run `npm install` to install TypeScript and related dependencies

3. **TypeScript Compiler Not Available**: Cannot run type checking without dependencies
   - Fix: Run `npm install` first, then `npm run typecheck`

4. **Multiple Sub-projects**: The repository contains multiple independent projects:
   - Root project (TypeScript wrapper for WASM)
   - `alpha-complex-demo/` (React/Vite demo with its own package.json)
   - May benefit from monorepo structure or clearer separation

5. **Missing Build Verification**: Unable to verify if WASM build works without Emscripten SDK
   - Requires: Emscripten SDK, GUDHI headers, CGAL headers
   - Fix: Follow build instructions in README.md

#### Recommendations for Future Improvements

1. **Add ESLint Configuration**: For consistent TypeScript/JavaScript code style
2. **Add Prettier Configuration**: For automatic code formatting
3. **Add Testing Framework**: Jest or Vitest for unit tests
4. **Add CI/CD Pipeline**: GitHub Actions for automated testing and building
5. **Consider Monorepo Structure**: Use tools like pnpm workspaces or Turborepo
6. **Add Contributing Guidelines**: CONTRIBUTING.md with development workflow
7. **Add Issue Templates**: For bug reports and feature requests
8. **Improve Documentation**: Add API documentation with TypeDoc
9. **Add Example Projects**: More comprehensive usage examples
10. **Version Management**: Consider semantic-release for automated versioning

#### Summary of Changes

**Total Files Modified**: 6
- src/index.ts
- src/types.ts
- demos/python_alpha_demo.py
- demos/ts_wrapper_demo.ts
- package.json
- .gitignore

**Total Files Created**: 2
- LICENSE
- CHANGELOG.md

**Critical Issues Fixed**: 7
- Import path error (would break TypeScript compilation)
- Python syntax errors (would cause runtime crashes)
- Missing LICENSE file (required for open source)
- Incomplete .gitignore (would commit unnecessary files)
- Invalid shebang (would confuse users)
- Missing type declarations (would cause type errors)
- Incomplete package.json scripts (reduced developer efficiency)
