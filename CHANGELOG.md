# Changelog

All notable changes and fixes to this project are documented in this file.

## [Unreleased]

### 2026-08-24

#### Changed
- **License: GPL-3.0-or-later → MIT.** CGAL has been removed entirely. The
  weighted (regular) triangulation now comes from the vendored, BSD-3-Clause
  [Geogram Delaunay PSM](https://github.com/BrunoLevy/geogram.psm.Delaunay)
  (`third_party/geogram_delaunay`), and the remaining geometry — min
  enclosing balls (Welzl), weighted alpha filtration values, Čech complex,
  and an exact bottleneck distance — is original MIT code in `src/geom/`,
  developed test-first against the previous CGAL-backed binary as oracle
  (identical simplices, filtration values within 1e-9; 66 native tests under
  ASan/UBSan plus the full JS suite).
- `computeBottleneckDistance` is now always exact; the `epsilon`
  approximation parameter is accepted but ignored (an exact result satisfies
  any requested tolerance).
- Degenerate weighted-alpha inputs (coplanar, collinear, coincident, fewer
  than 4 points) are handled by dedicated lower-dimensional code paths
  (Geogram `BPOW2d`, a 1D regular triangulation, max-weight vertex),
  matching the previous CGAL behavior.

#### Added
- `test/native/`: zero-dependency C++ TDD harness for the geometry module
  (`run.sh`; ASan/UBSan; oracle fixtures generated from the prior release's
  binary via `gen_*_fixture.mjs`).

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
  (GUDHI Python 3.12.0) — the old reference data had the same bug baked in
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
- CI workflow (typecheck, build, dist-sync check, tests on Node 18/20).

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
