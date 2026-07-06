# tda-wasm — SDD Specification

Spec-driven development contract. Changes land only if they satisfy a
requirement here (or amend this spec first).

- **Status:** v0.1.0, unpublished; OSS launch gated on founder go-public
- **License:** GPL-3.0-or-later (CGAL dD triangulation static-link — MUST NOT
  regress to a permissive license)
- **Spec date:** 2026-07-07

## 1. Purpose

GUDHI (C++) compiled to WebAssembly with a strict TypeScript wrapper:
persistent homology, complexes (Rips, alpha, Čech, cubical), diagram
distances, representations, and zigzag persistence — entirely client-side in
browser, worker, or Node.

## 2. Current state (as-is)

| Area | State |
|------|-------|
| API | `GudhiPersistentCohomology` (src/persistent_cohomology.ts) + helpers/types; single entrypoint src/index.ts |
| Build | scripts/build_ph.sh (em++, C++20; release = `-O3 -msimd128 -fwasm-exceptions ASSERTIONS=0`), ~788 KB wasm |
| Tests | 17 files / ~157 cases incl. ground truth vs Python GUDHI — **but `npm test` globs `test/*.test.mjs` and silently skips 35 tests in `index.test.js` + `types.test.js`** |
| CI | .github/workflows/ci.yml builds from source + runs tests + release-tarball on tag; Node 20 only (docs claim 18/20); no lint/typecheck step; no npm publish step |
| Packaging | `files` + `.npmignore` both present; no `exports` map; CHANGELOG not in the published files; CHANGELOG has no dated 0.1.0 section |
| Doc drift | "Rips temporarily disabled" comments (build_ph.sh:9, persistent_cohomology.cpp:39) are false; CLAUDE.md references nonexistent alpha_wasm.cpp / build.sh / `gudhi-wasm` package name; README zigzag docblocks import `'gudhi-wasm'` |
| Known perf | Rips path marshals every simplex into JS (1.3M objects at n=200) → ~150x native gap; handle-based API (#6) is the deferred fix |
| Numerics | Inexact `Epick_d` kernel (documented); Wasserstein is greedy approximation (documented) |

## 3. Functional requirements

- **FR-1 API stability.** The exported surface in src/index.ts is the public
  contract; breaking changes require a minor bump pre-1.0 and a CHANGELOG
  entry with migration notes.
- **FR-2 Correctness.** Every compute path has a ground-truth test against
  Python GUDHI outputs. Top-dimension homology is never silently dropped
  (`persistence_dim_max` regression suite guards #2/#3).
- **FR-3 Memory safety.** Every method that creates Emscripten vectors
  deletes them in try/finally. No API returns a live WASM handle (until FR-5
  introduces explicit, documented handles).
- **FR-4 Environments.** Works in browser, worker, and Node ≥18 (ESM).
- **FR-5 Handle-based complex API (planned, #6).** Keep complexes WASM-side
  behind an opaque handle so persistence/representations run without
  marshalling simplices to JS. Explicit `free()`; docs must cover lifetime.

## 4. Non-functional requirements

- **NFR-1 License integrity.** GPL-3.0-or-later everywhere (package.json,
  headers, THIRD_PARTY_LICENSES). Never publish under MIT.
- **NFR-2** Release wasm ships with assertions off, SIMD + wasm-exceptions
  on; a size-mode build stays available.
- **NFR-3** Strict TS (`noUncheckedIndexedAccess`, `exactOptionalPropertyTypes`)
  stays enabled.
- **NFR-4** Published package must be consumable without building: `dist/`
  complete, correct `exports` map, types resolve under `moduleResolution:
  bundler` and `node16`.
- **NFR-5** Benchmarks (benchmarks/) rerun in-container for any perf claim
  published in README.

## 5. Verification

- **V-1** `npm test` runs **all** suites (fix the glob) and CI runs `npm test`
  + typecheck; red blocks merge and publish (`prepublishOnly`).
- **V-2** CI matrix covers the Node versions the README advertises.
- **V-3** `npm pack` audit before each release: tarball contains dist, README,
  CHANGELOG, LICENSE, THIRD_PARTY_LICENSES; installs and imports cleanly in a
  scratch project.
- **V-4** Tagged release pipeline publishes to npm with provenance (once
  go-public is flipped).

## 6. Proposed updates (ranked)

1. **Fix the test glob** so index.test.js/types.test.js (35 tests) gate
   `npm test`, CI, and `prepublishOnly`. Highest value; silent coverage hole.
2. **Cut a real 0.1.0**: dated CHANGELOG section, add `exports` map, resolve
   `files`/`.npmignore` duplication, include CHANGELOG in the tarball, add
   tag-triggered `npm publish --provenance` to CI.
3. **Purge stale docs**: remove the false "Rips disabled" comments, rewrite
   CLAUDE.md to the current build/file/package names, fix `'gudhi-wasm'` →
   `'tda-wasm'` imports in README + zigzag docblocks.
4. **Handle-based complex API (#6)** — the ~150x Rips marshalling fix (FR-5).
   Biggest performance win; larger effort; target v0.2.0.
5. **OSS scaffolding**: CONTRIBUTING.md, issue/PR templates, Node-version CI
   matrix, confirm final org name in repository URLs before publish (npm
   metadata does not redirect after an org rename).

## 7. Out of scope

- Exact-kernel (Epeck_d + GMP/MPFR-in-WASM) builds — documented caveat stands.
- Exact optimal-transport Wasserstein — greedy approximation is documented.
