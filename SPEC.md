# tda-wasm — SDD Specification

Spec-driven development contract. Changes land only if they satisfy a requirement here (or amend this spec first).

- **Status:** v0.1.0 unpublished; private repo; OSS launch gated on founder go-public
- **License:** GPL-3.0-or-later (CGAL dD triangulation static-link — MUST NOT regress to a permissive license)
- **Spec date:** 2026-08-23 (Hera and source-coverage truth-up)

## 1. Purpose

Unofficial WebAssembly build of selected GUDHI TDA algorithms, plus a few manual C++ paths. This is not a complete GUDHI port.

GUDHI-native (stable): alpha, Cech, cubical, persistent cohomology, bottleneck, zigzag (insert and remove). Experimental: GUDHI-native Rips (`Rips_complex`, with an explicitly named manual simplex-tree fallback), Hera optimal-transport Wasserstein (with explicitly named greedy fallbacks), Betti curves, landscapes, and persistence images.

Client-side in browser, worker, or Node. GUDHI/Inria credit + GPL-3.0-or-later.

## 2. Current state (as-is)

API: GudhiPersistentCohomology; package.json exports map exists.
Build: scripts/build_ph.sh, currently 868 KiB wasm.
Tests: Wasserstein has Hera-vs-greedy differential coverage. Zigzag JSON GT is insert-only SimplexTree. Alpha golden is weighted 3D (29 simplices).
CI: Node 20 only. Headers GUDHI 3.11.0 vs Python GT 3.12.0; do not claim they match.
Packaging: Release v0.1.0 asset tda-wasm-dist.tar.gz. Not on the public package registry.
Docs: README honesty pass 2026-08-17.
Known gap: Rips marshalling (issue 6). Not a speed boast.
Numerics: Epick_d inexact. Default Wasserstein uses Hera's auction-based OT implementation with its default 0.01 relative-error tolerance; `*Greedy` methods are approximate fallbacks.

## 3. Functional requirements

FR-1 API stability: exported surface is the public contract; breaking changes need a minor bump pre-1.0 and CHANGELOG.
FR-2 Correctness: GUDHI-native paths have Python GUDHI ground truth where claimed. Default Wasserstein uses Hera and is differential-tested against the explicitly named greedy fallback. Zigzag JSON GT is insert-only. Top-dimension homology is never silently dropped (persistence_dim_max guards issues 2 and 3).
FR-3 Memory safety: Emscripten vectors deleted in try/finally.
FR-4 Environments: browser, worker, Node >=18 ESM. CI currently tests Node 20 only.
FR-5 Handle-based complex API planned (issue 6).

## 4. Non-functional requirements

NFR-1 GPL-3.0-or-later. Never publish under MIT.
NFR-2 Release wasm: assertions off, SIMD + wasm-exceptions on.
NFR-3 Strict TypeScript stays enabled.
NFR-4 After go-public, the package must be consumable without building.
NFR-5 Do not publish private benchmark tables on the public web.

## 5. Verification

V-1 test + typecheck. Publish scripts wait on founder go-public.
V-2 CI is Node 20 only. Do not claim an 18/20 matrix until it exists.
V-3 Pack audit before a real public release.
V-4 Provenance publish only after go-public.

## 6. Proposed updates (ranked)

1. Founder go-public: public GitHub and package launch. Until then README must not recommend a working registry install.
2. Handle-based complex API (issue 6). Target v0.2.0.
3. Optional later: benchmark the Hera-enabled Wasserstein path.
4. OSS scaffolding after the repo is public.

## 7. Out of scope

- Exact-kernel (Epeck_d) builds.
- The explicitly named Wasserstein `*Greedy` fallbacks are not optimal transport.
- Claiming a complete GUDHI port.
