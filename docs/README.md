# Docs index

Design and honesty notes that live under `docs/`, plus the package-level
specification and WASM honesty files at the repository root.

## Under `docs/`

| Document | Topic |
|----------|--------|
| [RIPS_REPRESENTATIVES.md](./RIPS_REPRESENTATIVES.md) | Representative cycles and cocycles of Rips bars: what they are, what is checked, measured cost |
| [VOLUME_OPTIMAL_CYCLE.md](./VOLUME_OPTIMAL_CYCLE.md) | Volume-optimal cycles (experimental MVP) |
| [MJS_COVERAGE.md](./MJS_COVERAGE.md) | Map of `src/geom/` headers to WASM / native tests (not a coverage claim) |
| [ZIGZAG_BACKEND.md](./ZIGZAG_BACKEND.md) | Zigzag: the FastZigzag engine (the only one since 2026-10-05), the GUDHI path it replaced, licence wall, measurements |
| [MAPPER_INSTRUMENT.md](./MAPPER_INSTRUMENT.md) | Mapper: what `computeMapper` computes, the clean-room algorithm, scope and honesty notes |
| [MAPPER_RECORD.md](./MAPPER_RECORD.md) | `topolab.mapper.v1` record shape and M1/M2 decisions |
| [COUPLED_ALPHA_2D.md](./COUPLED_ALPHA_2D.md) | Planar coupled alpha complex of a two-colour cloud: definition, solver, conventions, limits, tests, use with the ladder engine |
| [LADDER.md](./LADDER.md) | Commutative ladders (`tda-wasm/ladder`): exact decomposition on CL(n), n ≤ 4, the interval approximation and the connected persistence diagram |
| [NUMERICAL_CONTRACTS.md](./NUMERICAL_CONTRACTS.md) | Numerical contracts: pair identity, distance units and tolerances, experimental scopes, how to regenerate references |
| [REFERENCES.md](./REFERENCES.md) | References and provenance: vendored and derived software, papers implemented, external test oracles |
| [ELLIPSOID_ELLPHI_ORACLE.md](./ELLIPSOID_ELLPHI_ORACLE.md) | Ellipsoid complexes: the `t-uda/ellphi` (MIT) oracle and how the fixtures use it |

## Generated

`docs/api/` is the TypeDoc reference for the public surface (`src/index.ts`
and `src/ladder.ts`). It is not committed; build it with `npm run docs` (CI
builds it on every pull request and push to main, with warnings as errors). The
README's own API Reference section is generated from the same source by
`npm run docs:api`.

## At repository root

| Document | Topic |
|----------|--------|
| [SPEC.md](../SPEC.md) | Package specification |
| [WASM_HONESTY.md](../WASM_HONESTY.md) | What the WASM build does and does not claim |
| [CHANGELOG.md](../CHANGELOG.md) | Changes, with measured sizes and timings |
| [THIRD_PARTY_LICENSES.md](../THIRD_PARTY_LICENSES.md) | What is compiled into the module, and the external tools used only as test oracles |
| [CONTRIBUTING.md](../CONTRIBUTING.md) | Build, test, and the oracle and fixture rules |
| [SECURITY.md](../SECURITY.md) | Reporting a vulnerability |
