# Docs index

Design notes under `docs/`, and the documents at the repository root.

## Under `docs/`

| Document | Topic |
|----------|--------|
| [RIPS_REPRESENTATIVES.md](./RIPS_REPRESENTATIVES.md) | Representative cycles and cocycles of Rips bars: what they are, what is checked, measured cost |
| [VOLUME_OPTIMAL_CYCLE.md](./VOLUME_OPTIMAL_CYCLE.md) | Volume-optimal cycles (experimental MVP) |
| [COUPLED_ALPHA_2D.md](./COUPLED_ALPHA_2D.md) | Planar coupled alpha complex of a two-colour cloud: definition, solver, conventions, limits, tests, use with the ladder engine |
| [LADDER.md](./LADDER.md) | Commutative ladders (`@topolab/tda/ladder`): exact decomposition on CL(n), n ≤ 4, the interval approximation and the connected persistence diagram |
| [NUMERICAL_CONTRACTS.md](./NUMERICAL_CONTRACTS.md) | Numerical contracts: pair identity, distance units and tolerances, experimental scopes, how to regenerate references |
| [REFERENCES.md](./REFERENCES.md) | Papers implemented, derived software, external test oracles |

## Generated

`docs/api/` is the TypeDoc reference for the public surface (`src/index.ts`
and `src/ladder.ts`). It is not committed; build it with `npm run docs` (CI
builds it on every pull request and push to main, with warnings as errors). The
README's own API Reference section is generated from the JSDoc of
`src/index.ts`, `src/ladder.ts` and `src/experimental.ts` by
`npm run docs:api`.

## At repository root

| Document | Topic |
|----------|--------|
| [CHANGELOG.md](../CHANGELOG.md) | Changes from the first public release on |
| [THIRD_PARTY_LICENSES.md](../THIRD_PARTY_LICENSES.md) | Third-party code in the modules and its notices |
| [CONTRIBUTING.md](../CONTRIBUTING.md) | Build, test, and the oracle and fixture rules |
| [SECURITY.md](../SECURITY.md) | Reporting a vulnerability |
