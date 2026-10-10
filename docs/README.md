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
| [MAPPER_INSTRUMENT.md](./MAPPER_INSTRUMENT.md) | Mapper instrument: product framing and clean-room algorithm outline |
| [MAPPER_RECORD.md](./MAPPER_RECORD.md) | `topolab.mapper.v1` record shape and M1/M2 decisions |

## Generated

`docs/api/` is the TypeDoc reference for the public surface (`src/index.ts`).
It is not committed; build it with `npm run docs`. The README's own API
Reference section is generated from the same source by `npm run docs:api`.

## At repository root

| Document | Topic |
|----------|--------|
| [SPEC.md](../SPEC.md) | Package specification |
| [WASM_HONESTY.md](../WASM_HONESTY.md) | What the WASM build does and does not claim |
