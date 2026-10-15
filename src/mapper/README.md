# `src/mapper`

MIT clean-room **Mapper** instrument (Singh, Mémoli, Carlsson 2007). The
TypeScript here checks the options, copies the lens values and assembles the
record; the cover, pull-back, clustering and nerve run in the Rust core
(`rust/tda-core/src/mapper`, since 2026-10-15), one call into the package's
WebAssembly module, so `await load()` comes first. Its imports from the rest
of the package are the point-cloud type and check of `src/check.ts` and the
loader `src/load.ts`.

Entry point: `mapper(points, options)` in `compute.ts`, taking a point cloud
`{ coords, d }` and returning a `topolab.mapper.v1` record. Exported as
`@topolab/tda-wasm/mapper` only (with the root's `load`); the package root
does not export it. A wrong type is a `TypeError` and a value out of range a
`RangeError`, each naming the option.

| File | Step |
|------|------|
| `index.ts` | The exported surface: `mapper`, `load`, `MAPPER_SCHEMA_ID`, the record and option types, `PointCloud` |
| `types.ts` | The record (`MapperRecordV1`) and the `mapper` options (`MapperOptions`) |
| `lens.ts` | Scalar lenses: `coordinate` (one axis) and `user` (supplied channel): checks and the copy of the values |
| `cover.ts` | The checks of `cover.intervals` and `cover.overlap` |
| `cluster.ts` | The named, replaceable clustering step: checks; `threshold_components` shipped |
| `compute.ts` | Validation, the module call, and the record |

The computation, in `rust/tda-core/src/mapper/mod.rs`: the lens range, the
interval cover (endpoint rule above `interval_cover`), the pull-back, the
`threshold_components` clustering and the nerve. The functions of `lens.ts`,
`cover.ts` and `cluster.ts` are internal: `index.ts` does not export them.

Start here:

- Algorithm and scope: [`docs/MAPPER_INSTRUMENT.md`](../../docs/MAPPER_INSTRUMENT.md)
- Record schema and the decisions taken at M2: [`docs/MAPPER_RECORD.md`](../../docs/MAPPER_RECORD.md)
- Tests: `test/mapper_cover.test.mjs`, `test/mapper_nerve.test.mjs`,
  `test/mapper_record.test.mjs`, `test/mapper_oracle.test.mjs` (records of
  the TypeScript before the port), `test/mapper_differential.test.mjs`
  (against that TypeScript, kept in `test/fixtures/mapper_rust/reference.mjs`);
  fixture generator `test/fixtures/mapper/gen_mapper_fixtures.mjs`

Do not copy KeplerMapper, tda-mapper, or other third-party Mapper sources.
The hand-built toys in the tests are the oracle.
