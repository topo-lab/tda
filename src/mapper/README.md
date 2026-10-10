# `src/mapper`

MIT clean-room **Mapper** instrument (Singh, Mémoli, Carlsson 2007). Pure
TypeScript: no WASM, nothing to `load()`, no import from `src/geom` or the
module wrapper. Its one import from the rest of the package is the
point-cloud type and check of `src/check.ts` (pure TypeScript), so this
directory can be split out with that file.

Entry point: `mapper(points, options)` in `compute.ts`, taking a point cloud
`{ coords, d }` and returning a `topolab.mapper.v1` record. Exported as
`@topolab/tda-wasm/mapper` only; the package root does not export it. A
wrong type is a `TypeError` and a value out of range a `RangeError`, each
naming the option.

| File | Step |
|------|------|
| `index.ts` | The exported surface: `mapper`, `MAPPER_SCHEMA_ID`, the record and option types, `PointCloud` |
| `types.ts` | The record (`MapperRecordV1`) and the `mapper` options (`MapperOptions`) |
| `lens.ts` | Scalar lenses: `coordinate` (one axis) and `user` (supplied channel) |
| `cover.ts` | `buildIntervalCover` (N closed intervals, overlap g, endpoint rule in the header comment), `pullBack` |
| `distance.ts` | Squared Euclidean distance on a flat array (kept here on purpose) |
| `cluster.ts` | The named, replaceable clustering step; `threshold_components` shipped |
| `nerve.ts` | One node per cluster, an edge per shared point; deterministic ids and order |
| `compute.ts` | Validation, the pipeline, and the record |

The functions of `lens.ts`, `cover.ts`, `distance.ts`, `cluster.ts` and
`nerve.ts` are internal: `index.ts` does not export them.

Start here:

- Algorithm and scope: [`docs/MAPPER_INSTRUMENT.md`](../../docs/MAPPER_INSTRUMENT.md)
- Record schema and the decisions taken at M2: [`docs/MAPPER_RECORD.md`](../../docs/MAPPER_RECORD.md)
- Tests: `test/mapper_cover.test.mjs`, `test/mapper_nerve.test.mjs`,
  `test/mapper_record.test.mjs`; fixture generator
  `test/fixtures/mapper/gen_mapper_fixtures.mjs`

Do not copy KeplerMapper, tda-mapper, or other third-party Mapper sources.
The hand-built toys in the tests are the oracle.
