# `src/mapper`

MIT clean-room **Mapper** instrument (Singh, Mémoli, Carlsson 2007). Pure
TypeScript: no WASM, no `initialize()`, no import from `src/geom` or the
GUDHI wrapper, so this directory can stand alone or be split out.

Entry point: `computeMapper(points, dimension, options)` in `compute.ts`,
returning a `topolab.mapper.v1` record. Exported from the package root and
as `tda-wasm/mapper`.

| File | Step |
|------|------|
| `types.ts` | The record (`MapperRecordV1`) and the `computeMapper` options |
| `lens.ts` | Scalar lenses: `coordinate` (one axis) and `user` (supplied channel) |
| `cover.ts` | `buildIntervalCover` (N closed intervals, overlap g, endpoint rule in the header comment), `pullBack` |
| `distance.ts` | Squared Euclidean distance on a flat array (kept here on purpose) |
| `cluster.ts` | The named, replaceable clustering step; `threshold_components` shipped |
| `nerve.ts` | One node per cluster, an edge per shared point; deterministic ids and order |
| `compute.ts` | Validation, the pipeline, and the record |

Start here:

- Algorithm and scope: [`docs/MAPPER_INSTRUMENT.md`](../../docs/MAPPER_INSTRUMENT.md)
- Record schema and the decisions taken at M2: [`docs/MAPPER_RECORD.md`](../../docs/MAPPER_RECORD.md)
- Tests: `test/mapper_cover.test.mjs`, `test/mapper_nerve.test.mjs`,
  `test/mapper_record.test.mjs`; fixture generator
  `test/fixtures/mapper/gen_mapper_fixtures.mjs`

Do not copy KeplerMapper, tda-mapper, or other third-party Mapper sources.
The hand-built toys in the tests are the oracle.
