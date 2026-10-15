# `topolab.mapper.v1` — Mapper record schema

Standalone schema for Mapper instrument output. This package does **not**
ship `FILTRATION_RECORD` / `topolab.filtration.v1`; when that record lands,
keep field naming parallel where it helps (top-level `schema`, `provenance`,
stable id strings) but **do not fork** Mapper into the filtration record —
Mapper is a separate instrument class.

- **Status:** M2 — emitted by `mapper` (`src/mapper/compute.ts`);
  every field below is written by that function. No separate runtime
  validator: the emitter is the only producer and its output is pinned in
  `test/mapper_record.test.mjs`.
- **Types:** `src/mapper/types.ts` (record and `mapper` options)
- **Algorithm and scope:** [`MAPPER_INSTRUMENT.md`](./MAPPER_INSTRUMENT.md)
- **Decisions taken at M2** where this document was silent or ambiguous are
  listed at the end, with the reason for each.

## Design rules

1. Top-level `"schema": "topolab.mapper.v1"` is mandatory.
2. Point membership is by **zero-based indices** into the caller’s point cloud
   (point `i` is `coords[i·d .. (i + 1)·d)`; the same convention intended for
   filtration-record representatives).
3. The MVP nerve is a **1-skeleton**: `nodes` + `edges`. Higher faces stay out
   of v1 until a deliberate schema bump.
4. Every run records `lens`, `cover`, and `cluster` so a playhead or replay can
   regenerate semantics without guessing defaults.
5. `provenance` is required for honesty (engine, git/version when known, method
   ids). Omit secrets; do not embed absolute maintainer paths.

## JSON shape

```json
{
  "schema": "topolab.mapper.v1",
  "lens": {
    "method": "coordinate",
    "dimension": 1,
    "params": { "axis": 0 },
    "values": [0.1, 0.2, 0.15]
  },
  "cover": {
    "kind": "cubical",
    "dimension": 1,
    "intervals": 10,
    "overlap": 0.3,
    "range": { "min": [0.0], "max": [1.0] },
    "sets": [
      { "id": 0, "bounds": [[0.0, 0.13]] }
    ]
  },
  "cluster": {
    "method": "threshold_components",
    "params": { "epsilon": 0.05 }
  },
  "nerve": {
    "dimension": 1,
    "nodeCount": 2,
    "edgeCount": 1
  },
  "nodes": [
    {
      "id": 0,
      "coverSet": 0,
      "members": [0, 2],
      "size": 2
    },
    {
      "id": 1,
      "coverSet": 1,
      "members": [1, 2],
      "size": 2
    }
  ],
  "edges": [
    { "source": 0, "target": 1, "weight": 1 }
  ],
  "provenance": {
    "engine": "@topolab/tda-wasm",
    "instrument": "mapper",
    "milestone": "M2",
    "version": null,
    "gitDescribe": null,
    "notes": "Nerve (1-skeleton) of the clustered pull-back of a 1D interval cover. Depends on the lens, the cover and the clusterer; another cover is another picture. Not persistent homology."
  }
}
```

Top-level keys are emitted in exactly this order, and every nested object in
the order its table below lists, so `JSON.stringify` of two runs on the same
input is byte-identical.

## Field reference

### `schema` (string, required)

Constant: `"topolab.mapper.v1"`.

### `lens` (object, required)

| Field | Type | Meaning |
|-------|------|---------|
| `method` | string | Lens id. Shipped: `"coordinate"` (one ambient axis) and `"user"` (caller-supplied channel). `"pca1"`, `"density"` and the like are not shipped; compute them on the caller's side and pass them as `"user"` with a `name`. |
| `dimension` | number | Ambient dimension of the lens image (`1` for MVP) |
| `params` | object | `{ "axis": k }` for `coordinate`; `{ "name": "…" }` for `user` when the caller gave one, else `{}` |
| `values` | number[] \| null | Materialized \(f(x_i)\), length \(n\). `mapper` always emits it (a playhead needs it to paint the cover). A consumer may strip it from a compact export; the schema keeps it optional for that reason only. |

For `dimension > 1`, `values` may become a flattened row-major length \(n \cdot d\)
array in a later revision; MVP stays scalar.

### `cover` (object, required)

| Field | Type | Meaning |
|-------|------|---------|
| `kind` | string | `"cubical"` for the shipped path |
| `dimension` | number | Cover parameter-space dimension (matches lens for MVP) |
| `intervals` | number \| number[] | Bin count per axis (`number` when `dimension === 1`); a positive integer |
| `overlap` | number \| number[] | Overlap fraction \(g \in [0, 1)\) per axis. `0` is allowed: intervals then meet at shared endpoints, and a point exactly on one belongs to both. |
| `range` | object | `{ min: number[], max: number[] }` — the lens range \([\min f, \max f]\); always derived from the data, never caller-supplied |
| `sets` | array | The cover sets, each `{ id, bounds }` where `bounds` is per-axis `[lo, hi]`, **closed**. `mapper` always emits them; empty sets (no point pulled back) are still listed. |

Endpoint rule (the contract, pinned by `test/mapper_cover.test.mjs`; the same
text sits above `interval_cover` in `rust/tda-core/src/mapper/mod.rs`, until
2026-10-15 above `buildIntervalCover` in `src/mapper/cover.ts`): with
\(L = \max - \min\), \(N\) intervals and overlap \(g\),

\[
\ell = \frac{L}{1 + (N-1)(1-g)}, \quad s = \ell (1-g), \quad
\mathrm{lo}_i = \min + i s, \quad \mathrm{hi}_i = \mathrm{lo}_{i+1} + g\ell, \quad
\mathrm{hi}_{N-1} = \max .
\]

Every interval has length \(\ell\), the union is exactly \([\min, \max]\), and
consecutive intervals overlap on a segment of length \(g \ell\). With
\(g \ge 0.5\) an interval also overlaps its second neighbour; that is allowed
and simply produces more edges.

Resolution playheads mutate `intervals` / `overlap` and recompute; they should
not invent a parallel parameter channel.

### `cluster` (object, required)

| Field | Type | Meaning |
|-------|------|---------|
| `method` | string | `"threshold_components"` (shipped): connected components of the graph joining two points of a pull-back at Euclidean distance \(\le \varepsilon\) — single linkage cut at \(\varepsilon\). One additional named method is still open. |
| `params` | object | `{ "epsilon": number }` for `threshold_components`. There is **no default**: the caller supplies `epsilon`, and the record repeats exactly what was supplied. |

Silent substitution of clusterers is a contract violation
(`MAPPER_INSTRUMENT.md` honesty).

### `nerve` (object, required)

Summary counts for quick UI badges without walking arrays:

| Field | Type | Meaning |
|-------|------|---------|
| `dimension` | number | Largest simplex dimension emitted (`1` for MVP graph) |
| `nodeCount` | number | Equals `nodes.length` |
| `edgeCount` | number | Equals `edges.length` |

### `nodes` (array, required)

Each node:

| Field | Type | Meaning |
|-------|------|---------|
| `id` | number | `0..nodeCount-1`, equal to the node's position in `nodes`. Assigned by walking cover sets in ascending id and, inside a set, clusters in ascending smallest member. |
| `coverSet` | number | Id of the cover set that produced this cluster; `nodes` is therefore sorted by `coverSet` |
| `members` | number[] | Sorted unique point indices |
| `size` | number | `members.length` (redundant, UI-friendly) |

### `edges` (array, required)

Undirected 1-skeleton. `source < target`, sorted by `(source, target)`.

| Field | Type | Meaning |
|-------|------|---------|
| `source` | number | Node id |
| `target` | number | Node id |
| `weight` | number | Intersection size (number of shared points), \(\ge 1\). `mapper` always emits it; the schema keeps it optional for compact re-exports. |

Two clusters of the same cover set never share a point (they partition its
pull-back), so an edge always joins two different cover sets.

### `provenance` (object, required)

| Field | Type | Meaning |
|-------|------|---------|
| `engine` | string | `"@topolab/tda-wasm"` |
| `instrument` | string | `"mapper"` |
| `milestone` | string | Engine milestone that produced the record; `"M2"` now |
| `version` | string \| null | Package or application version. The engine does not know it (no `package.json` at runtime in a browser), so it is `null` unless the caller passes `options.provenance.version`. |
| `gitDescribe` | string \| null | Build id, `null` unless the caller passes `options.provenance.gitDescribe`. A value that is a local absolute path (`/…` or `C:\…`) is refused with a `RangeError` rather than written. |
| `notes` | string | Fixed honesty line (see the example above) |

## Non-goals for v1

- Embedding full point coordinates (consumers already have \(X\)).
- Persistence pairs or barcode fields (wrong instrument).
- Higher Mapper simplices (`triangles`, …) — additive later.
- KeplerMapper layout positions (layout is a viewer concern).

## Decisions taken at M2

Where the M0 sketch was silent or ambiguous, the implementation decided as
follows. Each is pinned by a test in `test/mapper_record.test.mjs` or
`test/mapper_cover.test.mjs`.

| Question | Decision | Why |
|----------|----------|-----|
| Is `overlap = 0` legal? (M0 said \((0,1)\)) | Yes: \(g \in [0, 1)\). | A playhead scrubbing overlap wants to reach zero and watch the edges vanish; at \(g = 0\) the intervals share endpoints exactly and a point on one is in both, which is the closed-interval rule stated once rather than a special case. |
| Interval endpoints | The rule under `cover` above; `hi_{N-1}` is pinned to \(\max\), `hi_i` is written as `lo_{i+1} + gℓ`. | The union must be the whole range and the overlap must be exactly \(g\ell\) in the presence of rounding; the formula makes both hold by construction. |
| Constant lens (\(\max f = \min f\)) | Throws a `RangeError`: `filter: the lens values are all equal (v); Mapper needs a lens with a range to cover`. | Every interval would be the same point and every cluster would appear \(N\) times; that picture says nothing about the data, so the instrument refuses rather than draws it. |
| Are `lens.values`, `cover.sets`, `edges[].weight` emitted? | Always. | A playhead paints the cover on the lens axis and sizes edges by overlap; making the consumer recompute them would invite a second, divergent implementation. |
| `lens.params` for `user` | `{ name }` when the caller gives one, else `{}`. | The record should say which channel ran; a label is the least the caller can supply, and an empty object is honest when none was given. |
| Node and edge order | Nodes by (cover set, smallest member); edges `source < target`, sorted. | Deterministic ids make two runs byte-identical and let a viewer diff records across playhead positions. |
| `provenance.version` / `gitDescribe` | `null` unless supplied by the caller; a local absolute path is refused. | The engine cannot read `package.json` in a browser, and a hard-coded string drifts; refusing paths enforces the M0 rule instead of trusting it. |
| Lenses beyond `coordinate` and `user` | Not shipped. | Any scalar channel can be supplied as `user`; shipping a PCA or density lens inside the engine would add a second place where a modelling choice hides. |
| Compute language | Rust core (`rust/tda-core/src/mapper`) since 2026-10-15, called once per `mapper` call; the TypeScript checks the options and writes the record. At M2 it was TypeScript only, with no `load()`. | Every computation of the package is Rust; the records did not change (bit for bit, `test/mapper_oracle.test.mjs`). The cost is the `load()` the subpath now needs. |

## TypeScript

See `src/mapper/types.ts` for the record types and the `mapper` options
(`MapperOptions`), and `src/mapper/index.ts` for the exported surface:
`mapper`, `MAPPER_SCHEMA_ID` and the record and option types, imported from
`@topolab/tda-wasm/mapper` (the package root does not export them).
