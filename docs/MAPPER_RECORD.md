# `topolab.mapper.v1` — Mapper record schema (M0 sketch)

Standalone schema for Mapper instrument output. This branch does **not** yet
ship `FILTRATION_RECORD` / `topolab.filtration.v1`; when that record lands,
keep field naming parallel where it helps (top-level `schema`, `provenance`,
stable id strings) but **do not fork** Mapper into the filtration record —
Mapper is a separate instrument class.

- **Status:** M0 types / documentation sketch only — no runtime validator yet
- **Types sketch:** `src/mapper/types.ts`
- **Product SPEC:** [`MAPPER_INSTRUMENT.md`](./MAPPER_INSTRUMENT.md)

## Design rules

1. Top-level `"schema": "topolab.mapper.v1"` is mandatory.
2. Point membership is by **zero-based indices** into the caller’s point array
   (same convention intended for filtration-record representatives).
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
    "engine": "tda-wasm",
    "instrument": "mapper",
    "milestone": "M0-schema",
    "version": null,
    "gitDescribe": null,
    "notes": "Schema sketch only; no compute on M0."
  }
}
```

## Field reference

### `schema` (string, required)

Constant: `"topolab.mapper.v1"`.

### `lens` (object, required)

| Field | Type | Meaning |
|-------|------|---------|
| `method` | string | Lens id: `"coordinate"`, `"pca1"`, `"density"`, `"user"`, … |
| `dimension` | number | Ambient dimension of the lens image (`1` for MVP) |
| `params` | object | Method-specific parameters (axis index, knn for density, …) |
| `values` | number[] \| null | Optional materialized \(f(x_i)\); length \(n\) when present. May be omitted in compact exports if the consumer already holds the channel. |

For `dimension > 1`, `values` may become a flattened row-major length \(n \cdot d\)
array in a later revision; MVP stays scalar.

### `cover` (object, required)

| Field | Type | Meaning |
|-------|------|---------|
| `kind` | string | `"cubical"` for the shipped path |
| `dimension` | number | Cover parameter-space dimension (matches lens for MVP) |
| `intervals` | number \| number[] | Bin count per axis (`number` when `dimension === 1`) |
| `overlap` | number \| number[] | Overlap fraction in \((0,1)\) per axis |
| `range` | object | `{ min: number[], max: number[] }` — axis-aligned box covered |
| `sets` | array \| omitted | Optional explicit cover sets; each `{ id, bounds }` where `bounds` is per-axis `[lo, hi]` |

Resolution playheads mutate `intervals` / `overlap` and recompute; they should
not invent a parallel parameter channel.

### `cluster` (object, required)

| Field | Type | Meaning |
|-------|------|---------|
| `method` | string | `"threshold_components"` (MVP trivial), later one additional named method |
| `params` | object | e.g. `{ "epsilon": number }` or `{ "k": number }` for k-NN graphs |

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
| `id` | number | Stable id within this record (0..nodeCount-1 recommended) |
| `coverSet` | number | Id of the cover set that produced this cluster |
| `members` | number[] | Sorted unique point indices |
| `size` | number | `members.length` (redundant, UI-friendly) |

### `edges` (array, required)

Undirected 1-skeleton. Emit `source < target` by convention.

| Field | Type | Meaning |
|-------|------|---------|
| `source` | number | Node id |
| `target` | number | Node id |
| `weight` | number \| omitted | Optional intersection size (cardinality of member overlap) |

### `provenance` (object, required)

| Field | Type | Meaning |
|-------|------|---------|
| `engine` | string | e.g. `"tda-wasm"` |
| `instrument` | string | `"mapper"` |
| `milestone` | string | e.g. `"M1"`, `"M2"` |
| `version` | string \| null | Package version when known |
| `gitDescribe` | string \| null | Optional build id; never a local absolute path |
| `notes` | string \| omitted | Short honesty / caveat string |

## Non-goals for v1

- Embedding full point coordinates (consumers already have \(X\)).
- Persistence pairs or barcode fields (wrong instrument).
- Higher Mapper simplices (`triangles`, …) — additive later.
- KeplerMapper layout positions (layout is a viewer concern).

## TypeScript sketch

See `src/mapper/types.ts` for a structural mirror of this document. M0 does
not export validators or compute helpers.
