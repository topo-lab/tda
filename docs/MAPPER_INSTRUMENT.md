# Mapper

What `mapper` computes, how, and what it does not claim.

- **Status:** experimental; compute and record shipped
- **Compute:** `mapper(points, options)` in `src/mapper/compute.ts`, exported
  as `@topolab/tda-wasm/mapper` only (the package root does not export it).
  Since 2026-10-15 the cover, the pull-back, the clustering and the nerve run
  in the Rust core (`rust/tda-core/src/mapper`), one call into the package's
  WebAssembly module, so `await load()` comes first (`load` is exported from
  `./mapper` too); the TypeScript checks the options, copies the lens values
  and assembles the record
- **Errors:** a wrong type is a `TypeError` and a value out of range a
  `RangeError`, each naming the option (`cover.intervals`, `filter.axis`,
  `cluster.epsilon`, …)
- **Schema:** [`MAPPER_RECORD.md`](./MAPPER_RECORD.md) (`topolab.mapper.v1`)

Why Rust: every computation in the package is Rust, with TypeScript kept
for argument checks, typed-array shaping, record assembly and loading. Until
2026-10-15 Mapper was pure TypeScript, on the grounds that nothing in it
needs the geometry kernel and that a pure-TS path needs no `load()`; the port
keeps every record bit for bit (an oracle recorded from the TypeScript, 152
records and 38 refusals, and a differential against the old pipeline, kept
as a test oracle in `test/fixtures/mapper_rust/reference.mjs`). Each call
copies the cloud and the lens values into the module's memory once. Cost is
\(O(nN)\) for the pull-back plus \(O(m^2)\) distances per pull-back of
\(m\) points (every pair is tested; no neighbour search).

## A second instrument, not a filtration

Persistent homology of a filtration gives birth–death pairs, barcodes,
diagrams and representatives. **Mapper is a different construction**, not a
filtration builder and not a persistence surrogate. It answers a different
question:

> Given a point cloud (or finite metric space) and a **lens** (filter function)
> into a low-dimensional parameter space, build an overlapping **cover** of the
> lens image, **cluster** each pullback, and take the **nerve** of those
> clusters — typically a graph whose nodes are clusters and whose edges record
> nonempty intersections.

That nerve is a **shape summary** tuned by lens, cover and clusterer. It is
**not** a persistence barcode, and **not** interchangeable with a Reeb graph
except in carefully stated special cases.

## Algorithm (Singh et al.)

Reference (mathematics and pipeline only — **no third-party code**):

- Gurjeet Singh, Facundo Mémoli, Gunnar Carlsson, *Topological Methods for the
  Analysis of High Dimensional Data Sets and 3D Object Recognition*, Point
  Based Graphics (2007).

Classic Mapper, as implemented:

1. **Input.** Finite point set \(X = \{x_1,\ldots,x_n\} \subset \mathbb{R}^D\),
   a point cloud `{ coords, d }` of at least 2 points with finite
   coordinates. Distance-matrix input and weights are not supported.
2. **Lens.** A **scalar** map \(f \colon X \to \mathbb{R}\): either one ambient
   coordinate (`coordinate`, with `axis`) or a caller-supplied channel of
   length \(n\) (`user`, optionally with a `name`). PCA, density and other
   derived channels are the caller's to compute and pass as `user`.
3. **Cover.** An overlapping cover of the lens range by a sequence of closed
   intervals of common length with prescribed **overlap fraction**
   \(g \in [0, 1)\); the endpoint rule is written out in `MAPPER_RECORD.md` and
   above `interval_cover` in `rust/tda-core/src/mapper/mod.rs`. Cover sets are denoted \(U_1,\ldots,U_m\).
4. **Pullback.** For each \(i\), form \(X_i = f^{-1}(U_i) = \{ x \in X :
   f(x) \in U_i \}\). A point whose lens value lies in an overlap is in
   every pull-back whose interval contains it.
5. **Cluster.** Partition each nonempty \(X_i\) into clusters
   \(C_{i,1},\ldots,C_{i,k_i}\) with `threshold_components`: connected
   components of the graph joining two points of \(X_i\) at Euclidean distance
   \(\le \varepsilon\) (single linkage cut at \(\varepsilon\)); \(\varepsilon\)
   is supplied by the caller, there is no default. The step is named by
   `cluster.method` (checked by `makeClusterer` in `src/mapper/cluster.ts`;
   computed by `threshold_components` in `rust/tda-core/src/mapper`), so
   another clusterer would be a new case there, never a silent default swap.
6. **Nerve.** Nodes of the Mapper complex are the clusters \(C_{i,j}\). A
   \(p\)-simplex exists when \(p+1\) clusters have nonempty common intersection
   in \(X\). **Only the 1-skeleton is emitted** (nodes + edges, with the
   number of shared points as edge weight). Node ids follow (cover set,
   smallest member); edges are `source < target`, sorted; two runs on the
   same input are byte-identical.
7. **Record.** Emit `topolab.mapper.v1` (see `MAPPER_RECORD.md`) with lens,
   cover, cluster, nerve summary, nodes (member point indices), edges, and
   provenance.

Cost: \(O(nN)\) for the pull-backs (a closed-interval test per point and
interval, deliberately not the floor-division shortcut, which can disagree
with the closed test by an ulp at a boundary); \(O(m^2)\) distances per
pull-back of \(m\) points for the threshold clusterer; nerve edges by an
inverted index from points to nodes.

## Code and licence rules for `src/mapper`

| Rule | Detail |
|------|--------|
| Licence | MIT, same as the rest of this package |
| Location | `src/mapper/` (TypeScript: checks and record) and `rust/tda-core/src/mapper` (the computation), **not** under the `rust/tda-core` filtration builders |
| Clean-room | Written from Singh et al. and standard textbook descriptions of Mapper |
| **Forbidden** | Copying, translating, or vendoring **KeplerMapper**, **tda-mapper**, Giotto-tda Mapper internals, or any GPL Mapper code |
| Oracles | External tools may generate **fixtures** (JSON only) for tests; generators stay optional scripts and are never linked into WASM |

`src/mapper` holds `types.ts` (record and options), `lens.ts` (the lens
options and the copy of its values), `cover.ts` and `cluster.ts` (the cover
and clusterer options), `compute.ts` (checks, the one module call, the
record) and `index.ts`. Its imports from the rest of the package are the
point-cloud type and check of `src/check.ts` and the module loader
`src/load.ts`. The computation is `rust/tda-core/src/mapper` (cover,
pull-back, `threshold_components`, nerve), called through the
`mapperFlat` binding of `rust/tda-wasm` (`src/api.rs`).

## Shipped and not shipped

| Item | Status |
|------|--------|
| `topolab.mapper.v1` schema and types | **Shipped** (decisions table in `MAPPER_RECORD.md`) |
| Scalar lens (`coordinate`, `user`), interval cover with overlap | **Shipped** |
| Clustering by `threshold_components` | **Shipped** |
| 1-skeleton nerve with member point indices | **Shipped** |
| `mapper`, exported as `@topolab/tda-wasm/mapper` (not from the root) | **Shipped**; computed by the Rust core since 2026-10-15, so it needs `load()` |
| Node fixture (`test/fixtures/mapper/two_circles_2d.json`) with the nerve pinned | **Shipped**; the Rust core's own tests are in `rust/tda-core/src/mapper/tests.rs` |
| A second named clusterer | **Open** (the step is replaceable; no second method yet) |
| `pca1` / `density` lenses inside the library | **Not planned**: pass any channel as `user` |
| 2D cover (rectangle grid) | **Not implemented** |
| Mapper complex above dimension 1 (filled triangles, …) | **Not implemented** |
| Multiscale Mapper, Ball Mapper, Mapper on graphs | **Not implemented** |
| Reeb-graph identification | **Not implemented** |
| KeplerMapper API or parameter parity | **Not a goal** |

## Parameters a caller can vary

Every record field below is already emitted, so an interactive client needs
no other schema:

1. **Cover resolution** — number of intervals along the lens axis.
2. **Overlap fraction** — nerve edges appear and disappear as it changes.
3. **Cluster scale** — ε of the threshold clusterer.
4. **Lens** — a coordinate or a user channel.
5. **Node members** — each node lists its point indices, so a node can be
   mapped back to its points and a point to the nodes that contain it.

## Honesty

- **Different instrument.** Mapper output is a parameterized nerve, not a
  persistence module. Do not label Mapper nodes as “bars” or Mapper edges as
  “deaths.”
- **Parameter sensitivity.** Changing overlap, resolution, lens, or cluster
  scale can change the homotopy type of the nerve. That is expected; UI copy
  should say which lens, cover and clusterer produced a graph.
- **Not a Reeb graph.** With a continuous height function and connected
  level-set components, Mapper can *approximate* a Reeb graph; this discrete
  cover-and-cluster pipeline is not claimed to recover it.
- **No KeplerMapper / tda-mapper parity.** Parameter names, defaults, and
  layouts differ. Comparisons, if added, are fixture based.
- **No silent clusterer swap.** `cluster.method` in the record names what
  ran.
- **The nerve is a graph.** Emitting triangles later would be an additive
  schema change, not a reinterpretation of `edges`.
- **Two covers give two pictures**, and the tests say so on purpose: the same
  64 points on a circle under the same lens and clusterer are one 8-cycle at
  overlap 0.3 and eight isolated nodes at overlap 0
  (`test/mapper_record.test.mjs`). This is the instrument working, not a
  defect.

## Related docs

- [`MAPPER_RECORD.md`](./MAPPER_RECORD.md) — `topolab.mapper.v1` JSON shape
- [`VOLUME_OPTIMAL_CYCLE.md`](./VOLUME_OPTIMAL_CYCLE.md) — another clean-room,
  MIT-only note (different mathematics)
- `SPEC.md` FR-7 — the Mapper contract
- `WASM_HONESTY.md` — what the package does and does not claim
