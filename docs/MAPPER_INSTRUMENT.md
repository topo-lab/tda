# Mapper instrument

Product and design note for the **Mapper** instrument class in tda-wasm /
Topolab.

- **Milestone:** M2 — compute and record shipped; no Explorer UI
- **Compute:** `computeMapper` in `src/mapper/compute.ts`, pure TypeScript
  (no WASM binding, no link into `src/geom`); also importable as
  `tda-wasm/mapper`
- **UI:** out of scope (Explorer / TopoScope playhead consumers come later)
- **Schema:** [`MAPPER_RECORD.md`](./MAPPER_RECORD.md) (`topolab.mapper.v1`)

Why TypeScript and not C++ with an embind binding: nothing in the pipeline
needs the geometry kernel or GUDHI. The instrument's playhead is the cover
(resolution and overlap) and its cluster scale, and every tick of that
playhead is a full recompute; a pure-TS path recomputes without marshalling
the cloud into WASM memory, needs no `initialize()`, behaves identically in
browser, worker and Node, and can be split into its own package later. Cost
is \(O(nN)\) for the pull-back plus \(O(m^2)\) distances per pull-back of
\(m\) points, which is well inside a frame for the clouds the Explorer draws.

## Product framing — second instrument class

Persistent homology on filtrations is Topolab’s **primary** instrument: birth–
death pairs, barcodes, diagrams, and geometric representatives.

**Mapper is a second instrument class**, not a filtration plugin and not a
persistence surrogate. It answers a different question:

> Given a point cloud (or finite metric space) and a **lens** (filter function)
> into a low-dimensional parameter space, build an overlapping **cover** of the
> lens image, **cluster** each pullback, and take the **nerve** of those
> clusters — typically a graph whose nodes are clusters and whose edges record
> nonempty intersections.

That nerve is a **shape summary** tuned by lens, cover, and clusterer. It is
useful for exploration and spatial storytelling (TopoScope secondary mode), but
it is **not** a persistence barcode, **not** interchangeable with a Reeb graph
except in carefully stated special cases, and **must not** dilute the PH core
in product copy or UI information architecture.

Product principles (from Topolab / TopoScope overviews):

- Mapper **supports** scientific exploration; it does not compete with PH for
  the first wedge.
- Ship a **sharp instrument** (real algorithm, honest parameters, exportable
  record), not a disconnected demo.
- Keep the implementation **reusable** across web WASM, Node, and later spatial
  clients via a stable JSON record (`topolab.mapper.v1`).

## Clean-room algorithm outline (Singh et al.)

Primary reference (mathematics and pipeline only — **no third-party code**):

- Gurjeet Singh, Facundo Mémoli, Gunnar Carlsson, *Topological Methods for the
  Analysis of High Dimensional Data Sets and 3D Object Recognition*, Point
  Based Graphics (2007).

Classic Mapper, specialized for our MVP path:

1. **Input.** Finite point set \(X = \{x_1,\ldots,x_n\} \subset \mathbb{R}^D\)
   (or indices into a distance matrix — later). Optional weights are out of
   scope for MVP.
2. **Lens.** A map \(f \colon X \to \mathbb{R}^d\) with \(d \in \{1,2\}\) for
   planned covers. Shipped: **scalar** lenses (\(d=1\)), either one ambient
   coordinate (`coordinate`, with `axis`) or a caller-supplied channel of
   length \(n\) (`user`, optionally with a `name`). PCA, density and other
   derived channels are the caller's to compute and pass as `user`.
3. **Cover.** An overlapping **cubical cover** of a bounding box of \(f(X)\):
   for \(d=1\), a sequence of closed intervals of common length with prescribed
   **overlap fraction** \(g \in [0, 1)\), endpoint rule written out in
   `MAPPER_RECORD.md` and above `buildIntervalCover`; for \(d=2\) later, a
   grid of axis-aligned rectangles with per-axis overlap. Cover sets are
   denoted \(U_1,\ldots,U_m\).
4. **Pullback.** For each \(i\), form \(X_i = f^{-1}(U_i) = \{ x \in X :
   f(x) \in U_i \}\). A point whose lens value lies in an overlap is in
   every pull-back whose interval contains it.
5. **Cluster.** Partition each nonempty \(X_i\) into clusters
   \(C_{i,1},\ldots,C_{i,k_i}\).
   - **Shipped, `threshold_components`:** connected components of the graph
     joining two points of \(X_i\) at Euclidean distance \(\le \varepsilon\)
     (single linkage cut at \(\varepsilon\)); \(\varepsilon\) is supplied by
     the caller, there is no default.
   - **One additional named clusterer (open):** a single additional algorithm
     (e.g. DBSCAN-style density clustering), selected by an explicit
     `cluster.method` field — never a silent default swap. The step is a
     named function (`Clusterer` in `src/mapper/cluster.ts`), so adding one
     is a new case in `makeClusterer`, not a change to the pipeline.
6. **Nerve.** Nodes of the Mapper complex are the clusters \(C_{i,j}\). A
   \(p\)-simplex exists when \(p+1\) clusters have nonempty common intersection
   in \(X\). **The 1-skeleton only is emitted** (nodes + edges, with the
   number of shared points as edge weight). Higher simplices are deferred.
   Node ids follow (cover set, smallest member); edges are `source < target`,
   sorted; two runs on the same input are byte-identical.
7. **Record.** Emit `topolab.mapper.v1` (see `MAPPER_RECORD.md`) with lens,
   cover, cluster, nerve summary, nodes (member point indices), edges, and
   provenance.

Cost: \(O(nN)\) for the pull-backs (a closed-interval test per point and
interval, deliberately not the floor-division shortcut, which can disagree
with the closed test by an ulp at a boundary); \(O(m^2)\) distances per
pull-back of \(m\) points for the threshold clusterer; nerve edges by an
inverted index from points to nodes.

## MIT path under `src/mapper`

| Rule | Detail |
|------|--------|
| License | MIT, same as the rest of this package after CGAL removal |
| Location | Original code lives under `src/mapper/` (headers / TS), **not** under `src/geom/` filtration builders |
| Clean-room | Implement from Singh et al. and standard TDA textbook descriptions of Mapper |
| **Forbidden** | Copying, translating, or vendoring **KeplerMapper**, **tda-mapper**, Giotto-tda Mapper internals, or any GPL Mapper stack |
| Oracles | External tools may generate **fixtures** (JSON only) for tests; generators stay optional scripts and are never linked into WASM |
| Packaging | No CPES, CommutativeGrid, or non-TDA packaging demos in this instrument |

`src/mapper` holds `types.ts` (record and options), `lens.ts`, `cover.ts`,
`distance.ts`, `cluster.ts`, `nerve.ts`, `compute.ts` and `index.ts`. The
distance primitive is written there rather than imported from `src/geom`, so
the directory has no dependency on the rest of the engine.

## MVP vs deferred

| Item | Status |
|------|--------|
| Product SPEC + honesty (`MAPPER_INSTRUMENT.md`) | **M0 (this doc)** |
| `topolab.mapper.v1` schema / types | **M0**, amended at M2 (decisions table in `MAPPER_RECORD.md`) |
| Scalar lens (`coordinate`, `user`) + 1D cubical (interval) cover + overlap | **Shipped (M1)** |
| Trivial clustering (`threshold_components`) | **Shipped (M1)** |
| 1-skeleton nerve + member point indices | **Shipped (M1)** |
| JSON / TS record emit matching the schema (`computeMapper`) | **Shipped (M2)** |
| One additional named clusterer | **Open** (the step is replaceable; no second method yet) |
| Public TS API surface (`tda-wasm/mapper`, re-exported from the root) | **Shipped (M2)**; no WASM binding by design |
| Node fixture (`test/fixtures/mapper/two_circles_2d.json`) with the nerve pinned | **Shipped (M2)**; no native fixture because there is no native code |
| `pca1` / `density` lenses inside the engine | **Not planned**: pass any channel as `user` |
| 2D cubical cover (rectangle grid) | **Deferred** |
| Mapper complex above dimension 1 (filled triangles, …) | **Deferred** |
| Multiscale Mapper, Ball Mapper, Mapper on graphs | **Deferred** |
| Reeb-graph identification / Morse pipelines | **Deferred** (separate instrument if ever) |
| Explorer / TopoScope UI wiring | **Out of scope** for M0–M2 engine work |
| KeplerMapper API or parameter parity | **Not a goal** |
| CPES / CommutativeGrid demos | **Explicitly out** |

## Playhead options (consumers — not implemented here)

Downstream Explorer / TopoScope clients may treat Mapper parameters as a
**playhead** once M1/M2 exist. Candidates (design only):

1. **Cover resolution** — number of intervals / bins along each lens axis.
2. **Overlap fraction** — scrub overlap and watch nerve edges appear/disappear.
3. **Cluster scale** — ϵ (or equivalent) for the trivial threshold graph.
4. **Lens choice** — swap among shipped scalar lenses or a user channel.
5. **Node ↔ members** — selecting a Mapper node highlights its point indices in
   the ambient embedding; selecting points lights incident nodes.
6. **Cover paint** — visualize active \(U_i\) on the lens axis / plane while the
   nerve updates.

None of these require engine changes beyond exposing the record fields already
planned in `topolab.mapper.v1`. Do not invent a second ad-hoc UI schema.

## Honesty

- **Different instrument.** Mapper output is a parameterized nerve, not a
  persistence module. Do not label Mapper nodes as “bars” or Mapper edges as
  “deaths.”
- **Parameter sensitivity.** Changing overlap, resolution, lens, or cluster
  scale can change the homotopy type of the nerve. That is expected; say so in
  UI copy.
- **Not a Reeb graph.** With a continuous height function and connected
  level-set components, Mapper can *approximate* a Reeb graph; our discrete
  cubical-cover + cluster pipeline is not claimed to recover it.
- **No KeplerMapper / tda-mapper parity.** Parameter names, defaults, and
  layouts will differ. Comparisons are oracle/fixture based when we add them,
  not marketing claims.
- **No silent clusterer swap.** `cluster.method` in the record must name what
  ran.
- **MVP nerve is a graph.** Shipping triangles later is an additive schema /
  minor bump conversation, not a quiet reinterpretation of `edges`.
- **Only this pipeline draws a Mapper graph.** A demo that draws a “Mapper
  graph” without going through `computeMapper` is out of contract.
- **Two covers give two pictures**, and the tests say so on purpose: the same
  64 points on a circle under the same lens and clusterer are one 8-cycle at
  overlap 0.3 and eight isolated nodes at overlap 0
  (`test/mapper_record.test.mjs`). This is the instrument working, not a
  defect.

## Milestone checklist

- [x] M0 — SPEC + schema (+ optional `src/mapper` pointer)
- [x] M1 — clean-room compute (lens, cubical cover, trivial clusterer, nerve)
- [x] M2 — `computeMapper` + record, fixture, honesty notes in WASM_HONESTY
- [ ] Explorer / TopoScope playhead consumer (separate work; the record fields
      it needs are all emitted)
- [ ] One additional named clusterer

## Related docs

- [`MAPPER_RECORD.md`](./MAPPER_RECORD.md) — `topolab.mapper.v1` JSON shape
- [`VOLUME_OPTIMAL_CYCLE.md`](./VOLUME_OPTIMAL_CYCLE.md) — example of a
  clean-room, MIT-only instrument note (different mathematics)
- Repo `SPEC.md` — package-wide SDD (Mapper not yet a FR; add when M1 lands)
- Repo `WASM_HONESTY.md` — update when a public WASM entry point exists
