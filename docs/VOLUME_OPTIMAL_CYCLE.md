# Volume-optimal cycles (experimental MVP)

Clean-room inverse persistent homology for **volume-optimal cycles**, following
the mathematics in:

- Ippei Obayashi, *Volume Optimal Cycle: Tightest representative cycle of a
  generator on persistent homology*, SIAM J. Appl. Algebra Geometry (2018);
  [arXiv:1712.05103](https://arxiv.org/abs/1712.05103).
- Background: Escolar–Hiraoka optimal cycles via LP (distinct from volume
  optimality).
- Optional later: Obayashi, *Stable volumes for persistent homology*
  (2023), [arXiv:2109.11711](https://arxiv.org/abs/2109.11711) — **not
  implemented** in this MVP (API mention / stub only).

## MIT clean-room statement

**HomCloud is GPL-3.0-or-later.** This work does **not** copy, translate, open,
or port any HomCloud source. The implementation was written from the published
paper (definitions, Algorithm 3 / Theorem 9, Alexander-duality argument) and
from this repository’s existing MIT-licensed geometry / WASM style. Solver
dependencies are MIT-safe only (in-house merge-tree; no Clp, PuLP, or other
GPL LP solvers).

## What a volume-optimal cycle is

For a finite birth–death pair \((b,d)\) in \(D_q\), a **persistent volume** is
a \((q+1)\)-chain that contains the death simplex, whose boundary vanishes on
all \(q\)-simplices strictly between birth and death, and whose boundary is
nonzero on the birth simplex (Obayashi Def. 2). The **optimal volume**
minimizes the \(\ell^0\) size of that chain; the **volume-optimal cycle** is
its boundary \(\partial\hat{z}\). Intuitively: fill the feature with the
tightest internal volume, then take that volume’s boundary as the cycle.

## Algorithm sketch (shipped path)

For **\((n-1)\)-homology** of a triangulation of a convex set in \(\mathbb{R}^n\)
(Condition 6: every lower simplex is a face of an \(n\)-simplex; \(|X|\) convex
— alpha / Delaunay subcomplexes qualify), Alexander duality identifies
\(D_{n-1}\) with the 0th persistent cohomology of the dual filtration.
Obayashi Algorithm 3 builds a **merge-tree** on \(n\)-cells (plus an exterior
cell \(\sigma_\infty\)) by walking the filtration backwards:

1. Register each \(n\)-simplex as a dual 0-cell.
2. For each \((n-1)\)-simplex, connect the (at most two) incident \(n\)-cells,
   attaching the older root to the younger and labelling the edge by the
   \((n-1)\)-simplex.
3. Each finite tree edge \((\sigma_d \xrightarrow{b} \sigma_s)\) is a pair
   \((b,d)\); the **optimal volume** is the set of descendant \(n\)-cells of
   \(\sigma_d\); the **volume-optimal cycle** is the \(\mathbb{Z}_2\) boundary
   of that volume.

Cost is essentially linear in the number of \(n\)-simplices with union-find
path compression.

## API

### C++ (`src/geom/volume_optimal_cycle.hpp`, namespace `tdageom`)

The engine takes the complex as flat arrays and returns every result as flat
arrays (since 2026-10-05; the per-result functions below wrap it):

```cpp
struct FlatComplexView {        // simplex i: vertices[offsets[i] .. offsets[i + 1])
  const int* vertices; const std::uint32_t* offsets;
  const double* filtrations; std::size_t count;
};

VolumeOptimalCycleBatch                      // results in (birth, death) order, ties in merge-tree order
volume_optimal_cycles_merge_tree_flat(const FlatComplexView& complex, int ambient_dim);

VolumeOptimalCycleBatch                      // one result: the match, or the target echoed
volume_optimal_cycle_merge_tree_flat(const FlatComplexView& complex, int ambient_dim,
                                     double birth, double death, double time_tol = 1e-9);

std::vector<VolumeOptimalCycleResult>
compute_volume_optimal_cycles_merge_tree(
    const std::vector<std::vector<int>>& simplex_vertices,
    const std::vector<double>& filtrations,
    int ambient_dim);

VolumeOptimalCycleResult
compute_volume_optimal_cycle_merge_tree(
    const std::vector<std::vector<int>>& simplex_vertices,
    const std::vector<double>& filtrations,
    int ambient_dim,
    double birth, double death,
    double time_tol = 1e-9);
```

`VolumeOptimalCycleBatch` holds `birth`, `death`, `found` per result and CSR
offsets into `volume_vertices` (ambient_dim + 1 per simplex),
`boundary_vertices` (ambient_dim per simplex) and `cycle_vertices`;
`result(r)` gives result r in the per-result form.
`VolumeOptimalCycleResult` fields: `dimension`, `birth`, `death`,
`cycle_vertices` (unique sorted — best for Explorer highlight),
`cycle_simplices`, `volume_simplices`, `found`, `method` (`"merge_tree"`).

Faces are found through a hash table per dimension keyed by the sorted vertex
tuple, and the single-pair function builds only the chosen pair's volume. The
results are those of the std::map implementation they replaced, field for
field and in order (`test/native/test_volume_optimal_fast.cpp` against the
frozen copy in `test/native/volume_optimal_reference.hpp`;
`test/witness_voc.test.mjs` against a recording of the old build). Results with
equal (birth, death) come in the order the merge tree created them (a stable
sort since 2026-10-15; `std::sort` before, whose order of ties depended on the
standard library), so a single-pair query that matches several takes the first
in that order.

### TypeScript (`@topolab/tda-wasm`)

```ts
import * as tda from '@topolab/tda-wasm';
await tda.load();

tda.volumeOptimalCycles(
  complex: ComplexLike, { dim: number, pair?: [birth, death] }
): VolumeOptimalCycles;   // with pair: one result, the pair or the target with found[0] = 0;
                          // without: every finite pair, by (birth, death)

tda.materialize(cycles): VolumeOptimalCycle[];
```

`dim` is the homology dimension `n − 1` of a triangulation of a convex
domain in \(\mathbb{R}^n\) (the C++ functions above take `ambient_dim = dim + 1`).
The complex is typed arrays, `{ vertices, offsets, filtrations }`: a builder's
result goes in as it is, for example
`tda.volumeOptimalCycles(tda.alphaComplex(points), { dim: 2 })` for the
cavities of a 3D alpha complex, and `flatten()` turns a `Simplex[]` into one
(vertex ids must be integers that fit an `int`). The complex crosses into
wasm as one copy per array, and the results come back as typed arrays,
`VolumeOptimalCycles`: `dim` (n − 1), `births`, `deaths`, `found`, and per
result `r` the volume n-simplices in rows `volumeOffsets[r] ..
volumeOffsets[r + 1]` of `volumeVertices` (n + 1 ids a row), the boundary
(n−1)-simplices in rows `boundaryOffsets[r] .. boundaryOffsets[r + 1]` of
`boundaryVertices` (n ids a row), and the cycle's distinct vertices
`cycleVertices[cycleVertexOffsets[r] .. cycleVertexOffsets[r + 1]]`.
`materialize()` shapes them into `VolumeOptimalCycle` objects (`dim`,
`birth`, `death`, `cycleVertices`, `cycleSimplices`, `volumeSimplices`,
`found`). A `pair` must be finite (a `RangeError` otherwise). (Until the
integration of the flat API the methods also took a `Simplex[]` or anything
with `.flat` and returned the objects. Until 0.3.0 the one-pair and
every-pair calls were two methods that took `ambientDim = dim + 1`, and the
result and its objects named the dimension `dimension` and carried
`method: "merge_tree"`.)

`persistence` returns the pairs of each dimension as values only
(`pairs[k] = [birth, death, …]`). The birth and death simplices are not part
of the public API; the module's `getPersistentPairs` binding, an internal
hook the oracle tests use, gives them. The merge-tree path does not require
them because Algorithm 3 recovers pairs from the filtration alone.

Vertex indices from `cycleVertices` can later fill optional `representative`
fields in a filtration-record schema; that schema is out of scope for this MVP.

## Implemented vs deferred

| Item | Status |
|------|--------|
| Merge-tree / Alexander duality for \(D_{n-1}\) in \(\mathbb{R}^n\) | **Implemented** |
| Cycle vertex list + volume \(n\)-simplices + cycle \((n-1)\)-simplices | **Implemented** |
| WASM + TypeScript function + native/Node tests | **Implemented** |
| General-\(q\) \(\ell^1\) LP volume-optimal cycles (Obayashi §4) | **Deferred** (no GPL solver; in-house LP not shipped) |
| Stable volumes (arXiv:2109.11711) | **Deferred** (stub / docs only) |
| Explorer UI wiring | **Out of scope** |
| Infinite-death pairs | **Unsupported** (no volume; API rejects non-finite death) |

## Honesty for Explorer / callers

This API is **experimental**. It reconstructs volume-optimal representatives
only for **codimension-1** features under the convex-triangulation hypotheses
above. A long \(H_1\) ring in a 3D alpha complex is **not** covered by the
merge-tree path (that would need the general-\(q\) LP). Matching a
`(birth, death)` pair uses filtration values with a numerical tolerance; if
several simplices share a filtration value, pair identity follows the
merge-tree edge, not GUDHI’s pair enumeration order. Do not claim HomCloud
parity or GPL-solver optimality.


## HomCloud oracle comparison (external, GPL)

HomCloud is **GPL-3.0-or-later**. This MIT package never vendors or translates
HomCloud source. Comparison is allowed via:

1. **Committed JSON fixtures** under
   `test/fixtures/homcloud_volume_optimal/` (HomCloud outputs only: birth,
   death, degree, sorted `boundary_vertex_indexes`, plus `source` / `version`).
2. **Generator script** `scripts/generate_homcloud_volume_fixtures.py` — run
   with a Python that has HomCloud installed (e.g. `$HOMCLOUD_PYTHON
   scripts/generate_homcloud_volume_fixtures.py`) to regenerate fixtures.
3. **Always-on Node tests** that compare our WASM merge-tree results to the
   committed fixtures (no HomCloud required at test time).
4. **Optional live tests** that skip clearly when HomCloud is missing
   (`HOMCLOUD_PYTHON`, else `python3` or `python` on PATH).

Preferred HomCloud APIs for abstract filtrations matching our triangle /
tetra / square tests:

- `PDList.from_simplicial_levelset(..., save_boundary_map=True)` then
  `pair.optimal_volume()` and boundary vertex indexes / symbols.
- Alternatively `PDList.from_boundary_information(..., save_boundary_map=True)`.

For alpha cavities: `from_alpha_filtration(..., save_boundary_map=True,
save_phtrees=True)` then `pd.load_phtrees()` / `pair_node_nearest_to` and
`boundary_points_symbols`. Example cloud: `hc.example_data("tetrahedron")`.

### Squared filtration caveat

HomCloud alpha filtrations default to **squared** radii (`squared=True`).
Our WASM alpha builder also emits squared radii, but Delaunay/alpha
implementations can differ numerically. Fixture / live PHTrees compares
therefore treat **boundary vertex sets** as the primary agreement check;
birth/death times are recorded for documentation and loose tolerance only.
Do **not** claim bit-identical HomCloud compatibility in product copy.

## Visualizer

Open `demos/volume_optimal_cycle_demo.html` via a local static server that
serves the repo root (so `../dist` WASM resolves), e.g.
`python3 -m http.server 8000 --directory .` then visit
`/demos/volume_optimal_cycle_demo.html`. Presets: triangle, tetrahedron,
square. Highlights cycle vertices/edges and volume cells; pair selector;
experimental banner.

Optional offline sketch:
`python3 demos/plot_volume_optimal_fixture.py test/fixtures/homcloud_volume_optimal/triangle_cavity_r2.json`
(requires matplotlib).

## Which pairs get a volume

Only pairs of strictly positive lifetime. A merge whose (n-1)-face and absorbed
n-cell carry the same filtration value is a zero-persistence pair: the cavity is
born and closed at one instant, so it is not a feature and the persistence
diagram does not contain it. The merge stays in the tree — a longer-lived pair's
optimal volume may descend through it — but it emits no volume-optimal cycle.

On an alpha complex those coincidences are the common case, because a
non-Gabriel face takes its coface's value. On the engine's own 150-point
`sphere_3d` fixture the alpha complex has 507 tetrahedra and exactly one finite
H2 pair; the merge tree returns one volume-optimal cycle for it, whose optimal
volume is 400 of those 507 tetrahedra and whose cycle is 296 triangles.
`test/volume_optimal.test.mjs` pins the returned pairs against
`persistence` on the same filtration, so this cannot drift.
