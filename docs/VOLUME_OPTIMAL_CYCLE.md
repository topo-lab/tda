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

```cpp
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

`VolumeOptimalCycleResult` fields: `dimension`, `birth`, `death`,
`cycle_vertices` (unique sorted — best for Explorer highlight),
`cycle_simplices`, `volume_simplices`, `found`, `method` (`"merge_tree"`).

### WASM / TypeScript (`GudhiPersistentCohomology`)

```ts
computeVolumeOptimalCycle(
  simplices: Simplex[], ambientDim: number,
  birth: number, death: number
): VolumeOptimalCycleResult;

computeVolumeOptimalCyclesMergeTree(
  simplices: Simplex[], ambientDim: number
): VolumeOptimalCycleResult[];
```

Existing `computePersistence` is unchanged and still returns only
`(dimension, birth, death)`. Birth/death **simplex handles** are available
separately via the existing `getPersistentPairs` binding when needed; the
merge-tree path does not require them because Algorithm 3 recovers pairs from
the filtration alone.

Vertex indices from `cycleVertices` can later fill optional `representative`
fields in a filtration-record schema; that schema is out of scope for this MVP.

## Implemented vs deferred

| Item | Status |
|------|--------|
| Merge-tree / Alexander duality for \(D_{n-1}\) in \(\mathbb{R}^n\) | **Implemented** |
| Cycle vertex list + volume \(n\)-simplices + cycle \((n-1)\)-simplices | **Implemented** |
| WASM + TS wrappers + native/Node tests | **Implemented** |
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
