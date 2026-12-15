# Chromatic alpha complexes

For each input point, intersect its closed ball of radius r with its Voronoi cell among points of the same colour. The nerve of these sets is the chromatic alpha complex [10](https://topolab.ai/tda/docs/references/#cultrera-di-montesano-et-al), §3. The builder returns the chromatic Delaunay triangulation with the squared radius at which each simplex enters. In 2D it supports up to four nonempty colours, and in 3D up to three. Points retain their input indices.

```js
import { load, pointCloud, chromaticAlphaComplex, colorSubcomplex, nestedAlphaComplex } from '@topolab/tda';

await load();
const p = pointCloud([[0, 0], [2, 0], [0, 2]]);
const colors = [0, 1, 2];
const k = chromaticAlphaComplex(p, { colors });
const redAndBlue = colorSubcomplex(k, colors, [0, 2]); // simplex indices in k
const { complex, rows } = nestedAlphaComplex(p, { colors, layerCount: 3 });
// rows have 1, 3 and 7 simplices. The final triangle enters at squared radius 2.
```

## Radii and inclusions

A centre for a simplex is equidistant from its vertices of each one colour. Its sphere for each represented colour must be empty of closer sites of that colour. Minimise the largest squared radius over all such centres [10](https://topolab.ai/tda/docs/references/#cultrera-di-montesano-et-al), Eq. 3.9. The inclusive cutoff `maxSquaredRadius` defaults to infinity. The optional `maxSimplexDim` takes the skeleton after computing full-complex births. At a common value, faces precede cofaces.

Selecting colours retains the simplices with all vertices in the selection and preserves their values [10](https://topolab.ai/tda/docs/references/#cultrera-di-montesano-et-al), Lemma 3.3. One colour gives ordinary alpha. At each radius a row models the union of the selected points’ balls. The row inclusions model the corresponding inclusions of those unions [10](https://topolab.ai/tda/docs/references/#cultrera-di-montesano-et-al), Lemmas 3.4–3.5 and Theorem 3.8.

For nested point clouds give each point the index of the first layer containing it, starting at zero. Each returned row contains indices in the shared filtration. The inclusion from row i to row j, for i ≤ j, sends each global simplex index to itself. An empty layer difference repeats the previous row.

## Construction

Place each colour on its own vertex of a simplex in the extra coordinates. The Delaunay triangulation of this lift is the chromatic mosaic [10](https://topolab.ai/tda/docs/references/#cultrera-di-montesano-et-al), Corollary 3.7. For a full-rank planar two-colour lift, Rust uses its existing 3D regular triangulator. For the other cases it walks the facets of the lifted lower hull. Subtracting one row per colour leaves at most three ordinary coordinate differences in the orientation tests. Across a ridge, the next facet is the first same-colour Voronoi bisector met along its dual ray. Only neighbours in that colour’s Delaunay graph can supply this bisector. The initial cell is found by extending a centre one independent coordinate direction at a time. This also handles lower-dimensional data.

The builder rescales very small or large coordinates by an exact power of two and returns squared radii in the original units. When a same-colour Delaunay graph is unavailable, a spatial tree rules out groups of sites using interval bounds. Signs are filtered with floating-point error bounds. An ambiguous sign is recomputed on the exact integer grid of the binary64 input. A zero power determinant uses successive symbolic height coefficients. These decide a triangulation without perturbing the points used to compute radii.

The radius pass visits simplices in decreasing dimension [10](https://topolab.ai/tda/docs/references/#cultrera-di-montesano-et-al), §3.5. Within-colour bisectors define the affine space of possible centres. For each subset of colours attaining the largest radius, intersect that space with their mutual bisectors and project one active site onto the intersection. A valid minimum has such a support by the optimality condition for a maximum of squared distances. Check the other colours and own-colour emptiness. If a nearer site blocks the relaxed optimum, the constrained minimum is on a boundary shared with a coface. Each face receives the minimum of its feasible candidate values and its incident coface values. Only after this pass are the radius and skeleton cutoffs applied.

## Coupled alpha and migration

`coupledAlphaComplex(points, { colors })` uses colour 0 for survivors X and 1 for their complement Y. The construction takes the nerve of the union of their two families of Voronoi balls [37](https://topolab.ai/tda/docs/references/#reani-and-bobrowski-2021), Def. 3.1. Under this labelling each cover element is the same set as in [10](https://topolab.ai/tda/docs/references/#cultrera-di-montesano-et-al), at every radius. The objective in [37](https://topolab.ai/tda/docs/references/#reani-and-bobrowski-2021), Eq. 7 is the squared chromatic radius above. The colour-0 row and the full row therefore give the two complexes of the survivor ladder.

The planar 24-point limit has been removed. Pass a cloud with `d: 3` for spatial data. The default coupled skeleton has dimension three in the plane and four in space. Tied Delaunay cells receive a deterministic triangulation by symbolic height perturbation. The first index at each same-colour position participates in the mosaic. Every further copy contributes its vertex and one edge to that first index, both at squared radius zero. A vertex-only skeleton omits these edges. Positions shared by different colours keep distinct vertices.

Exact ties change the simplex counts. For example, four sites of one colour on a square share a Voronoi vertex. The closed nerve contains all 15 nonempty subsets. The triangulation contains 11 simplices (4 vertices, 5 edges and 2 triangles).

| Input | Largest dimension requested | Closed nerve | Triangulation |
|---|---:|---:|---:|
| Four survivors at (±1, 0) and (0, ±1) | 3 | 15 | 11 |
| The same square with a deleted point at its centre | 2 | 25 (5 vertices, 10 edges, 10 triangles) | 21 (5 vertices, 9 edges, 7 triangles) |
| Survivors (2, 1), (1, 1), (2, 1), (0, 3), (0, 3), (1, 0) and deleted point (3, 1) | 3 | 82 | 31 |

Before applying either cutoff, the builder reports a range error if a nonzero squared radius rounds to zero or overflows in double precision. Exact zeros and representable subnormal values are valid. When rescaling points, multiply the squared-radius cutoff by the square of the scale factor.

Python exports `chromatic_alpha_complex`, `coupled_alpha_complex`, `color_subcomplex`, and `nested_alpha_complex`. Use keyword arguments such as `colors=labels`, `layer_count=3`, and `max_squared_radius=1`. Rust exposes the same constructions under `topolab_tda::chromatic_alpha`. Rust returns CSR vertices, offsets, and squared values in `FlatSimplices`.

For survivors S in a cloud A, the default uses survivors and complement (S, A ∖ S) with the original vertex indices. Using survivors and all points (S, A) adds a second copy of each survivor. Its colour-0 vertices are the survivors in input order, and colour-1 vertex `|S| + i` is input point i. Set `encoding: 'survivors-and-all-points'` in TypeScript, pass `encoding="survivors-and-all-points"` in Python, or call Rust’s `coupled_alpha_survivors_and_all_points` with the same coordinates and 0/1 labels. The colour-1 subcomplex of this construction is the alpha filtration of A. In both encodings the inclusion sends each simplex of the survivor row to that same simplex in the full complex.

| Previous call or option | Replacement |
|---|---|
| `encoding: "partition"` (TypeScript and Python) | `"survivors-and-complement"` (default) |
| `encoding: "pair"` (TypeScript and Python) | `"survivors-and-all-points"` |
| Rust `coupled_alpha_pair` | `coupled_alpha_survivors_and_all_points` |
| Raw Wasm and Python parameter `literal_pair` | `survivors_and_all_points` |
| TypeScript error `encoding must be "partition" or "pair", got "<value>"` | `encoding must be "survivors-and-complement" or "survivors-and-all-points", got "<value>"` |
| Python error `encoding must be partition or pair` | `encoding must be survivors-and-complement or survivors-and-all-points` |
| TypeScript `nestedAlphaComplex(points, opts, layerCount)` | `nestedAlphaComplex(points, { ...opts, layerCount })` |

## Runnable examples

From the repository root, each command runs the same four constructions on the coordinates in `examples/chromatic-alpha/points.json`.

```sh
cargo run --release --manifest-path rust/Cargo.toml -p topolab-tda --example chromatic_alpha
uv run --isolated --with ./python python python/examples/chromatic_alpha.py
npm ci && npm run build
node --experimental-strip-types examples/web/chromatic-alpha.ts  # Node 22 or 24, after the build
```

For the browser, run `npx --no-install vite --host 127.0.0.1 --port 5173 --strictPort` after the npm build and open `http://127.0.0.1:5173/examples/web/chromatic-alpha.html`.

| Construction | Output |
|---|---|
| Two interleaved noisy circles in the plane | With one colour the 16 points give 75 simplices. With alternating colours they give 143. The red and blue restrictions each contain 27. At source and target squared radii (0, 0), (0.2, 0.5), and (0.2, 1.5), the red-to-full image ranks in degrees (0, 1) are (8, 0), (1, 1), and (1, 0). |
| Every second site of the inner circle | The survivor row contains 11 simplices in either encoding. Survivors and complement give 55 simplices. Survivors and all points give 99. Both survivor inclusions have ranks (1, 1) at (0.6, 0.7). |
| Three nested samples of a sphere | Add the two endpoints of each coordinate axis in turn. At squared radius 0.5 the shared rows are [0, 1], [0, 1, 2, 3, 6, 7, 10, 11], and all indices from 0 through 17. |
| Regular tetrahedron in three colours | Each of the three two-colour restrictions has second Betti number zero at squared radii 2.8 and 3. The full complex has second Betti numbers 1 and 0. |

The inclusion ranks use the existing persistence API over F₂. Give source simplices time 0 and the rest of the target time 1. In degree p the number of intervals created at 0 that persist indefinitely is the rank of the map from source to target.
