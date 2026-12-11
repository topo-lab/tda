# Chromatic alpha complexes

For each input point, intersect its closed ball of radius r with its Voronoi cell among points of the same colour. The nerve of these sets is the chromatic alpha complex [1, §3]. The builder returns the chromatic Delaunay triangulation with the squared radius at which each simplex enters. In 2D it supports up to four nonempty colours, and in 3D up to three. Points retain their input indices.

```js
import { load, pointCloud, chromaticAlphaComplex, colorSubcomplex, nestedAlphaComplex } from '@topolab/tda';

await load();
const p = pointCloud([[0, 0], [2, 0], [0, 2]]);
const colors = [0, 1, 2];
const k = chromaticAlphaComplex(p, { colors });
const redAndBlue = colorSubcomplex(k, colors, [0, 2]); // simplex indices in k
const { complex, rows } = nestedAlphaComplex(p, { colors }, 3);
// rows have 1, 3 and 7 simplices. The final triangle enters at squared radius 2.
```

## Radii and inclusions

A centre for a simplex is equidistant from its vertices of each one colour. Its sphere for each represented colour must be empty of closer sites of that colour. Minimise the largest squared radius over all such centres [1, Eq. 3.9]. The inclusive cutoff `maxSquaredRadius` defaults to infinity. The optional `maxSimplexDim` takes the skeleton after computing full-complex births. At a common value, faces precede cofaces.

Selecting colours retains the simplices with all vertices in the selection and preserves their values [1, Lemma 3.3]. One colour gives ordinary alpha. At each radius a row models the union of the selected points’ balls. The row inclusions model the corresponding inclusions of those unions [1, Lemmas 3.4–3.5 and Theorem 3.8].

For nested point clouds give each point the index of the first layer containing it, starting at zero. Each returned row contains indices in the shared filtration. The inclusion from row i to row j, for i ≤ j, sends each global simplex index to itself. An empty layer difference repeats the previous row.

## Construction

Place each colour on its own vertex of a simplex in the extra coordinates. The Delaunay triangulation of this lift is the chromatic mosaic [1, Corollary 3.7]. For a full-rank planar two-colour lift, Rust uses its existing 3D regular triangulator. For the other cases it walks the facets of the lifted lower hull. Subtracting one row per colour leaves at most three ordinary coordinate differences in the orientation tests. Across a ridge, the next facet is the first same-colour Voronoi bisector met along its dual ray. Only neighbours in that colour’s Delaunay graph can supply this bisector. The initial cell is found by extending a centre one independent coordinate direction at a time. This also handles lower-dimensional data.

Signs are filtered with floating-point error bounds. An ambiguous sign is recomputed on the exact integer grid of the binary64 input. A zero power determinant uses successive symbolic height coefficients. These decide a triangulation while the radius calculation uses the original coordinates.

The radius pass visits simplices in decreasing dimension [1, §3.5]. Within-colour bisectors define the affine space of possible centres. For each subset of colours attaining the largest radius, intersect that space with their mutual bisectors and project one active site onto the intersection. A valid minimum has such a support by the optimality condition for a maximum of squared distances. Check the other colours and own-colour emptiness. If a nearer site blocks the relaxed optimum, the constrained minimum is on a boundary shared with a coface. Each face receives the minimum of its feasible candidate values and its incident coface values. Only after this pass are the radius and skeleton cutoffs applied.

## Coupled alpha and migration

`coupledAlphaComplex(points, { colors })` uses colour 0 for survivors X and 1 for their complement Y. Reani and Bobrowski take the nerve of the union of two families of Voronoi balls [2, Def. 3.1]. Under this labelling each cover element is the same set as in [1], at every radius. Their objective [2, Eq. 7] is the squared chromatic radius above. The colour-0 row and the full row therefore give the two complexes of the survivor ladder.

The planar 24-point limit has been removed. Pass a cloud with `d: 3` for spatial data. The default coupled skeleton has dimension three in the plane and four in space. Tied Delaunay cells receive a deterministic triangulation by symbolic height perturbation. The first index at each same-colour position participates in the mosaic. Every further copy contributes its vertex and one edge to that first index, both at squared radius zero. A vertex-only skeleton omits these edges. Positions shared by different colours keep distinct vertices. Code that counted every simplex of a tied closed-cell nerve should use the triangulated counts. An included squared birth above the finite binary64 range raises an error. A finite cutoff omits it. Subnormal births round to binary64, including zero.

Python exports `chromatic_alpha_complex`, `coupled_alpha_complex`, `color_subcomplex`, and `nested_alpha_complex`. Use keyword arguments such as `colors=labels`, `layer_count=3`, and `max_squared_radius=1`. Rust exposes the same constructions under `topolab_tda::chromatic_alpha`. Rust returns CSR vertices, offsets, and squared values in `FlatSimplices`.

For survivors S in a cloud A, the default partition uses (S, A ∖ S) with the original vertex indices. The literal ordered pair (S, A) contains a second copy of each survivor. Its colour-0 vertices are the survivors in input order, and colour-1 vertex |S| + i is input point i. Set `encoding: 'pair'` in TypeScript, pass `encoding="pair"` in Python, or call Rust’s `coupled_alpha_pair` with the same coordinates and 0/1 labels. The colour-1 subcomplex of the pair is the alpha filtration of A. In both encodings the inclusion sends each simplex of the survivor row to that same simplex in the full complex.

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
| Two interleaved noisy circles in the plane | With one colour the 16 points give 75 simplices. With alternating colours they give 143. The red and blue restrictions each contain 27. At squared-radius pairs (0, 0), (0.2, 0.5), and (0.2, 1.5), the red-to-full image ranks in degrees (0, 1) are (8, 0), (1, 1), and (1, 0). |
| Every second site of the inner circle | The survivor row contains 11 simplices in either encoding. The partition contains 55 simplices and the literal pair contains 99. Both survivor inclusions have ranks (1, 1) at (0.6, 0.7). |
| Three nested samples of a sphere | Add the two endpoints of each coordinate axis in turn. At squared radius 0.5 the shared rows are [0, 1], [0, 1, 2, 3, 6, 7, 10, 11], and all indices from 0 through 17. |
| Regular tetrahedron in three colours | Each of the three two-colour restrictions has second Betti number zero at squared radii 2.8 and 3. The full complex has second Betti numbers 1 and 0. |

The inclusion ranks use the existing persistence API over F₂. Give source simplices time 0 and the rest of the target time 1. In degree p the number of intervals born at 0 with infinite death is the rank of the map from source to target.

## References

[1] S. Cultrera di Montesano, O. Draganov, H. Edelsbrunner and M. Saghafian. *Chromatic Alpha Complexes*, §3. [arXiv:2212.03128](https://arxiv.org/abs/2212.03128).

[2] Y. Reani and O. Bobrowski. *A Coupled Alpha Complex*, Definition 3.1 and §4. [arXiv:2105.08113](https://arxiv.org/abs/2105.08113).
