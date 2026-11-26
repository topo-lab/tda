---
title: References and licences
description: The papers each method of @topolab/tda follows, the software it derives code from, its licence and its third-party notices.
---

## How to read this page

Every function of the package is Rust, compiled to WebAssembly. Where a method follows a published paper, the paper is listed below with what it is used for. Where code derives from another implementation, the entry says so; the licence and notice of that code are summarised under [Third-party notices](#third-party-notices). Citations for the research belong to the papers, not to this package.

## Papers the methods follow

### Adams et al. 2017

H. Adams et al. Persistence images. *Journal of Machine Learning Research* 18 (2017).

Used for: [persistence images](/guides/vectorizations/#persistence-images) (`persistenceImage`).

### Alvarado, Gupta and Krishnamoorthy

E. Alvarado, P. Gupta and B. Krishnamoorthy. *Box Filtration* (also referred to as *Any Dimension Polynomial Time Algorithm for Multiparameter Persistent Homology*). [arXiv:2404.05859](https://arxiv.org/abs/2404.05859).

Used for: the [box filtration](/guides/box-filtration/) (`boxFiltration`, `boxFiltrationPersistence`), written from its definitions (Def. 2.1, §2.1.1, Lemma 2.24). The paper's growth program, a linear program per box and step, is solved by exact steepest descent with a closed-form line search (its objective is L♮-convex); no LP solver is used.

### Bauer 2021

U. Bauer (2021). *Ripser: efficient computation of Vietoris–Rips persistence barcodes*. Journal of Applied and Computational Topology 5, 391–423.

Used for: the [Rips persistence](/guides/rips-complex/) of `ripsPersistence` and its representatives: persistent cohomology with clearing, implicit coboundaries, apparent and emergent pairs; the cocycles are its reduction columns. Its cohomology order is also the order of the reducer on explicit complexes and zigzag cones.

### Bauer and Edelsbrunner 2017

U. Bauer and H. Edelsbrunner (2017). *The Morse theory of Čech and Delaunay complexes*. Transactions of the American Mathematical Society 369(5), 3741–3762.

Used for: the [Delaunay–Čech complex](/guides/cech-and-witness/) (`delaunayCechComplex`) and `cechPersistence` for points in dimension 1 to 3, for its theorem only: the Čech, Delaunay–Čech and alpha filtrations of a finite point set in general position have homotopy-equivalent sublevel sets, compatibly with the inclusions, so their persistence diagrams are the same.

### Boissonnat, Guibas and Oudot 2009

J.-D. Boissonnat, L. J. Guibas and S. Y. Oudot (2009). *Manifold reconstruction in arbitrary dimensions using witness complexes*. Discrete & Computational Geometry 42.

Used for: the relaxation of the [weak witness complex](/guides/cech-and-witness/#witness-complex) (`witnessComplex`), on squared distances.

### Canova et al.

Canova, Kališnik, Moser, Rieck and Žegarac. *Persistent Homology via Ellipsoids*. [arXiv:2408.11450](https://arxiv.org/abs/2408.11450).

Used for: the Rips-type [ellipsoid complex](/guides/ellipsoid-complexes/) (`ellipsoidRipsComplex`, `ellipsoidRipsPersistence`, `ellipsoids`): a flag complex, per the paper's own Def. 2.2, not a nerve. Its reference implementation was run to record test values.

### Chen and Kerber 2011

C. Chen and M. Kerber (2011). *Persistent homology computation with a twist*. 27th European Workshop on Computational Geometry (EuroCG 2011), pp. 197–200.

Used for: the homology reduction of the Rust reducer (persistence of explicit complexes, of every builder's complex and of cubical grids of 1 axis or of 4 and more axes).

### Cohen-Steiner, Edelsbrunner and Morozov 2006

D. Cohen-Steiner, H. Edelsbrunner and D. Morozov (2006). *Vines and vineyards by updating persistence in linear time*. Proc. 22nd Annual Symposium on Computational Geometry (SoCG 2006), 119–126. DOI [10.1145/1137856.1137877](https://doi.org/10.1145/1137856.1137877).

Used for: [vineyards](/guides/vineyards/) (`vineyard`, `cubicalVineyard`, `ripsVineyard`): the decomposition D = RU over Z/2, kept under each transposition of two simplices adjacent in the filtration order (Section 3, every case), and the vines of a straight-line homotopy (Section 4).

### Cultrera di Montesano et al.

S. Cultrera di Montesano, O. Draganov, H. Edelsbrunner and M. Saghafian. *Chromatic Alpha Complexes*. [arXiv:2212.03128](https://arxiv.org/abs/2212.03128) (v4).

Used for: the [coupled alpha complex](/guides/coupled-alpha/), for its theorems only (Lemmas 3.4–3.5, Theorem 3.8: the nerve and homotopy statements for the subcomplex and complex inclusions).

### de Silva and Carlsson 2004

V. de Silva and G. Carlsson (2004). *Topological estimation using witness complexes*. Symposium on Point-Based Graphics 2004.

Used for: the weak witness relation of the [witness complex](/guides/cech-and-witness/#witness-complex) (`witnessComplex`), written from this definition.

### de Silva, Morozov and Vejdemo-Johansson 2011

V. de Silva, D. Morozov and M. Vejdemo-Johansson (2011). *Dualities in persistent (co)homology*. Inverse Problems 27(12), 124003. [arXiv:1107.5665](https://arxiv.org/abs/1107.5665).

Used for: the representative cycles of `ripsPersistence` (`representatives: { kind: 'cycles' }`): homology and cohomology have the same pairs, so the death simplices of the cohomology pass are the only boundary columns the cycle pass reduces. The same duality lets the reducer return the homology pairs from a cohomology reduction (flag skeletons, zigzag cones), and the ladder module's zigzag engine find the pairs of its cone filtration.

### Dey and Hou 2022

T. K. Dey and T. Hou (2022). *Fast Computation of Zigzag Persistence*. ESA 2022, LIPIcs 244, 43:1–43:15. DOI [10.4230/LIPIcs.ESA.2022.43](https://doi.org/10.4230/LIPIcs.ESA.2022.43). [arXiv:2204.11080](https://arxiv.org/abs/2204.11080).

Used for: [zigzag persistence](/guides/zigzag-persistence/) (`zigzagPersistence`): the zigzag is converted to one ordinary filtration of a cone complex and reduced over Z/2 by persistent cohomology. The [commutative-ladder](/guides/commutative-ladders/) module has a separate port of the same conversion, extended to GF(p). Written from the paper.

### Dey, Kim and Mémoli 2022

T. K. Dey, W. Kim and F. Mémoli (2022). *Computing Generalized Rank Invariants for 2-Parameter Persistence Modules via Zigzag Persistence and Its Applications*. SoCG 2022. [arXiv:2111.15058](https://arxiv.org/abs/2111.15058).

Used for: [commutative ladders](/guides/commutative-ladders/): the multiplicity of the full interval of a zigzag module is the rank of its limit-to-colimit map (Def. 2.5, Thm. 2.6), which every course function rests on.

### Edelsbrunner and Harer 2010

H. Edelsbrunner and J. Harer (2010). *Computational Topology: An Introduction*. AMS, section VII.1.

Used for: dimension 0 of the reducer: union-find with the elder rule along the documented order. The pairing it reproduces is that of the index filtration (H. Edelsbrunner, D. Letscher and A. Zomorodian, *Topological persistence and simplification*, Discrete Comput. Geom. 28, 2002; A. Zomorodian and G. Carlsson, *Computing persistent homology*, Discrete Comput. Geom. 33, 2005, for an arbitrary field).

### Edelsbrunner and Osang 2018

H. Edelsbrunner and G. Osang (2018). *The Multi-cover Persistence of Euclidean Balls*. SoCG 2018, LIPIcs 99:34. Journal version: Discrete & Computational Geometry 65 (2021), 1296–1313.

Used for: the [k-fold cover complex](/guides/k-fold-cover/) (`kFoldCoverComplex`, `kFoldCoverPersistence`): its "Almost Nerve" lemma, `Del_k(X, r) ≅ Cover_k(X, r)` for every r compatibly with the inclusions, is why the persistence of this filtration is multicover persistence exactly.

### Edelsbrunner and Osang, higher-order Delaunay mosaics

H. Edelsbrunner and G. Osang. *A Simple Algorithm for Higher-order Delaunay Mosaics and Alpha Shapes*. [arXiv:2011.03617](https://arxiv.org/abs/2011.03617).

Used for: the [k-fold cover complex](/guides/k-fold-cover/): its combinatorics (Algorithm 1, Theorem 5) and radii (§6, Lemmas 6–7). Theorem 5 is proved for unweighted points only, which is why the k-fold functions take no `weights` option.

### Escolar and Hiraoka 2016

E. G. Escolar and Y. Hiraoka (2016). *Persistence Modules on Commutative Ladders of Finite Type*. Discrete & Computational Geometry 55, 100–157. [arXiv:1404.7588](https://arxiv.org/abs/1404.7588).

Used for: [commutative ladders](/guides/commutative-ladders/): CL(n) is representation-finite for n ≤ 4 (Thm. 3), with 76 indecomposables for CL(4) (Fig. 17, the Auslander–Reiten quiver).

### Giunti, Hill and Ye

Giunti, Hill and Ye. *Minimal intersection radius for n growing, non-homogeneous ellipsoids in R^d*. [arXiv:2606.01548](https://arxiv.org/abs/2606.01548).

Used for: the [ellipsoidal Čech complex](/guides/ellipsoid-complexes/) (`ellipsoidCechComplex`, `ellipsoidCechPersistence`), a nerve: the per-simplex minimal intersection radius (Defs. 2.1–2.2), the two-sided dual certificate (Eq. 4), Lemmas 2.8–2.11, Theorems 2.12–2.13 and 2.17, Proposition 2.18.

### Gonzalez 1985

T. F. Gonzalez (1985). *Clustering to minimize the maximum intercluster distance*. Theoretical Computer Science 38.

Used for: the landmarks of the [witness complex](/guides/cech-and-witness/#witness-complex): the greedy farthest-point permutation seeded at index 0, an exact tie going to the smallest index. The code is an edited port of GUDHI 3.11.0's `choose_n_farthest_points` (see [GUDHI](#maria-boissonnat-glisse-and-yvinec-2014)).

### Hiraoka, Nakashima, Obayashi and Xu 2023

Y. Hiraoka, K. Nakashima, I. Obayashi and C. Xu (2023). *Refinement of Interval Approximations for Fully Commutative Quivers*. [arXiv:2310.03649](https://arxiv.org/abs/2310.03649) (v2).

Used for: [commutative ladders](/guides/commutative-ladders/) (`@topolab/tda/ladder`): intervals (4.2), essential vertices (Def. 3.3), the source-sink assignment (Ex. 3.14, Ex. 4.3), compressed multiplicities (Def. 3.16), the interval approximation and its Möbius inversion (Def. 3.25, Rem. 3.26), δ̃ and the connected persistence diagram (Defs. 4.5, 4.7), the CL(4) decomposition from course ranks (§4.1, App. A.3 Alg. 3), and the thinning and clique models (§5.2, §5.3.1). Implemented from the paper.

### Kaczynski, Mischaikow and Mrozek 2004

T. Kaczynski, K. Mischaikow and M. Mrozek (2004). *Computational Homology*. Springer, section 2.2.

Used for: the cubical boundary with its signs, for the persistence of [cubical grids](/guides/cubical-complexes/) of 1 axis or of 4 and more axes.

### Kerber, Morozov and Nigmetov 2017

M. Kerber, D. Morozov and A. Nigmetov (2017). *Geometry Helps to Compare Persistence Diagrams*. ACM Journal of Experimental Algorithmics 22, 1.4.

Used for: the [bottleneck distance](/guides/diagram-distances/) (`diagramBottleneck`): the search over candidate values with augmenting paths over a k-d tree follows its §3 (and Efrat, Itai and Katz 2001). The code is that of `@topolab/ot`'s core, so both packages give the same values.

### Le Breton, Szustakowski and Piraud

T. Le Breton, K. Szustakowski and M. Piraud. *Fast Cubical Persistent Homology on 2D and 3D Images via Union-Find, Pruning, and Lookup Tables*. [arXiv:2606.04801](https://arxiv.org/abs/2606.04801).

Used for: [cubical persistence](/guides/cubical-complexes/) of 2D images with the V-construction, following the primal and planar-dual union-find of §§3.1 and 4.1; the same union-find with Alexander duality is applied to the T-construction and to 3D volumes.

### Maria, Boissonnat, Glisse and Yvinec 2014

C. Maria, J.-D. Boissonnat, M. Glisse and M. Yvinec (2014). *The Gudhi Library: Simplicial Complexes and Persistent Homology*. Mathematical Software – ICMS 2014, LNCS 8592, Springer.

Used for: one ported file, the farthest-point sampling of the witness landmarks (an edited port of GUDHI 3.11.0's `choose_n_farthest_points`, MIT, Copyright (C) 2016 Inria), and the enclosing-ball value rule of the Čech builders (the rule of GUDHI's `MEB_filtration.h`). The alpha filtration computes the same function GUDHI computes.

### Obayashi 2018

I. Obayashi (2018). *Volume Optimal Cycle: Tightest representative cycle of a generator on persistent homology*. SIAM Journal on Applied Algebra and Geometry. [arXiv:1712.05103](https://arxiv.org/abs/1712.05103).

Used for: [volume-optimal cycles](/guides/volume-optimal-cycles/) (`volumeOptimalCycles`): the merge-tree and Alexander-duality method of §5 (Algorithm 3, Theorem 9), for (n−1)-homology on convex triangulations in Rⁿ only.

### Reani and Bobrowski 2021

Y. Reani and O. Bobrowski (2021). *A Coupled Alpha Complex*. [arXiv:2105.08113](https://arxiv.org/abs/2105.08113).

Used for: the [coupled alpha complex](/guides/coupled-alpha/) (`coupledAlphaComplex`), from Definition 3.1 and the radius function of §4.2, Eq. (7): each point's closed ball cut by its own colour's Voronoi cell, a simplex entering at the smallest radius at which its cells meet. The paper's lifted-Delaunay algorithm is not implemented; the builder enumerates every candidate minimiser of the planar convex problem, bounded to 24 points.

### Weng and Zhao 2026

Z. Weng and M. Zhao (2026). *Persistent homology via curvature-adaptive wing complexes*. AIMS Mathematics 11(1), 785–809. DOI [10.3934/math.2026034](https://doi.org/10.3934/math.2026034).

Used for: the [wing complex](/guides/wing-complex/) (`wingComplex`, `wingPersistence`, `wings`), a 2D flag complex, written from the paper. 3D is not implemented.

### Welzl 1991

E. Welzl (1991). *Smallest enclosing disks (balls and ellipsoids)*. New Results and New Trends in Computer Science, LNCS 555.

Used for: the smallest enclosing balls of the [Čech complex](/guides/cech-and-witness/) (`cechComplex`) and the Čech value rule.

### Edge collapse

J.-D. Boissonnat and S. Pritam (2020). *Edge collapse and persistence of flag complexes*. 36th International Symposium on Computational Geometry (SoCG 2020), LIPIcs 164, 19:1–19:15. DOI [10.4230/LIPIcs.SoCG.2020.19](https://doi.org/10.4230/LIPIcs.SoCG.2020.19).

M. Glisse and S. Pritam (2022). *Swap, shift and trim to edge collapse a filtration*. 38th International Symposium on Computational Geometry (SoCG 2022), LIPIcs 224, 44:1–44:14. DOI [10.4230/LIPIcs.SoCG.2022.44](https://doi.org/10.4230/LIPIcs.SoCG.2022.44).

Used for: the edge collapse `ripsPersistence` runs before H2 and up, written from the papers.

## Software code is derived from

### LEMON

LEMON 1.3.1, a C++ graph and optimisation library of the Egerváry Research Group on Combinatorial Optimization (EGRES), [lemon.cs.elte.hu](https://lemon.cs.elte.hu/). Boost Software License 1.0, "Copyright (C) 2003-2013 Egervary Jeno Kombinatorikus Optimalizalasi Kutatocsoport".

Used for: the network simplex pivot of the exact [Wasserstein distance](/guides/diagram-distances/) (`diagramWasserstein`), a Rust translation of parts of `lemon/network_simplex.h` (class `NetworkSimplex`).

### Geogram

B. Lévy. Geogram (Delaunay PSM). BSD-3-Clause.

Used for: the conventions the package's regular (weighted Delaunay) triangulations follow (insertion semantics and the 3D symbolic perturbation), behind the alpha, Delaunay–Čech and k-fold cover complexes.

## Licence

`@topolab/tda` is released under the MIT License, "Copyright (c) 2026 topolab". The full text is the `LICENSE` file in the package.

## Third-party notices

The WebAssembly modules are compiled from this package's Rust crates, the diagram-distance code of `@topolab/ot`, the wasm-bindgen runtime crates and the Rust standard library. The full notices and licence texts are in `THIRD_PARTY_LICENSES.md` in the package and at [topolab.ai/licenses/](https://topolab.ai/licenses/).

| Component | Licence | What is included |
|---|---|---|
| GUDHI 3.11.0 `choose_n_farthest_points` | MIT, Copyright (C) 2016 Inria | An edited Rust port: the farthest-point sampling of the witness landmarks |
| LEMON 1.3.1 `NetworkSimplex` | BSL-1.0 | Parts translated to Rust: the network simplex pivot of `diagramWasserstein` (the crate `ot-diagram` is `MIT AND BSL-1.0`) |
| Geogram (Delaunay PSM) | BSD-3-Clause | Conventions followed by the regular triangulations |
| musl libc `exp`, `log`, `pow`, `hypot` (with Arm optimized-routines) | MIT, Copyright © 2005-2020 Rich Felker, et al.; Copyright (c) 2018, Arm Limited | Ported operation for operation, so every target gives the same bits |
| musl `hypotl`; LLVM compiler-rt `fp_add_impl.inc`, `fp_mul_impl.inc` | MIT; Apache-2.0 WITH LLVM-exception | The software binary128 arithmetic of the coupled alpha complex: `hypot` transcribed, addition and multiplication following their structure |
| `libm` 0.2.16 | MIT (with musl, CORE-MATH, Sun, FreeBSD and Arm notices) | `hypot`, `sin` and `cos` of the ellipsoid and wing builders |
| wasm-bindgen, wasm-bindgen-shared 0.2.129 | MIT OR Apache-2.0 | Runtime crates in both modules; the generated JavaScript glue |
| js-sys 0.3.106; futures-core, futures-task, futures-util 0.3.34; pin-project-lite 0.2.17; slab 0.4.12 | MIT OR Apache-2.0 (slab: MIT) | Runtime crates in `tda.wasm` |
| once_cell 1.21.4, cfg-if 1.0.5 | MIT OR Apache-2.0 | Runtime crates in both modules |
| unicode-ident 1.0.26 | (MIT OR Apache-2.0) AND Unicode-3.0 | A dependency of wasm-bindgen-shared, in both modules |
| Rust standard library (toolchain 1.98.1), with dlmalloc 0.2.13, hashbrown and compiler_builtins | MIT OR Apache-2.0; Unicode-3.0 for `core`'s Unicode tables | Linked into both modules by the compiler |

Where a crate is offered as "MIT OR Apache-2.0", the package takes the MIT branch. The commutative-ladder module (`ladder.wasm`) is the package's ladder crates, with wasm-bindgen and the crates marked above.

## Citing the package

To cite the software itself: topolab, *topolab TDA*, version 0.3.0 (`@topolab/tda`), MIT, [topolab.ai](https://topolab.ai), contact dev@topolab.ai. Cite the papers above for the methods.
