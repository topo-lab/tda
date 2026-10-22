# Commutative ladders: `@topolab/tda-wasm/ladder`

Persistence modules over the commutative ladder CL(n), computed from data:

- **CL(n) for n ≤ 4, exact.** The multiplicity of each of the 76
  indecomposables of CL(4) — 55 intervals and the 21 non-intervals N1…N21 — in
  `H_q` of a ladder filtration, over GF(p). CL(1), CL(2) and CL(3) need no
  algorithm of their own: they embed in CL(4) by extension by zero, and the
  summands are reported on CL(n) (3, 11 and 29 indecomposables).
- **CL(n), the interval approximation.** The source-sink interval
  approximation δ and the connected persistence diagram (cPD), written as the
  Explorer's `topoLab.cpd.v1` record.

Both are computed by **zigzag persistence of subcomplexes** of the input; the
representation of CL(n) (bases and matrices) is never formed on that path.
The engine is the Rust workspace `ladder/` (crate `tda-ladder`:
pure Rust, `#![forbid(unsafe_code)]`, no runtime dependencies; crate
`tda-ladder-wasm`: the wasm-bindgen surface), built by
`scripts/build_ladder.sh` into `dist/ladder/` and wrapped by
[`src/ladder.ts`](../src/ladder.ts), exported as `@topolab/tda-wasm/ladder`
(its binary as `@topolab/tda-wasm/ladder.wasm`), a module of its own beside
the package root's.

The mathematics is from

- **[HNOX]** Y. Hiraoka, K. Nakashima, I. Obayashi, C. Xu, *Refinement of
  Interval Approximations for Fully Commutative Quivers*,
  [arXiv:2310.03649](https://arxiv.org/abs/2310.03649) (v2) — numbering below
  is v2's;
- **[EH]** E. G. Escolar, Y. Hiraoka, *Persistence modules on commutative
  ladders of finite type*, Discrete Comput. Geom. 55 (2016),
  [arXiv:1404.7588](https://arxiv.org/abs/1404.7588);
- **[DKM]** T. K. Dey, W. Kim, F. Mémoli, *Computing generalized rank
  invariants for 2-parameter persistence modules via zigzag persistence and
  its applications*, SoCG 2022, [arXiv:2111.15058](https://arxiv.org/abs/2111.15058);
- **[DH]** T. K. Dey, T. Hou, *Fast Computation of Zigzag Persistence*, ESA
  2022, [arXiv:2204.11080](https://arxiv.org/abs/2204.11080).

No implementation of these papers was installed or run, and none of their
source was read, while the engine was written: of commutazzio, only the
README and LICENSE were read, for licence facts. Its licence statements disagree
(`setup.py` and the MIT notice at the head of `LICENSE` say MIT; the README
and the GPL-3.0 text in the rest of `LICENSE` say GPL-3.0); RuCPD is GPL-3;
both depend on FZZ, which is academic-use only. No code from them is
included, and none is a dependency. The zigzag conversion is ported from
`archive/cpp:test/native/zigzag_fast.hpp` (from 2026-10-11 archive/cpp:test/native/zigzag_fast.hpp,
the oracle of the main module's Rust port; on the branch `archive/cpp`
since 2026-10-16), which was written from [DH] after reading
Dionysus 2's `zigzag-cone.h` (BSD-3) as prior art. The oracles are our own
(see *Validation*). commutazzio's CL(4) decomposition was compared with the
engine's afterwards, as a black box and with fzzpy and FZZ not installed
(see *Comparison with commutazzio*).

The two Rust zigzag ports remain separate. This crate's
`tda-ladder/src/zigzag.rs` carries oriented boundaries over GF(p), constructs
subcomplex tours and reduces the requested homology dimension. The main
module's `rust/tda-core/src/zigzag.rs` accepts arbitrary cell ids and explicit
Z/2 boundaries, preserves the C++ input checks and error texts, and reduces
every dimension in one cone. Sharing that code would change the ladder's
input and reduction paths; this migration leaves its algorithms unchanged.

## Input: a ladder filtration

The general model (5.1) of [HNOX]: one simplicial complex `K`; for every
simplex `σ`, the column `lower(σ) ∈ 1..n` at which it enters the **lower** row
and the column `upper(σ)` at which it enters the **upper** row, `0` meaning
never. The complex at vertex `(c, r)` of CL(n) is
`X_(c,r) = { σ : entry_r(σ) ≠ 0, entry_r(σ) ≤ c }`. The engine checks, and
refuses input that violates:

- closure — every codimension-1 face of a listed simplex is listed;
- monotonicity — `entry_r(τ) ≤ entry_r(σ)` for every face `τ` of `σ`, in both rows;
- the upper row contains the lower — `upper(σ) ≤ lower(σ)` ("never" is larger
  than every column);
- vertices distinct within a simplex, no simplex listed twice, columns in `0..=n`,
  `p` a prime below 2^31.

The wrapper checks types and ranges first: a wrong type is a `TypeError`, a
value out of range (`coeff` not a prime from 2 to 2^31 − 1, `dim` negative,
`n` above 4 for `decomposeCL4`) a `RangeError`, each naming the parameter.
Input the engine refuses is a `RangeError` carrying the engine's message
(`invalid input: …`); any other engine failure is an `Error`.

Vertices of CL(n) are written `[column, row]` with row 1 the lower row, as in
the Explorer records. Interval ends are **inclusive** inside the engine;
`connectedPersistenceDiagram` converts to the record's **exclusive** deaths.

## Definitions implemented

| object | where | code |
|---|---|---|
| CL(n) = G_{n,2}, paths ⇔ `u ≤ v` | [HNOX] Def 2.21, Thm 2.22 | `ladder.rs` |
| intervals `[b,d]_1`, `[b,d]_2`, `[b2,d2]_2 ⊔ [b1,d1]_1`, `b2 ≤ b1 ≤ d2 ≤ d1` | (2.2), (4.2) | `ladder::intervals` (Explorer order) |
| essential vertices | Def 3.3 | `Interval::essential_vertices` |
| Hasse quiver, source-sink assignment ξss; fork `t ← s → t'` as `s → t ← s → t'` | Def 3.12, Ex 3.14, Ex 4.3, Rem 4.9, Fig 13 | `Interval::ss_course` |
| tour, course function `f_(C,F)(M)` = multiplicity of the longest interval | Def 3.10, Def 4.2, (4.1) | `courses.rs` (data), `Module::tour_rank` (matrices) |
| full-interval multiplicity = rank(lim → colim) | [DKM] Def 2.5, Thm 2.6 | `repr::zigzag_rank`, `Module::tour_rank` |
| ξss-compressed multiplicity `c(I)` | Def 3.16 | `approx::ss_compressed_multiplicities` |
| cover `Cov I`, join `⋁S` | Def 3.23 | `ladder::cover`, `ladder::join` |
| interval approximation `δ`: `c(I) = Σ_{J≥I} δ(J)` | Def 3.25, (3.1) | `approx::mobius` |
| `δ(I) = Σ_{S⊆Cov I} (−1)^{#S} c(⋁S)` | Rem 3.26 | `approx::mobius` (checked against the recursion) |
| `δ̃` (rows absorb their couplings) | Def 4.5 | `approx::delta_tilde` |
| cPD on `T_1 ⊔ T_2 ⊔ T_{2/1}`, exclusive deaths | Def 4.7, Rem 4.8 | `src/ladder.ts` `connectedPersistenceDiagram` |
| CL(4): `r = A d`, `d = A⁻¹ r` over 76 courses | §4.1, App. A.3 Alg 3 | `cl4.rs` |
| the 21 non-interval dimension vectors | [HNOX] Fig 15 (after [EH] Fig 17) | `cl4_data.rs` |

## How it is computed

**Zigzag persistence over GF(p)** (`zigzag.rs`). The FastZigzag conversion of
[DH] §3, ported from this package's own C++ engine (`archive/cpp:test/native/zigzag_fast.hpp`
until 2026-10-11, then archive/cpp:test/native/zigzag_fast.hpp, on the branch
`archive/cpp` since 2026-10-16; Z/2) to
Rust and extended to GF(p): every insertion creates a *copy* (non-repetitive
form), the copies are listed by birth and their cones `w·c` by decreasing
death, with signed cone boundaries `∂(w·v) = v − w`, `∂(w·c) = c − w·∂c`.
Pairs are read back by [DH] Props 15 and 19 (the rule documented in the C++
header). The pairs are found by reducing the anti-transposed coboundary
matrix — persistent cohomology with clearing — which yields the same pairs as
homology (de Silva, Morozov, Vejdemo-Johansson 2011) with 16–27× fewer column
additions on the Rips ladders measured; GF(2) has a coefficient-free path. For `H_q` only cells of
dimension `≤ q+1` enter, and only cone columns of dimensions `q+1`, `q+2` are
reduced.

**Walks and checkpoints** (`courses.rs`). A walk through comparable vertices
of CL(n) becomes a cell-wise zigzag from `∅`: the difference between
consecutive complexes is inserted (or removed, cofaces first) column by
column. After each vertex the walk records a *checkpoint*. Restricting the
zigzag module to the checkpoints composes maps that all point one way, so it
is the tour, and a bar of the big zigzag restricts to the checkpoints it
covers. A course function is therefore the number of bars alive at its first
and its last checkpoint.

**All `c^ξss` from `n(n+1)/2` zigzags** (`approx.rs`). For a two-row interval
`[b2,d2]_2 ⊔ [b1,d1]_1` the course ξss visits `(b2,2)` (if `b2 < b1`),
`(d2,2)`, `(b1,1)`, `(d1,1)` (if `d1 > d2`) — all on the single walk
`(1,2) → … → (d2,2) ← (b1,1) → … → (n,1)`, which depends only on `(b1, d2)`,
with one-way steps between them. One zigzag per pair `b1 ≤ d2` gives `c` for
every `b2 ≤ b1` and `d1 ≥ d2`; the walk for `(1, n)` also covers both rows.
Counting bars that cover checkpoint pairs is one 2-D prefix sum per zigzag.

**CL(4)** (`cl4.rs`). One zigzag per course (76). `A` (76 × 76, integer) is
computed over the working field from the 55 interval modules (`f_c(V_J) =
[labels ⊆ J]`) and the 21 bricks, checked invertible (det mod 2^61−1 ≠ 0).
`d = A⁻¹ r` is solved modulo 2^61−1, lifted to the symmetric range and checked
in exact `i128` arithmetic against `A d = r` — a proof that `d` is the unique
rational solution. A non-integral or negative `d` is refused with an error.
(`A` turns out to be unimodular, det A = −1, so `A⁻¹` is an integer matrix.)

**CL(1)…CL(3) inside CL(4)** (`cl4::padding`). CL(n) is the full convex
subquiver of CL(4) on its last `n` columns. Extension by zero `E` — `M` on
those columns, `0` on columns `1..4−n`, zero maps out of the zero spaces — is
exact and **fully faithful**: a morphism `E(M) → E(N)` vanishes on the padded
columns and is a morphism `M → N` on the rest, since arrows out of the padded
columns start at zero spaces and constrain nothing. So `End E(M) ≅ End M`:
`E` preserves indecomposability and isomorphism classes, commutes with `⊕`,
and by Krull–Schmidt the CL(4) decomposition of `E(M)` is `⊕ E(L)^{d(L)}` with
the CL(n) multiplicities. On a filtration `E` shifts every entry column by
`4 − n` (never stays never), so the padded columns hold the empty complex,
whose homology is 0. `decomposeCL4` does exactly that, decomposes on CL(4),
**checks that no summand meets the padded columns** (it throws otherwise — a
bug, never data), and maps each summand back by dropping those columns:
intervals in CL(n) coordinates, non-intervals named `N[upper row/lower row]`
by their CL(n) dimension vector — CL(3)'s two are `N[121/011]` and
`N[110/121]`, the extensions N1 and N9 ([HNOX] Remark 6.1); CL(1) and CL(2)
have none. The CL(4) names stay available (`cl4Name`, `cl4Index`).

## Choices where the papers leave room

- **The 76 courses** are the Explorer record's (`cl4_courses.json`): Algorithm 3
  in the Explorer's candidate order (55 source-sink courses, then all A1–A6
  courses by type and label). The Rust test `algorithm_3_reproduces_the_record`
  reruns Algorithm 3 and gets exactly these 76 courses and the rank-by-type line
  8 / 30 / 40 / 65 / 68 / 76.
- **The bricks.** The record's 21 non-interval representatives were found over
  GF(32749) by a {0,1} search; over **GF(2) 19 of them split, over GF(3) 7 do**
  (e.g. N1 has `[1 1]·[1;1] = 2`). The engine uses instead the first {0,1}
  representatives in the same search order that are bricks over *every*
  field: their squares commute over Z and the integer End system has all
  invariant factors 1 (Smith normal form), so `dim End = 1` in every
  characteristic (`brick_search.rs`, generated `cl4_universal.rs`). Over
  GF(32749) they are isomorphic to the record's (Hom both ways 1-dimensional,
  equal course values), and the course matrix `A` comes out the same over
  GF(2), 3, 5, 7, 32749 and 2^31−1.
- **Möbius over covers.** Remark 3.26 states the cover/join formula when joins
  exist; for CL(n) the test `mobius_formula_equals_recursion` checks it against
  the defining recursion `δ(J) = c(J) − Σ_{I>J} δ(I)` for n ≤ 7, and
  `cover_matches_definition` checks the closed form of `Cov I` against the
  definition (covers are exactly the one-vertex extensions).
- **Forks.** Example 4.3 rewrites a fork as an A4 course with a repeated first
  arrow and says the function is unchanged; from data the engine evaluates the
  fork's three checkpoints `(d2,2) ← (b1,1) → (d1,1)` directly.
- **One-index classes.** A point `(b, b+1)` (alive at one column) is kept in
  the record; the Explorer's `/cpd` has a lifetime filter.
- **Field.** The papers fix an arbitrary field; the engine takes any GF(p),
  `p < 2^31`; results can depend on `p` (they do for the record's N1 over GF(2)).

## API (`@topolab/tda-wasm/ladder`)

```ts
import { load, intervalApproximation, connectedPersistenceDiagram,
         decomposeCL4, courseRank, cl4Catalogue, clnCatalogue, ripsThinningLadder } from '@topolab/tda-wasm/ladder';

await load();                       // Node reads ladder.wasm from the package; browsers fetch it
const f = { n: 4, simplices: [[0], [1], [2], [0, 1], [1, 2], [0, 2], [0, 1, 2]],
            lower: [1, 1, 1, 2, 2, 3, 0], upper: [1, 1, 1, 1, 1, 2, 4] };
const a = intervalApproximation(f, { dim: 1, coeff: 2 });          // c, δ, δ̃ per interval
const record = connectedPersistenceDiagram(a, { title: '…', provenance: '…' }); // topoLab.cpd.v1
const d = decomposeCL4(f, { dim: 1 });                           // n ≤ 4: summands on CL(n) (+ CL(4) names)
clnCatalogue(3);                                                 // CL(3)'s 29 indecomposables via CL(4)
courseRank(f, [[2, 1], [2, 2]], { dim: 1 });                     // any alternating course
const ladder = ripsThinningLadder(points, { keep, edgeLengths }); // points { coords, d }: the §5.2 model with Rips
```

`load(source?)` takes the binary from a URL, a `Response`, its bytes or a
compiled `WebAssembly.Module` instead, and writes nothing to `globalThis`;
`unload()` drops the engine, `isLoaded()` says whether it is loaded, and
`version()` is the package version. The options are `{ dim, coeff }`
(`coeff` defaults to 2), and the results carry `dim` and `coeff`.
`intervalName(iv)` writes an interval as `[b,d]_1`, `[b,d]_2` or
`[b2,d2]_2 ⊔ [b1,d1]_1`. `ripsThinningLadder` takes a point cloud
`{ coords, d }`, the strictly increasing edge lengths `ℓ_1 < … < ℓ_n` (a
simplex enters at the first `ℓ_i` at least its diameter) and `maxSimplexDim`
(default 2). A record's `generator` is `@topolab/tda-wasm/ladder <version>
(connectedPersistenceDiagram)` unless the caller gives one.

`flattenLadderFiltration` gives the typed-array form every function also
accepts (`offsets`, `vertices`, `lower`, `upper` as `Uint32Array`).

## Validation

Rust (`cd ladder && cargo test`: 56 tests in `tda-ladder`, 1 in `tda-ladder-wasm`):

- **zigzag vs dense algebra**: random repetitive zigzags (cells inserted and
  removed again); for every window `[i, j]` the number of bars alive at both
  ends equals rank(lim → colim) of the homology zigzag computed with explicit
  bases (`homology.rs`), in H0–H2 over GF(2), GF(3), GF(5); the homology and
  cohomology reducers give identical bars.
- **course ranks and every `c^ξss` from data** equal the dense values of the
  explicit representation `H_q(X)` on random ladder filtrations (random
  complexes, the clique model of [HNOX] §5.3.1), n = 1…6, over GF(2, 3, 5, 7).
- **CL(4) decomposition, two independent ways**: the zigzag decomposition of
  random filtrations equals the decomposition of the explicit module by
  **Hom dimensions** (`d = H⁻¹ (dim Hom(L, M))_L`, Auslander), which uses no
  course at all; direct sums of indecomposables in random bases decompose
  exactly; **every one of the 76 indecomposables, and random sums, realized as
  H_1 of a filtration** (`models::realize_module`: generator loops, relation
  discs) decompose back exactly from data over GF(2, 3, 5, 32749).
- **interval approximation**: interval modules approximate to themselves and
  interval-decomposable modules to their barcode (Thm 3.24); rank invariance on
  every path (Thm 3.29); `δ̃` on each row is that row's diagram (Prop 4.6); a
  negative `δ` only with a non-interval summand (Prop 6.2); additivity over the
  exact CL(4) decomposition; realized CL(n) modules with bricks at random
  columns (negative couplings occur); [HNOX] **Example 4.10** (`X_a`: coupling
  of multiplicity 1, `X_b`: none).
- **CL(1)…CL(3)** (`cl4::tests::cln_*`): the catalogue has 3, 11, 29
  indecomposables, its intervals are exactly the intervals of CL(n), every
  restriction is a brick over GF(2), GF(3), GF(32749); for n = 1, 2, 3 the
  zigzag decomposition of random filtrations equals the Hom-dimension and the
  dense decompositions of the explicit module over GF(2), GF(3), GF(2^31−1);
  every CL(n) indecomposable and random sums, realized as filtrations,
  decompose back exactly over the same fields; interval-decomposable results
  equal `δ` computed on CL(n) itself (Thm 3.24); the padding check refuses a
  crafted summand on a padded column.
- **the record**: Algorithm 3 reproduces its 76 courses; the Explorer's brick
  search, ported, reproduces its 21 bricks over GF(32749).
- **[HNOX] Example 4.1 (CL(3), 29 indecomposables)**: all A3 courses (`f` and
  `g`) reach rank 26 and the footnote's three A4 courses reach 29, as stated.
  For A1 + A2 alone the paper states 16; the engine gets **18**, which is
  forced — the 18 functions are `J ↦ [Conv{x,y} ≤ J]` on interval modules for
  18 distinct rectangles, a unitriangular system (the CL(4) record likewise has
  8 + 22 = 30 at full rank). We read the 16 as a slip in the paper.

Node (`test/ladder.test.mjs`): the catalogue equals the record; Example 4.10;
CL(1)…CL(3) (catalogue sizes, Remark 6.1's two non-intervals, the record's N1
and N9 restricted to CL(3) and decomposed back, Rips ladders on CL(2) and CL(3)
whose decomposition equals `δ` on the same ladder);
the record's bricks realized and decomposed back over GF(5), GF(32749) (and
not N1 over GF(2)); the cPD rows of a Rips thinning ladder equal **Ripser's**
diagrams of the two clouds (Prop 4.6 against an independent engine); every
record passes the `topoLab.cpd.v1` rules of the Explorer's parser.

## Worked example

`node examples/ladder/rips_thinning_cpd.mjs` — the committed `dogbone_2d`
cloud (66 points: two lobes and a neck) and every other point of it, Rips
complexes at 8 edge lengths, H_1 over GF(2) →
`examples/ladder/cpd_dogbone_thinning.json`.
Upper row: the neck loop `(1,3)` and the two lobe loops `(2,6)×2`; lower row:
`(2,6)`, `(2,7)`; couplings join each lobe to a lower class, one of which dies
a column later in the thinned cloud; the neck loop has no partner. The same
cloud at 4 edge lengths decomposes over CL(4) as `[1,1]_2 ⊕ [1,2]_2⊔[1,2]_1 ⊕
[1,2]_2⊔[1,3]_1` (interval-decomposable).

`node examples/ladder/realized_n1_cpd.mjs` — point clouds rarely produce
non-interval summands, so this one builds a 349-simplex filtration whose H_1
is the non-interval N1 of CL(4) and computes, from the filtration alone, the
decomposition (N1 alone) and the diagram
`examples/ladder/cpd_realized_N1.json`:
its coupling `(2,4) — (3,5)` has multiplicity −1 (Proposition 6.2) and an upper
endpoint that is not an upper point (Remark 4.8). Each of the 21 non-interval
bricks, realized this way, shows a negative coupling.

Both records pass the Explorer's own `parseCpdRecord` (checked by running the
Explorer's record parser outside the app) and can be served
by `/cpd` in place of the invented `cpd_example.json`.

## Performance

`node benchmarks/benchmark_ladder.mjs` (wasm) and
`cargo run --release -p tda-ladder --example bench_ladder` (native) on Rips
thinning ladders of noisy circles; results in
`benchmarks/benchmark_results_ladder.json`. The cost is `n(n+1)/2` zigzags (76
for CL(4)), each roughly linear in the insertions and removals of its walk
(about `2–3 |K|`). Measured 2026-10-04, Apple silicon, Node 24, wasm (median
of 3, H_1 over GF(2), every other point kept; ℓ is the largest edge length):

| cloud | simplices | CL(4) | CL(8) | CL(16) | CL(4) decomposition |
|---|---:|---:|---:|---:|---:|
| noisy circle, 60 points, ℓ ≤ 1.2 | 4,573 | 17 ms | 53 ms | 219 ms | 112 ms |
| dogbone_2d, 66 points, ℓ ≤ 1.3 | 17,158 | 224 ms | 625 ms | 2.3 s | 0.96 s |
| noisy circle, 120 points, ℓ ≤ 1.2 | 36,270 | 1.0 s | 0.98 s | 4.2 s | 2.9 s |
| noisy circle, 200 points, ℓ ≤ 0.6 | 37,622 | 294 ms | 834 ms | 3.5 s | 1.7 s |
| noisy circle, 300 points, ℓ ≤ 0.45 | 70,200 | 584 ms | 1.8 s | 7.3 s | 3.4 s |

GF(3) costs 7–20 % more than GF(2). Native release builds are about 1.7×
faster (70,200 simplices: CL(8) 1.0 s, CL(16) 4.2 s, decomposition 1.9 s).
Coarse ladders cost more per zigzag (the 120-point circle at n = 4: 100 ms
per zigzag against 27 ms at n = 8): a column that admits many simplices at
once leaves the reduction more fill-in. Inserting each difference column by
column (`walk_ops`) rather than sorted by dimension across columns made the
CL(4) decomposition of that ladder 3.5× faster.

## Comparison with commutazzio

`benchmarks/ladder_decomposition/` (RESULTS.md,
2026-10-10) compares `decomposeCL4` with commutazzio 0.5.2's CL(4)
decomposition (`total_decomposition_computation`), run as a black box in its
own virtual environment. commutazzio is installed with `--no-deps` and
without fzzpy, so FZZ is not installed and never runs there; the installer
fails if `import fzzpy` or `import fzz` succeeds, and the worker checks
`sys.modules` after every call. It is not a test oracle.

- **Agreement:** 471 of 471 decompositions of H_1 agree, summand by summand:
  115 ladder filtrations with n ≤ 4 (6 to 37,622 simplices) over GF(2),
  GF(3), GF(5), and the 42 realized bricks also over GF(7), GF(11),
  GF(32749). commutazzio decomposes CL(4) only (n = 2: `ValueError`, n = 3:
  `NotImplementedError`), so its n < 4 inputs were extended by zero to CL(4).
- **Time** (median of 5 alternated rounds, H_1, one Apple M2 Ultra, other
  jobs running, 1-minute load average 6 to 13): at GF(2) on 4 inputs of 17
  to 17,158 simplices,
  commutazzio took 32 ms to 29.08 s and the engine 0.64 ms to 952 ms
  (27.0× to 50.4×); on the 508-simplex realized N11, commutazzio took
  125–168 ms at GF(2) to GF(11) and 25.96 s at GF(32749), the engine
  6.21–7.89 ms at every one of those primes. This is a single in-repository
  run, not independently reviewed and not repeated under the rule that each
  competitor is timed in its fastest configuration.

## Not done

- Essential assignments other than ξss (ξcc, ξtot, boundary caps) and
  partial interval approximations (§3.3) are not exposed.
- Other orientations τ_n of the ladder (only equi-oriented CL(n)).
- No representatives (cycles) for the bars or summands.
- Alpha complexes: `Alpha(P', r)` is not a subcomplex of `Alpha(P, r)`, so the
  thinning model is offered with Rips; any other ladder filtration can be passed
  directly.
- Threads: the `n(n+1)/2` zigzags are independent but run one after another.
