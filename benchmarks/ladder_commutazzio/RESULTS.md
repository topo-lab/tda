# tda-wasm/ladder and commutazzio on the same ladder filtrations

Branch `bench/ladder-commutazzio` (from `feat/ladder-engine` at `a163ff5d`),
2026-10-05. commutazzio 0.5.2, the implementation of [HNOX] by its authors,
was installed in a separate venv and run as a black box through its public
API, next to our engine (`tda-wasm/ladder`, wasm in Node). Nothing from
commutazzio, fzzpy or FZZ is used by or copied into the engine.

[HNOX] Y. Hiraoka, K. Nakashima, I. Obayashi, C. Xu, *Refinement of Interval
Approximations for Fully Commutative Quivers*, arXiv:2310.03649 (v2 numbering).
[EH] E. G. Escolar, Y. Hiraoka, *Persistence modules on commutative ladders of
finite type*, Discrete Comput. Geom. 55 (2016).

## Summary

- **Agreement on every input.** 135 ladder filtrations, CL(n) for n = 2…8,
  6 to 37,622 simplices. Over GF(2) the interval approximation δ on every
  interval of CL(n) and δ̃ on every one-row interval agree exactly in H_0 and
  H_1 (135/135 each). These are the numbers the connected persistence
  diagram is drawn from, including the 27 negative entries. GF(2) is
  commutazzio's only field for the cPD. Its `dots` and `lines` tables are
  exactly what our δ and δ̃ predict (270/270), except that `lines` leaves out
  zero-length couplings. The CL(4) decompositions agree on all 115 inputs with
  n ≤ 4 over GF(2), GF(3) and GF(5), and on the 42 realized bricks also over
  GF(7), GF(11) and GF(32749).
- **No mathematical disagreement.** What differs is coverage and drawing.
  commutazzio computes the cPD over GF(2) only. It has no CL(3) and decomposes
  CL(4) only. Its I_k labels order the one-row intervals differently, and its
  `lines` drop segments of zero length. The field dependence of the record's
  bricks is the same in both engines. See *Differences*.
- **Time.** Medians over 5 alternated rounds:
  - cPD: commutazzio 5.0–9.7 s, ours 0.28 ms–0.99 s. On the four inputs with
    17,000 simplices or more, commutazzio is 9–25× slower.
  - Every cPD call in commutazzio took 4.6 s or more, because it starts 16–17
    Python processes that use over 50 s of CPU between them.
  - CL(4) decomposition: commutazzio 17 ms–29 s at GF(2), 26 s at GF(32749).
    Ours 0.67 ms–0.96 s. commutazzio is 26–37× slower at GF(2) and 3,300×
    slower at GF(32749).

## Licences, as installed

Read from the installed files and the clones they were built from
(`install_commutazzio.sh` pins the revisions):

| package | version, revision | licence as installed |
|---|---|---|
| commutazzio | 0.5.2, `660d33b` (github.com/CommutativeGrid/commutazzio) | `METADATA`: `License: MIT`, classifier `License :: OSI Approved :: MIT License`. The installed `LICENSE` file (681 lines) is an MIT notice followed by the full text of the GNU GPL v3. The notice reads "Copyright 2023 Interval Approximation Practical Application Team (平岡研究室区間近似実用化チーム), Kyoto University", then the MIT permission and warranty text. The README says: "This project is licensed under the GNU General Public License v3.0". |
| fzzpy | 0.7.0, `be9ee48` (github.com/CommutativeGrids/fzzpy) | No licence file and no licence field in `METADATA`. README: "This project is a wrapper around the [fzz](https://github.com/taohou01/fzz) library. We do not introduce any new licensing terms. Please refer to the original license of the fzz project for usage terms and conditions." FZZ's source is vendored in its `src/` and compiled into `_core_fzzpy.so`. |
| FZZ (inside fzzpy) | github.com/taohou01/fzz | No licence file, and no licence header in the vendored files. The README's "License" section, verbatim: "THIS SOFTWARE IS PROVIDED "AS-IS". THERE IS NO WARRANTY OF ANY KIND. NEITHER THE AUTHORS NOR PURDUE UNIVERSITY WILL BE LIABLE FOR ANY DAMAGES OF ANY KIND, EVEN IF ADVISED OF SUCH POSSIBILITY. This software was developed (and is copyrighted by) the CGTDA research group at Purdue University. Please do not redistribute this software. This program is for academic research use only. This software uses the Boost and phat library, which are covered under their own licenses." |
| phat (inside fzzpy) | v1.5, submodule `libs/phat` at `872ca92` | LGPL-3.0 (`COPYING` is the GPL v3, `COPYING.LESSER` the LGPL v3, and the headers carry the LGPL notice; README: "Copyright 2013–2017 IST Austria"). |
| cpes | 0.5.0, `25dfec6` (github.com/Commutative-Ladders/cpes) | MIT ("Copyright 2021 Interval approximation group, Hiraoka Laboratory"). |

commutazzio's own licence is stated two ways: MIT in the package metadata,
GPL v3 in the README, and both texts in `LICENSE`. Every cPD it computes runs
through FZZ, whose terms allow academic research use only and forbid
redistribution. So the venv and the clones stay on this machine and are not
committed. This directory commits only our scripts, which call commutazzio's
public API from a separate process. tda-wasm neither depends on nor contains
any of these packages. Whether running FZZ for this comparison counts as
"academic research use" is for the user to decide.

## Inputs

`cases.mjs` writes every case once as JSON, and both engines read the same
file. Each case is `{n, simplices, lower, upper}`: simplices listed faces
first, with each simplex's entry column in each row (1…n, 0 for "never").
`results/cases.sha256` holds the SHA-256 of every file used.

| family | cases | n | simplices | what |
|---|---|---|---|---|
| example | 2 | 4 | 17, 18 | [HNOX] Example 4.10, X_a and X_b |
| dogbone | 2 | 8, 4 | 17,158 | the worked example `examples/ladder/rips_thinning_cpd.mjs`: Rips complexes of `dogbone_2d` (66 points) and of every other point of it, at radii 1.3·k/8 (and 1.3·k/4) |
| random | 28 | 2…8, four each | 23–42 | random 2-complexes on 9 vertices, random monotone entry columns, 20% of lower entries "never" |
| realized-interval | 55 | 4 | 6–531 | H_1 is exactly one interval module of CL(4), one case per interval |
| realized-record-brick | 21 | 4 | 349–888 | H_1 is N_k given by the record's 0/1 matrices (`ladder/fixtures/cl4_courses.json`) |
| realized-universal-brick | 21 | 4 | 325–816 | H_1 is N_k given by our universal matrices (`ladder/tda-ladder/src/cl4_universal.rs`), a brick over every field |
| rips | 6 | 4, 8 | 4,573–37,622 | Rips thinning ladders: seeded noisy circles (60, 120, 200 points) and every other point of each, at radii r·k/n with r = 1.2, 1.2, 0.6 |

## How commutazzio was driven

It was used as a black box. The calls come from its README, its docstrings
and the calls in its example notebooks. Its source was not read. The only
source lines seen are the ones exception tracebacks printed (the CL(3) error
below), plus a keyword search of fzzpy's vendored FZZ files for licence
headers, which found none. `cz_worker.py` uses only:

- `SimplexTree().insert(simplex, column)` for each row (a "never" entry is
  not inserted), then `CLFiltration(upper=…, lower=…, ladder_length=n)`;
- `CLInvariants(clf)` with its defaults (`enable_multi_processing=False`,
  `algorithm_phat='chunk_reduction'`), then `cPD_computation(homology_dim=q)`
  and `total_decomposition_computation(dim=q, prime=p)`;
- the attributes of the results: `cPDs[-1].delt_ss`, `.dotdec`, `.dots`,
  `.lines`, and `decompositions_all[-1].to_dict()`.

The precomputed-interval cache was set up as the README recommends ("Use
Precomputed Intervals for Faster Computations", up to n = 8). Building it
takes milliseconds at these n.

The meaning of each output was read off the data, then checked on every
case:

| commutazzio | ours |
|---|---|
| `delt_ss[((b1, d1), (b2, d2))]`: 0-based inclusive columns, **lower row first**, `(n, −1)` for a row the interval misses | `delta` of `[b2+1, d2+1]_2 ⊔ [b1+1, d1+1]_1` |
| `dotdec['b1,d1,b2,d2']`, same order, one-row keys | `deltaTilde` of that one-row interval (Def 4.5) |
| `dots`: `U` at (b, d) for `[b,d]_2`, `D` at (d, b) for `[b,d]_1`, 1-based inclusive, multiplicity δ̃ ≠ 0 | the one-row points of the cPD (our `topoLab.cpd.v1` records store (b, d+1): exclusive deaths) |
| `lines`: the segment from the `D` dot of the lower row to the `U` dot of the upper row, multiplicity δ ≠ 0 | the couplings of the cPD |
| decomposition labels `I1`…`I55`, `N1`…`N21` | our names, table below |

The row order of the `delt_ss` keys is the only reading under which every
two-row key satisfies (4.2), b2 ≤ b1 ≤ d2 ≤ d1 (`key_order` in
`compare.py`). The I_k labels were mapped by decomposing the 55 realized
interval modules. The N_k labels use our numbering, which is the record's:
each of our universal N_k comes back from commutazzio as N_k at all six primes.

## Agreement

`compare.py`, 2026-10-05, 83 minutes. Most of that was commutazzio's
decompositions of the two largest CL(4) inputs and its GF(32749) runs.
"δ, δ̃" counts cases where δ agrees on every interval of CL(n) and δ̃ agrees
on every one-row interval.
"dots + lines" counts (case, degree) pairs. "dec." counts H_1 decompositions.
For n < 4, commutazzio gets the input extended by zero to CL(4).

| family | cases | n | \|K\| | δ, δ̃ H0 | δ, δ̃ H1 | dots + lines | dec. GF(2) | dec. GF(3) | dec. GF(5) | dec. GF(7) | dec. GF(11) | dec. GF(32749) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| example | 2 | 4 | 17–18 | 2/2 | 2/2 | 4/4 | 2/2 | 2/2 | 2/2 | — | — | — |
| dogbone | 2 | 4,8 | 17158 | 2/2 | 2/2 | 4/4 | 1/1 | 1/1 | 1/1 | — | — | — |
| random | 28 | 2,3,4,5,6,7,8 | 23–42 | 28/28 | 28/28 | 56/56 | 12/12 | 12/12 | 12/12 | — | — | — |
| realized-interval | 55 | 4 | 6–531 | 55/55 | 55/55 | 110/110 | 55/55 | 55/55 | 55/55 | — | — | — |
| realized-record-brick | 21 | 4 | 349–888 | 21/21 | 21/21 | 42/42 | 21/21 | 21/21 | 21/21 | 21/21 | 21/21 | 21/21 |
| realized-universal-brick | 21 | 4 | 325–816 | 21/21 | 21/21 | 42/42 | 21/21 | 21/21 | 21/21 | 21/21 | 21/21 | 21/21 |
| rips | 6 | 4,8 | 4573–37622 | 6/6 | 6/6 | 12/12 | 3/3 | 3/3 | 3/3 | — | — | — |
| **all** | 135 |  |  | 135/135 | 135/135 | 270/270 | 115/115 | 115/115 | 115/115 | 42/42 | 42/42 | 42/42 |

### Negative entries

Both engines give the same negative δ values (−1 in every case here):

| family | degree | cases with δ < 0 | negative entries |
|---|---|---|---|
| random (`random_n7_3`: δ([1,4]_2 ⊔ [2,7]_1) = −1) | H0 | 1 | 1 |
| realized-record-brick (N18, N19, the record bricks that stay bricks over GF(2)) | H1 | 2 | 2 |
| realized-universal-brick (all 21; N6, N11 and N16 have two) | H1 | 21 | 24 |

### Field dependence of the record's bricks (same in both engines)

The record's N_k matrices have entries 0 and 1 only, but products along a
row reach 2 and 3. For example, N1's upper-row map from column 2 to column 4
is the 1×1 matrix (2), and N5's upper-row map from column 1 to column 4 is
(3). When such a product vanishes mod p, the module over GF(p) has a
different isomorphism type. The same integer matrices then split into two
interval summands instead of giving a brick:

| prime | record N_k that are bricks | split into two intervals |
|---|---|---|
| 2 | N18, N19 | the other 19, e.g. N1 = `[2,3]_2` ⊕ `[3,4]_2 ⊔ [3,4]_1` |
| 3 | 14 | N5, N6, N7, N16, N17, N18, N19, e.g. N5 = `[1,3]_2 ⊔ [3,4]_1` ⊕ `[2,4]_2 ⊔ [2,4]_1` |
| 5, 7, 11, 32749 | all 21 | none |

commutazzio's decomposition gives exactly these splittings at p = 2 and
p = 3, summand by summand. Our universal N_k are bricks at every prime in
both engines. So the cPD over GF(2), commutazzio's only field for it, shows
the negative coupling of a brick for all 21 universal N_k but for only two
record N_k.

### Labels

commutazzio's I_k against our names. I1–I20 interleave the rows, whereas our
catalogue lists the lower row first. I21–I55 follow our catalogue order.

| commutazzio | ours | commutazzio | ours | commutazzio | ours | commutazzio | ours | commutazzio | ours |
|---|---|---|---|---|---|---|---|---|---|
| I1 | `[1,1]_2` | I12 | `[2,3]_1` | I23 | `[1,1]_2 ⊔ [1,3]_1` | I34 | `[1,3]_2 ⊔ [2,3]_1` | I45 | `[2,3]_2 ⊔ [2,4]_1` |
| I2 | `[1,1]_1` | I13 | `[2,4]_2` | I24 | `[1,1]_2 ⊔ [1,4]_1` | I35 | `[1,3]_2 ⊔ [2,4]_1` | I46 | `[2,4]_2 ⊔ [2,4]_1` |
| I3 | `[1,2]_2` | I14 | `[2,4]_1` | I25 | `[1,2]_2 ⊔ [1,2]_1` | I36 | `[1,4]_2 ⊔ [2,4]_1` | I47 | `[2,3]_2 ⊔ [3,3]_1` |
| I4 | `[1,2]_1` | I15 | `[3,3]_2` | I26 | `[1,2]_2 ⊔ [1,3]_1` | I37 | `[1,3]_2 ⊔ [3,3]_1` | I48 | `[2,3]_2 ⊔ [3,4]_1` |
| I5 | `[1,3]_2` | I16 | `[3,3]_1` | I27 | `[1,2]_2 ⊔ [1,4]_1` | I38 | `[1,3]_2 ⊔ [3,4]_1` | I49 | `[2,4]_2 ⊔ [3,4]_1` |
| I6 | `[1,3]_1` | I17 | `[3,4]_2` | I28 | `[1,3]_2 ⊔ [1,3]_1` | I39 | `[1,4]_2 ⊔ [3,4]_1` | I50 | `[2,4]_2 ⊔ [4,4]_1` |
| I7 | `[1,4]_2` | I18 | `[3,4]_1` | I29 | `[1,3]_2 ⊔ [1,4]_1` | I40 | `[1,4]_2 ⊔ [4,4]_1` | I51 | `[3,3]_2 ⊔ [3,3]_1` |
| I8 | `[1,4]_1` | I19 | `[4,4]_2` | I30 | `[1,4]_2 ⊔ [1,4]_1` | I41 | `[2,2]_2 ⊔ [2,2]_1` | I52 | `[3,3]_2 ⊔ [3,4]_1` |
| I9 | `[2,2]_2` | I20 | `[4,4]_1` | I31 | `[1,2]_2 ⊔ [2,2]_1` | I42 | `[2,2]_2 ⊔ [2,3]_1` | I53 | `[3,4]_2 ⊔ [3,4]_1` |
| I10 | `[2,2]_1` | I21 | `[1,1]_2 ⊔ [1,1]_1` | I32 | `[1,2]_2 ⊔ [2,3]_1` | I43 | `[2,2]_2 ⊔ [2,4]_1` | I54 | `[3,4]_2 ⊔ [4,4]_1` |
| I11 | `[2,3]_2` | I22 | `[1,1]_2 ⊔ [1,2]_1` | I33 | `[1,2]_2 ⊔ [2,4]_1` | I44 | `[2,3]_2 ⊔ [2,3]_1` | I55 | `[4,4]_2 ⊔ [4,4]_1` |

## Differences

None of the invariants differ. Each difference below is in coverage or in
drawing, and each is explained.

1. **Zero-length couplings are missing from `lines`** (27 couplings in 26
   cases, e.g. Example 4.10 X_a, whose H_1 is `[3,3]_2 ⊔ [3,3]_1`). A coupling
   `[c,c]_2 ⊔ [c,c]_1` joins the dots D(c, c) and U(c, c). These coincide in
   commutazzio's inclusive coordinates, and its `lines` table has no row for
   them. Their δ is present in `delt_ss` (and `dec`), and it equals ours.
   Every other coupling with δ ≠ 0 is in `lines` with the same multiplicity,
   negative ones included. Our `topoLab.cpd.v1` records keep these couplings;
   with exclusive deaths their endpoints are (c, c+1) in both rows. The
   README says commutazzio's default plot uses exclusive deaths. Whether its
   plot draws these couplings was not checked.
2. **Fields.** `cPD_computation` works over GF(2) only. Its docstring says:
   "The coefficient field is GF(2). (using FZZ) (Can choose other finite
   field if we use dionysus2)". So δ and δ̃ were compared at GF(2). Our engine
   takes any prime. The decomposition takes `prime`. It agreed at 2, 3, 5, 7,
   11 and 32749. The argument is not checked to be prime. `prime=4` returned
   `{'I51': 1}` for X_a. On a realized brick, the process was killed by the
   OS (SIGKILL) after about 80 s, while the machine's swap reached its 16 GB
   limit.
3. **Field dependence of bricks.** This is a property of the input matrices,
   not of either engine; see the table above. Both engines split the record's
   N_k identically over GF(2) and GF(3).
4. **Ladder lengths.** commutazzio has no CL(3). Both computations raise
   `NotImplementedError: Courses for CL(3) Not implemented yet.`, and its
   decomposition accepts n = 4 only. For n = 2 and n = 5 it raises
   `ValueError: Total decomposition is only available for finite-type
   commutative ladders.`, although CL(n) is of finite type for every n ≤ 4
   [EH]. Its cPD handles n = 2 and n = 4…8 directly.
   - For the four CL(3) cases, the cPD was compared through the extension by
     zero to CL(4), and the decomposition was compared the same way for all
     n < 4.
   - This comparison is exact. Every interval meeting the padded column
     contains a vertex where the module is 0, so its compressed multiplicity
     is 0, and so is that of every larger interval. δ is a signed sum of
     compressed multiplicities over an interval and the joins of its covers.
     So δ is 0 on the intervals meeting the padded column, which
     `compare.py` asserts. For the other intervals, the only terms that
     differ from CL(3) are joins meeting the padded column, which are 0, so
     their δ is unchanged.
   - Our engine computes CL(3) natively for δ and by the same embedding for
     the decomposition.
5. **The source-sink convention.** No disagreement. On interval-decomposable
   inputs δ is the barcode (Thm 3.24), so agreement there says little about
   the assignment. It matters on inputs with non-interval summands, such as
   the ones with negative entries above: the 21 universal bricks, record N18
   and N19 over GF(2), and one H_0 module. Both engines agree on all of them,
   which is consistent with both using ξss (Def 3.12) and the same Möbius
   inversion.
6. **[HNOX] Example 4.1 (CL(3))** cannot be checked with commutazzio, which
   has no CL(3) courses. The rank we question there therefore has no
   independent check: for the A1 + A2 courses the paper states 16 and our
   engine gets 18 (see `docs/LADDER.md`).

## Timing

`bench.py`, `processes.py`. The protocol:

- **Same input and setup.** Both engines read the same case file. Each
  builds its filtration once, outside the timer: SimplexTree inserts plus
  `CLFiltration` for commutazzio (102–341 ms on the large cases), and
  `flattenLadderFiltration` for ours (0.9–4.6 ms).
- **Same field and degree:** H_1, GF(2) unless stated.
- **Bare calls.** commutazzio runs `cPD_computation` or
  `total_decomposition_computation` on a fresh `CLInvariants(clf)` built
  outside the timer (0.03–0.5 ms). Ours runs `intervalApproximation` or
  `decomposeCL4`. Each worker times its own call and converts the result to
  JSON after the timer stops.
- **Warmup and rounds.** One warmup per engine, then 5 rounds. The engine
  that goes first alternates each round, and both workers stay alive.
- **Settle.** The driver waits 0.5 s before every call. After a decomposition
  call, commutazzio's worker keeps about 23 threads busy for roughly 0.2 s,
  and the pause keeps that out of the other engine's timer.
- **Reported:** min and median of the wall time, and the median CPU time of
  the call. For commutazzio the CPU time covers its process and reaped
  children; for ours, the Node process.

Setup: 2026-10-05, Apple M2 Ultra (24 cores), macOS 26.6.2. commutazzio ran
on CPython 3.11.13 and ours on Node v24.4.0. Other jobs were running on the
machine: the load average was 14, 12, 15 at the start and 11, 17, 20 at the
end. The numbers are therefore noisy, but the ratios are far larger than the
noise.

| computation | case | n | \|K\| | field | commutazzio min | median | CPU (median) | ours min | median | CPU (median) | median ratio |
|---|---|---|---|---|---|---|---|---|---|---|---|
| cPD (δ, δ̃) H1 | example_4_10_Xa | 4 | 17 | GF(2) | 5.03 s | 5.14 s | 54.76 s | 0.26 ms | 0.28 ms | 0.48 ms | 18122× |
| cPD (δ, δ̃) H1 | random_n8_0 | 8 | 25 | GF(2) | 4.97 s | 5.27 s | 56.24 s | 1.24 ms | 1.34 ms | 1.48 ms | 3938× |
| cPD (δ, δ̃) H1 | realized_universal_N11 | 4 | 508 | GF(2) | 4.57 s | 4.97 s | 53.74 s | 1.15 ms | 1.17 ms | 1.18 ms | 4246× |
| cPD (δ, δ̃) H1 | rips_circle60_n4 | 4 | 4573 | GF(2) | 5.12 s | 5.17 s | 55.58 s | 16 ms | 16 ms | 17 ms | 315× |
| cPD (δ, δ̃) H1 | rips_circle60_n8 | 8 | 4573 | GF(2) | 5.41 s | 5.70 s | 55.95 s | 53 ms | 54 ms | 54 ms | 105× |
| cPD (δ, δ̃) H1 | dogbone_thinning_n4 | 4 | 17158 | GF(2) | 5.38 s | 5.48 s | 55.73 s | 221 ms | 222 ms | 221 ms | 25× |
| cPD (δ, δ̃) H1 | dogbone_thinning_n8 | 8 | 17158 | GF(2) | 5.70 s | 5.75 s | 58.02 s | 620 ms | 623 ms | 622 ms | 9× |
| cPD (δ, δ̃) H1 | rips_circle120_n8 | 8 | 36270 | GF(2) | 9.16 s | 9.52 s | 62.84 s | 977 ms | 987 ms | 983 ms | 10× |
| cPD (δ, δ̃) H1 | rips_circle200_n8 | 8 | 37622 | GF(2) | 8.73 s | 9.70 s | 63.16 s | 823 ms | 829 ms | 827 ms | 12× |
| CL(4) decomposition H1 | example_4_10_Xa | 4 | 17 | GF(2) | 6.64 ms | 17 ms | 216 ms | 0.61 ms | 0.67 ms | 0.83 ms | 26× |
| CL(4) decomposition H1 | realized_universal_N11 | 4 | 508 | GF(2) | 125 ms | 179 ms | 1.10 s | 6.02 ms | 6.14 ms | 6.15 ms | 29× |
| CL(4) decomposition H1 | realized_universal_N11 | 4 | 508 | GF(32749) | 25.90 s | 26.14 s | 26.40 s | 7.70 ms | 7.89 ms | 8.03 ms | 3312× |
| CL(4) decomposition H1 | rips_circle60_n4 | 4 | 4573 | GF(2) | 4.14 s | 4.15 s | 4.74 s | 111 ms | 113 ms | 112 ms | 37× |
| CL(4) decomposition H1 | dogbone_thinning_n4 | 4 | 17158 | GF(2) | 28.70 s | 28.80 s | 29.35 s | 953 ms | 959 ms | 957 ms | 30× |

How to read the ratios:

- **commutazzio's cPD took 4.6 s or more on every input.**
  `processes.py` watched one call of each kind from outside the process
  (`ps` and libproc every 50 ms; table below).
  - Every `cPD_computation` call starts 16–17 Python processes, up to 10 at
    once. Their command lines show Python multiprocessing "spawn" children,
    plus its resource tracker.
  - Together they use 54–63 s of CPU per call (timing table), and already
    54 s for the 17 simplices of X_a.
  - So the 5.1 s for X_a (17 simplices) is start-up. The large ratios on
    small inputs measure that start-up, not the zigzag computations.
  - On the largest inputs commutazzio needs about 4 s more (9.5 s at 36,270
    simplices, n = 8). Ours takes 1.0 s there.
- **commutazzio's decomposition starts no processes.** It runs inside the
  calling process, on up to 23 threads at once. Its time grows with the
  prime: for realized N11 it takes 0.18 s at GF(2) and 26.1 s at GF(32749),
  while ours takes 6.1 ms and 7.9 ms.
- **Ours is one wasm instance on one thread.** Its CPU time equals its wall
  time.

| engine | computation | case | field | wall | CPU, worker | CPU, new processes | new processes | most alive at once | most threads in one process | most threads running |
|---|---|---|---|---|---|---|---|---|---|---|
| commutazzio | cPD H1 | example_4_10_Xa | GF(2) | 5.33 s | 206 ms | 53.85 s | 17 | 10 | 24 | 169 |
| ours | cPD H1 | example_4_10_Xa | GF(2) | 2.90 ms | 3.60 ms | 0 | 0 | 0 | 11 | 0 |
| commutazzio | cPD H1 | random_n8_0 | GF(2) | 5.05 s | 173 ms | 52.18 s | 16 | 10 | 27 | 127 |
| ours | cPD H1 | random_n8_0 | GF(2) | 2.50 ms | 28 ms | 0 | 0 | 0 | 11 | 0 |
| commutazzio | cPD H1 | dogbone_thinning_n8 | GF(2) | 5.30 s | 868 ms | 48.25 s | 16 | 9 | 27 | 146 |
| ours | cPD H1 | dogbone_thinning_n8 | GF(2) | 631 ms | 662 ms | 0 | 0 | 0 | 11 | 1 |
| commutazzio | decomposition H1 | example_4_10_Xa | GF(2) | 55 ms | 5.03 s | 0 | 0 | 1 | 47 | 23 |
| ours | decomposition H1 | example_4_10_Xa | GF(2) | 7.30 ms | 39 ms | 0 | 0 | 0 | 11 | 0 |
| commutazzio | decomposition H1 | example_4_10_Xa | GF(32749) | 26.05 s | 31.25 s | 0 | 0 | 1 | 47 | 23 |
| ours | decomposition H1 | example_4_10_Xa | GF(32749) | 2.00 ms | 2.80 ms | 0 | 0 | 0 | 11 | 0 |
| commutazzio | decomposition H1 | dogbone_thinning_n4 | GF(2) | 29.81 s | 35.35 s | 0 | 0 | 1 | 47 | 23 |
| ours | decomposition H1 | dogbone_thinning_n4 | GF(2) | 974 ms | 989 ms | 0 | 0 | 0 | 11 | 1 |

Notes on this table:

- These are first calls, without a warmup.
- "CPU, worker" is sampled until 0.2 s after the call returns. The 5.03 s
  for a 55 ms decomposition is mostly that tail: commutazzio's threads stay
  busy just after a decomposition call. The timing table's CPU column, read
  around the call only, gives 216 ms.
- "Most alive at once" is 1 for the decomposition: the multiprocessing
  resource tracker, left over from an earlier cPD call.
- Node runs 11 threads of its own, and the computation uses one.

## Reproduce

```bash
# from the repository root
npm ci && npm run build:ts && npm run build:ladder          # dist/ladder.js + wasm

# commutazzio, fzzpy (FZZ), cpes in their own venv; local only (FZZ: academic
# research use, no redistribution)
W=/path/to/workdir
benchmarks/ladder_commutazzio/install_commutazzio.sh "$W"
PY="$W/commutazzio-venv/bin/python"
export CZ_WORKDIR="$W/work"     # commutazzio writes temporary filtration files here

node benchmarks/ladder_commutazzio/cases.mjs                # data/*.json (deterministic)
(cd benchmarks/ladder_commutazzio/data && shasum -a 256 -c ../results/cases.sha256)

"$PY" benchmarks/ladder_commutazzio/compare.py              # agreement, ~85 min (--quick: a subset)
"$PY" benchmarks/ladder_commutazzio/bench.py                # timings, ~15 min
"$PY" benchmarks/ladder_commutazzio/processes.py            # processes and threads, ~3 min (macOS)
python3 benchmarks/ladder_commutazzio/report.py             # the tables above, from results/
```

Files: `cases.mjs` (inputs), `cz_worker.py` and `ours_worker.mjs` (one line
protocol, each timing its own bare call), `compare.py`, `bench.py`,
`processes.py`, `report.py`, `install_commutazzio.sh`. The `results/`
directory holds `compare.json`, `timing.json`, `processes.json` and
`cases.sha256`.
