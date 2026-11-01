# CL(4) decomposition: `@topolab/tda/ladder` and commutazzio

Compares the CL(4) decomposition of `@topolab/tda/ladder` (`decomposeCL4`, wasm in
Node) with commutazzio's (`CLInvariants.total_decomposition_computation`),
the implementation of arXiv:2310.03649 by its authors, on the same 115 ladder
filtrations with n ≤ 4:

- agreement of the decomposition of H_1 over GF(2), GF(3) and GF(5), and on
  the 42 realized bricks also over GF(7), GF(11) and GF(32749)
  (`compare.py`, `results/compare.json`);
- timings of both engines on a subset, in alternated rounds (`bench.py`,
  `results/timing.json`).

Results: [RESULTS.md](RESULTS.md), written by `report.py` from the two results
files. Only the CL(4) decomposition is compared; no other function of
`@topolab/tda/ladder` is checked or timed here.

## FZZ is not installed and never runs

commutazzio's `setup.py` requires fzzpy, a wrapper that compiles FZZ
(github.com/taohou01/fzz; its README restricts it to academic research use
and asks that it not be redistributed). This benchmark does not install
fzzpy, and FZZ never runs:

- `install_commutazzio.sh` installs commutazzio at a pinned revision with
  `--no-deps`, then every other requirement of its `setup.py` explicitly.
  It fails if a fzzpy distribution or compiled module is in the venv, if
  `import fzzpy` or `import fzz` succeeds there, or if an `fzz` executable is
  on `PATH`.
- `cz_worker.py` checks, after every request, that neither `fzzpy` nor `fzz`
  is in `sys.modules`, and exits instead of answering if one is. The drivers
  (`compare.py`, `bench.py`) stop on any response that does not confirm it,
  and record the number of responses checked under `fzz_guard` in each
  results file.

commutazzio imports fzzpy only inside function bodies; its decomposition does
not reach them. Its source was not read, apart from its `setup.py` (for the
requirements) and a keyword search for `fzz` that located those imports.

## Files

| file | what |
|---|---|
| `install_commutazzio.sh` | the venv: commutazzio and cpes at pinned revisions, the other requirements from PyPI, no fzzpy; the FZZ guard |
| `cases.mjs` | writes the inputs to `data/` (deterministic; checksums in `results/cases.sha256`) |
| `cz_worker.py`, `ours_worker.mjs` | the two engines over one line protocol; each times its own bare call |
| `compare.py` | agreement → `results/compare.json` |
| `bench.py` | timings → `results/timing.json` |
| `report.py` | `RESULTS.md` from the two results files (`--check`: fail if it is stale) |

## Run

```bash
# from the repository root
npm ci && npm run build:ts && npm run build:ladder          # dist/ladder.js + wasm

W=/path/to/workdir                                          # outside the repository
benchmarks/ladder_decomposition/install_commutazzio.sh "$W"
PY="$W/commutazzio-venv/bin/python"
export CZ_WORKDIR="$W/work"     # commutazzio writes temporary files here

node benchmarks/ladder_decomposition/cases.mjs
(cd benchmarks/ladder_decomposition/data && shasum -a 256 -c ../results/cases.sha256)
"$PY" benchmarks/ladder_decomposition/compare.py             # --quick: a subset
"$PY" benchmarks/ladder_decomposition/bench.py
python3 benchmarks/ladder_decomposition/report.py
```

Needs: uv with a Python 3.11, Homebrew boost (dionysus 2 builds from source)
and Apple clang; macOS (`bench.py` reads the CPU name with `sysctl`).
The results files contain no paths, and the drivers refuse to write one that
contains an absolute path, the user name or the host name.
