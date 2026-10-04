#!/usr/bin/env bash
# Installs commutazzio, fzzpy (FZZ + phat) and cpes into their own venv, for
# the comparison in this directory only. Nothing here is a dependency of
# tda-wasm. FZZ is "for academic research use only" and "please do not
# redistribute" (see RESULTS.md): keep the venv and the clones local.
#
#   benchmarks/ladder_commutazzio/install_commutazzio.sh <workdir>
#
# Needs: uv with a Python 3.11 (`uv python install 3.11`; commutazzio's README:
# "compatible with Python 3.11"),
# Homebrew libomp and boost, Apple clang (Homebrew clang 17 could not link
# against this machine's macOS SDK). Creates <workdir>/src/{commutazzio,fzzpy,cpes}
# at the revisions compared and <workdir>/commutazzio-venv.
set -euo pipefail
mkdir -p "${1:?usage: install_commutazzio.sh <workdir>}"
W=$(cd "$1" && pwd)
PY311=${PY311:-$(uv python find 3.11)}
V=$W/commutazzio-venv
unset CONDA_PREFIX CONDA_DEFAULT_ENV PYTHONPATH VIRTUAL_ENV

clone() { # url dir rev
  [ -d "$2/.git" ] || git clone --recurse-submodules "$1" "$2"
  git -C "$2" checkout --quiet "$3"
  git -C "$2" submodule update --init --recursive --quiet
}
mkdir -p "$W/src"
clone https://github.com/CommutativeGrid/commutazzio.git "$W/src/commutazzio" 660d33b732babacdeb64452690321a0c0e39267d
clone https://github.com/CommutativeGrids/fzzpy.git "$W/src/fzzpy" be9ee4851d26c3b945ad28a732c340db40fb0697
clone https://github.com/Commutative-Ladders/cpes.git "$W/src/cpes" 25dfec6f3147d6943940397765880d81a3394c2d

[ -d "$V" ] || uv venv --python "$PY311" "$V"
export CC=/usr/bin/clang CXX=/usr/bin/clang++
export SKBUILD_CMAKE_ARGS="-DOpenMP_CXX_FLAGS=-Xpreprocessor -fopenmp -I/opt/homebrew/opt/libomp/include;-DOpenMP_CXX_LIB_NAMES=omp;-DOpenMP_omp_LIBRARY=/opt/homebrew/opt/libomp/lib/libomp.dylib"
export CMAKE_PREFIX_PATH=/opt/homebrew
uv pip install --python "$V/bin/python" "scikit-build-core>=0.3.3" pybind11 setuptools wheel cmake
uv pip install --python "$V/bin/python" --no-build-isolation "$W/src/fzzpy"
uv pip install --python "$V/bin/python" "$W/src/cpes"
# commutazzio's own requirements (its setup.py), with fzzpy and cpes already local
uv pip install --python "$V/bin/python" "numpy~=1.26.4" "plotly~=5.15.0" "pandas~=2.0.3" "fire~=0.5.0" \
  "gudhi~=3.9.0" giotto-tda "pytest>=8.0.1" "networkx~=3.0" "icecream~=2.1.3" "orjson~=3.8.10" \
  "joblib~=1.2.0" "numba>=0.59.0" "tqdm~=4.64.1" "pympler~=1.0.1" "lz4~=4.3.2" "chromatic_tda~=1.0.8"
uv pip install --python "$V/bin/python" --no-build-isolation "dionysus~=2.0.10"
uv pip install --python "$V/bin/python" --no-deps "$W/src/commutazzio"

# README, "Use Precomputed Intervals for Faster Computations" (the script is
# examples/precompute_execution.py at this revision); ladders up to n = 8 here.
(cd "$W/src/commutazzio/examples" &&
  "$V/bin/python" precompute_execution.py --m_threshold=8 &&
  "$V/bin/python" config_setup.py set_precomputed_intv_dir "$PWD/precomputed_results")

"$V/bin/python" -c "import fzzpy, commutazzio, numpy; print('commutazzio venv ok, numpy', numpy.__version__)"
