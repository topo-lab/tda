#!/usr/bin/env bash
# Installs commutazzio into its own venv for the CL(4) decomposition
# comparison in this directory, WITHOUT fzzpy and therefore without FZZ.
# Nothing here is a dependency of topolab TDA.
#
#   benchmarks/ladder_decomposition/install_commutazzio.sh <workdir>
#
# commutazzio's setup.py lists fzzpy (a wrapper that compiles FZZ, whose
# README says "academic research use only" and "please do not redistribute")
# as a requirement. This script installs commutazzio with --no-deps and then
# every other requirement of its setup.py explicitly; fzzpy is not among
# them. The script fails if, at the end, `import fzzpy` or `import fzz`
# succeeds in the venv, if a fzzpy distribution or compiled module is in it,
# or if an `fzz` executable is on PATH.
#
# Needs: uv with a Python 3.11 (`uv python install 3.11`; commutazzio's README:
# "compatible with Python 3.11"), Homebrew boost (for dionysus 2) and Apple
# clang. Creates <workdir>/src/{commutazzio,cpes} at the revisions compared
# and <workdir>/commutazzio-venv.
set -euo pipefail
mkdir -p "${1:?usage: install_commutazzio.sh <workdir>}"
W=$(cd "$1" && pwd)
PY311=${PY311:-$(uv python find 3.11)}
V=$W/commutazzio-venv
unset CONDA_PREFIX CONDA_DEFAULT_ENV PYTHONPATH VIRTUAL_ENV

clone() { # url dir rev
  [ -d "$2/.git" ] || git clone "$1" "$2"
  git -C "$2" checkout --quiet "$3"
}
mkdir -p "$W/src"
clone https://github.com/CommutativeGrid/commutazzio.git "$W/src/commutazzio" 660d33b732babacdeb64452690321a0c0e39267d
clone https://github.com/Commutative-Ladders/cpes.git "$W/src/cpes" 25dfec6f3147d6943940397765880d81a3394c2d

[ -d "$V" ] || uv venv --python "$PY311" "$V"
export CC=/usr/bin/clang CXX=/usr/bin/clang++
export CMAKE_PREFIX_PATH=/opt/homebrew
uv pip install --python "$V/bin/python" setuptools wheel cmake
uv pip install --python "$V/bin/python" "$W/src/cpes"
# commutazzio's requirements (its setup.py at the revision above), except
# fzzpy, which is deliberately not installed
uv pip install --python "$V/bin/python" "numpy~=1.26.4" "plotly~=5.15.0" "pandas~=2.0.3" "fire~=0.5.0" \
  "gudhi~=3.9.0" giotto-tda "pytest>=8.0.1" "networkx~=3.0" "icecream~=2.1.3" "orjson~=3.8.10" \
  "joblib~=1.2.0" "numba>=0.59.0" "tqdm~=4.64.1" "pympler~=1.0.1" "lz4~=4.3.2" "chromatic_tda~=1.0.8"
uv pip install --python "$V/bin/python" --no-build-isolation "dionysus~=2.0.10"
uv pip install --python "$V/bin/python" --no-deps "$W/src/commutazzio"

# README, "Use Precomputed Intervals for Faster Computations" (the script is
# examples/precompute_execution.py at this revision); ladders up to n = 8.
(cd "$W/src/commutazzio/examples" &&
  "$V/bin/python" precompute_execution.py --m_threshold=8 &&
  "$V/bin/python" config_setup.py set_precomputed_intv_dir "$PWD/precomputed_results")

# --- FZZ guard: every check below must hold, or the install fails ---------
echo "FZZ guard:"
if uv pip show --python "$V/bin/python" fzzpy >/dev/null 2>&1; then
  echo "  FAIL: a fzzpy distribution is installed in the venv" >&2
  exit 1
fi
echo "  uv pip show fzzpy: not installed"
found=$(find "$V" \( -iname '*fzzpy*' -o -iname '_core_fzz*' \) -print)
if [ -n "$found" ]; then
  echo "  FAIL: fzzpy files in the venv:" >&2
  echo "$found" >&2
  exit 1
fi
echo "  files named *fzzpy* or _core_fzz* in the venv: none"
if command -v fzz >/dev/null 2>&1 || [ -e "$V/bin/fzz" ]; then
  echo "  FAIL: an fzz executable is on PATH or in the venv" >&2
  exit 1
fi
echo "  fzz executable on PATH or in the venv: none"
for mod in fzzpy fzz; do
  "$V/bin/python" - "$mod" <<'PY'
import importlib, sys
mod = sys.argv[1]
try:
    importlib.import_module(mod)
except ImportError as e:
    print(f"  import {mod}: fails ({type(e).__name__}: {e})")
else:
    sys.exit(f"  FAIL: 'import {mod}' succeeds in the venv")
PY
done
"$V/bin/python" - <<'PY'
import sys
import numpy
from commutazzio.compute import CLInvariants  # noqa: F401
from commutazzio.filtration import CLFiltration, SimplexTree  # noqa: F401
import commutazzio
bad = [m for m in ("fzzpy", "fzz") if m in sys.modules]
assert not bad, f"loaded after importing commutazzio: {bad}"
print(f"  commutazzio imports without fzzpy or fzz in sys.modules (numpy {numpy.__version__})")
PY
echo "commutazzio venv ok: $V"
