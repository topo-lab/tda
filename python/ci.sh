#!/usr/bin/env bash
# The Python package's gate (a step of scripts/ci-local.sh, after the npm
# package's build): the crate's fmt and clippy, the wheel and the sdist built
# by maturin, each installed into fresh virtual environments for Python 3.10
# and 3.14, a smoke test of each, and the full pytest suite (the oracle
# against the npm package in ../dist, the refusals, the GIL) against the
# installed wheel. The comparisons with GUDHI, ripser and POT are not part of
# it (tests/test_references.py, with TDA_REFERENCE_PYTHON set).
#
#   python/ci.sh <work directory>
#
# Needs uv, a Rust toolchain, node, and the npm package built in ../dist.
set -euo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)
WORK=${1:?usage: python/ci.sh <work directory>}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
OUT=$WORK/dist
rm -rf "$OUT" "$WORK"/venv-*
unset CONDA_PREFIX VIRTUAL_ENV TDA_REFERENCE_PYTHON

MATURIN=maturin@1.16.0
PYTEST=pytest==9.2.0
# The oldest NumPy the package declares, on the oldest Python; a current one
# on the newest.
numpy_for() { case $1 in 3.10) echo numpy==1.23.5 ;; 3.14) echo numpy==2.5.5 ;; esac; }

export TDA_DIST=${TDA_DIST:-$HERE/../dist}
# The tests that read the repository (the npm sources, README.npm.md, the
# root LICENSE and notices, dist/) fail here instead of skipping.
export TDA_REQUIRE_REPOSITORY=1
[ -f "$TDA_DIST/index.js" ] || { echo "python/ci.sh: build the npm package first ($TDA_DIST/index.js)" >&2; exit 2; }

echo "== cargo fmt and clippy"
(cd "$HERE" && cargo fmt -- --check && cargo clippy --release --locked -- -D warnings)

echo "== wheel and sdist ($MATURIN)"
(cd "$HERE" && uvx "$MATURIN" build --release --locked -o "$OUT" && uvx "$MATURIN" sdist -o "$OUT")
WHEEL=$(ls "$OUT"/topolab_tda-*.whl)
SDIST=$(ls "$OUT"/topolab_tda-*.tar.gz)

echo "== the wheel and the sdist ship the package, README.md and the licence files only"
python3 - "$WHEEL" "$SDIST" <<'EOF'
import sys, tarfile, zipfile
wheel = sorted(n for n in zipfile.ZipFile(sys.argv[1]).namelist())
inner = [n for n in wheel if not n.startswith("topolab_tda-0.1.1.dist-info/")]
allowed = {"__init__.py", "_args.py", "_check.py", "_complex.py", "_diagram.py", "_flat.py", "_persistence.py",
           "_rivet.py", "_two_parameter.py", "_types.py", "_vineyard.py", "experimental.py", "ladder.py", "py.typed",
           "_native.pyi"}
for n in inner:
    base = n.split("/", 1)[1]
    assert n.startswith("topolab_tda/") and (base in allowed or base.startswith("_native.")), n
meta = [n.split("/", 1)[1] for n in wheel if n.startswith("topolab_tda-0.1.1.dist-info/")]
assert {"licenses/LICENSE", "licenses/THIRD_PARTY_LICENSES.md"} <= set(meta), meta
names = tarfile.open(sys.argv[2]).getnames()
for n in names:
    assert "/tests/" not in n and "/examples/" not in n and "/benchmarks/" not in n and "fixtures" not in n, n
print(f"wheel: {len(wheel)} files; sdist: {len(names)} files")
EOF

smoke() {
  "$1" - <<'EOF'
import topolab_tda as tda, topolab_tda.ladder, topolab_tda.experimental, numpy
assert "site-packages" in tda.__file__, tda.__file__
d = tda.rips_persistence([[0, 0], [1, 0], [1, 1], [0, 1]], max_dim=1)
assert d.pairs[1].tolist() == [[1.0, 1.4142135623730951]], d
print(f"smoke: topolab_tda {tda.version()} on numpy {numpy.__version__}")
EOF
}

for py in 3.10 3.14; do
  echo "== Python $py: the wheel"
  V=$WORK/venv-wheel-$py
  uv venv -q -p "$py" "$V"
  uv pip install -q -p "$V/bin/python" "$(numpy_for "$py")" "$PYTEST" "$WHEEL"
  smoke "$V/bin/python"
  (cd "$WORK" && "$V/bin/pytest" -p no:cacheprovider -q "$HERE/tests")

  echo "== Python $py: the sdist"
  V=$WORK/venv-sdist-$py
  uv venv -q -p "$py" "$V"
  uv pip install -q -p "$V/bin/python" --no-cache "$(numpy_for "$py")" "$SDIST"
  smoke "$V/bin/python"
done
echo "python/ci.sh: all passed"
