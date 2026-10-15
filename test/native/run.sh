#!/usr/bin/env bash
# Native TDD runner for the permissive geometry module (src/geom).
# Each test_*.cpp is a standalone binary (tdd.hpp provides main).
set -uo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE"
mkdir -p build

# LeakSanitizer is on by default under ASan on Linux (and absent on macOS).
# lsan.supp covers Geogram's process-lifetime Logger singleton, which src/geom
# allocates lazily and never terminates; see the file for the reasoning.
# Everything else stays leak-checked.
export LSAN_OPTIONS="suppressions=$HERE/lsan.supp:print_suppressions=0"

CXX="${CXX:-clang++}"
# TDD_SOURCE_DIR lets a test locate side-car fixture data (kfold_fixture.txt)
# without depending on the working directory.
# -ffp-contract=off: the WASM build has no FMA, and a native arm64 build fuses
# a*b+c by default. The k-fold level sweep hands Geogram lifted sites whose last
# bit decides borderline hidden/not-hidden outcomes, so without this flag the
# native suite silently tests different arithmetic from the shipped binary (the
# bundled-sphere k=4 input passed here and failed in WASM for exactly that reason).
CXXFLAGS="-std=c++17 -O1 -g -ffp-contract=off -fsanitize=address,undefined -Wall -Wextra -DGEO_STATIC_LIBS -DTDD_SOURCE_DIR=\"$HERE\""

# Three tests use GUDHI as a development-time oracle (test_tree_persistence,
# test_alpha_persistence, test_cubical_axes: the reducer and the cubical axis
# order against GUDHI's own code) and need GUDHI's and Boost's headers. They
# are the only third-party headers reached from this suite; -isystem keeps
# their warnings out of -Wall -Wextra. If they are not installed those tests
# are skipped loudly rather than failing the run: nothing in src/ or in the
# module needs them.
GUDHI_INC=""
for cand in "${GUDHI_INCLUDE_DIR:-}" /usr/local/include /opt/homebrew/include /usr/include; do
  [ -n "$cand" ] && [ -d "$cand/gudhi" ] && { GUDHI_INC="$cand"; break; }
done
BOOST_INC=""
for cand in "${BOOST_INCLUDE_DIR:-}" /opt/homebrew/include /usr/local/include /usr/include; do
  [ -n "$cand" ] && [ -d "$cand/boost" ] && { BOOST_INC="$cand"; break; }
done

# The Rust core (rust/tda-core-c, a native static library): the geometry
# that the C++ builders still in src/geom call (src/geom/rust_geometry.hpp,
# compared with the C++ it replaced by test_rust_geometry.cpp) and the
# regular triangulation that src/geom/regular_triangulation.hpp calls, both
# through the C ABI, as the module does. Built natively once (release
# profile, as in the module) and linked into every test (a test that calls
# none of it pulls nothing from the archive).
[ -f "$HOME/.cargo/env" ] && . "$HOME/.cargo/env"
echo "building the Rust core (tda-core-c, native, release)"
cargo build --manifest-path ../../rust/Cargo.toml -p tda-core-c --release --locked --quiet || exit 1
RUST_LIB="${CARGO_TARGET_DIR:-$(cd ../../rust && pwd)/target}/release/libtda_core_c.a"
case "$(uname -s)" in
  # What `rustc --print native-static-libs` lists for the archive.
  Linux) RUST_LIBS="$RUST_LIB -lgcc_s -lutil -lrt -lpthread -lm -ldl" ;;
  *) RUST_LIBS="$RUST_LIB" ;;
esac

status=0
for src in test_*.cpp; do
  bin="build/${src%.cpp}"
  extra=""
  if grep -q "gudhi/" "$src"; then
    if [ -z "$GUDHI_INC" ] || [ -z "$BOOST_INC" ]; then
      echo "== $src"
      echo "  SKIPPED — GUDHI and/or Boost headers not found (set GUDHI_INCLUDE_DIR / BOOST_INCLUDE_DIR)"
      continue
    fi
    extra="-isystem $GUDHI_INC -isystem $BOOST_INC"
  fi
  # Tests that reach the vendored Geogram PSM (the 2D triangulation, and the
  # test oracle geogram_oracle.hpp) link it in. -ffp-contract=off as above:
  # the oracle must be the arithmetic the WASM build ran (an arm64 build
  # without it fuses 1,462 multiply-adds into Geogram's filters and heights).
  if grep -q "Delaunay_psm.h\|regular_triangulation\|alpha_complex\|delaunay_cech\|kfold_cover\|geogram_oracle" "$src"; then
    if [ ! -f build/Delaunay_psm.o ] || [ ../../third_party/geogram_delaunay/Delaunay_psm.cpp -nt build/Delaunay_psm.o ] \
      || [ "$0" -nt build/Delaunay_psm.o ]; then
      echo "building Delaunay_psm.o"
      $CXX -std=c++17 -O2 -w -ffp-contract=off -DGEO_STATIC_LIBS \
        -c ../../third_party/geogram_delaunay/Delaunay_psm.cpp -o build/Delaunay_psm.o || exit 1
    fi
    extra="$extra build/Delaunay_psm.o"
  fi
  echo "== $src"
  # shellcheck disable=SC2086 # RUST_LIBS is a list of linker arguments
  if ! $CXX $CXXFLAGS "$src" $extra $RUST_LIBS -o "$bin"; then
    status=1
    continue
  fi
  "$bin" || status=1
done
exit $status
