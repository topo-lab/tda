#!/usr/bin/env bash
set -euo pipefail

# Build GUDHI Persistent Cohomology WebAssembly Module
# This builds persistent homology computation features:
# - Weighted Alpha Complex (src/geom over the vendored Geogram Delaunay PSM)
# - Persistent Cohomology (from GUDHI Persistent_cohomology)
# - Simplex Tree operations
# - Rips Complex (GUDHI) + Ripser persistence path

readonly ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
readonly DIST_DIR="$ROOT_DIR/dist"
readonly SRC_DIR="$ROOT_DIR/src"
readonly SRC_FILE="$SRC_DIR/persistent_cohomology.cpp"
readonly RIPSER_DIR="$ROOT_DIR/third_party/ripser"

# Build configuration
readonly BUILD_MODE="${BUILD_MODE:-release}"
readonly CXX_STANDARD="${CXX_STANDARD:-c++20}"

# Color output
readonly RED='\033[0;31m'
readonly GREEN='\033[0;32m'
readonly YELLOW='\033[1;33m'
readonly NC='\033[0m' # No Color

log_info() {
    echo -e "${GREEN}[INFO]${NC} $*"
}

log_warn() {
    echo -e "${YELLOW}[WARN]${NC} $*"
}

log_error() {
    echo -e "${RED}[ERROR]${NC} $*" >&2
}

# Validate Emscripten environment
if ! command -v em++ &> /dev/null; then
    log_error "Emscripten (em++) not found in PATH"
    log_error "Please activate Emscripten SDK: source /path/to/emsdk_env.sh"
    exit 1
fi

log_info "Using Emscripten: $(em++ --version | head -n1)"

# Validate source file
if [ ! -f "$SRC_FILE" ]; then
    log_error "Source file not found: $SRC_FILE"
    exit 1
fi

mkdir -p "$DIST_DIR"

# Create temporary include directory for build if headers are in /usr/include
TEMP_INCLUDE_DIR="$ROOT_DIR/.build_temp/include"
USE_TEMP_INCLUDE=false

# Provide the GUDHI include path via env var if not in a default location
GUDHI_INCLUDE_DIR_ORIG=${GUDHI_INCLUDE_DIR:-/usr/local/include}
EIGEN_INCLUDE_DIR=${EIGEN_INCLUDE_DIR:-""}

# Check if we need to use temp directory (headers in /usr/include cause conflicts with Emscripten)
if [ -d "/usr/include/gudhi" ] && [ ! -d "/usr/local/include/gudhi" ]; then
  log_warn "GUDHI headers found in /usr/include - will copy to temp directory to avoid Emscripten conflicts"
  USE_TEMP_INCLUDE=true
  mkdir -p "$TEMP_INCLUDE_DIR"
  cp -r /usr/include/gudhi "$TEMP_INCLUDE_DIR/"
  cp -r /usr/include/boost "$TEMP_INCLUDE_DIR/" 2>/dev/null || true
  GUDHI_INCLUDE_DIR="$TEMP_INCLUDE_DIR"
else
  GUDHI_INCLUDE_DIR="$GUDHI_INCLUDE_DIR_ORIG"
fi

# Auto-detect GUDHI include paths
if [ ! -d "$GUDHI_INCLUDE_DIR/gudhi" ]; then
  if [ -d "/usr/local/include/gudhi" ]; then
    GUDHI_INCLUDE_DIR="/usr/local/include"
    log_info "Auto-detected GUDHI at: $GUDHI_INCLUDE_DIR"
  fi
fi

# Auto-detect Eigen3 include paths
if [ -z "$EIGEN_INCLUDE_DIR" ]; then
  if [ -d "/opt/homebrew/include/eigen3" ]; then
    EIGEN_INCLUDE_DIR="/opt/homebrew/include/eigen3"
  elif [ -d "/usr/local/include/eigen3" ]; then
    EIGEN_INCLUDE_DIR="/usr/local/include/eigen3"
  elif [ -d "/usr/include/eigen3" ]; then
    EIGEN_INCLUDE_DIR="/usr/include/eigen3"
  fi
fi

# Validate GUDHI headers
if [ ! -d "$GUDHI_INCLUDE_DIR/gudhi" ]; then
    log_error "GUDHI headers not found at: $GUDHI_INCLUDE_DIR/gudhi"
    log_error "Set GUDHI_INCLUDE_DIR environment variable or install GUDHI"
    exit 1
fi

log_info "Using GUDHI headers: $GUDHI_INCLUDE_DIR"

if [ -n "$EIGEN_INCLUDE_DIR" ]; then
  log_info "Using Eigen3 headers: $EIGEN_INCLUDE_DIR"
fi

# Set optimization level and diagnostics based on build mode.
# Release/size builds: no assertions or stack instrumentation (they sit in
# every hot loop; benchmarked overhead), and SIMD enabled. Raises the
# browser floor to WASM-SIMD support (Chrome 91+, Firefox 89+,
# Safari 16.4+, Node 16.4+).
case "$BUILD_MODE" in
    debug)
        OPT_LEVEL="-O0 -g"
        SIMD_FLAGS=""
        DIAG_LINK_FLAGS="-s ASSERTIONS=1 -s STACK_OVERFLOW_CHECK=2"
        log_info "Building in DEBUG mode"
        ;;
    release)
        OPT_LEVEL="-O3"
        SIMD_FLAGS="-msimd128"
        DIAG_LINK_FLAGS="-s ASSERTIONS=0"
        log_info "Building in RELEASE mode"
        ;;
    size)
        OPT_LEVEL="-Oz"
        SIMD_FLAGS="-msimd128"
        DIAG_LINK_FLAGS="-s ASSERTIONS=0"
        log_info "Building in SIZE-OPTIMIZED mode"
        ;;
    coverage)
        OPT_LEVEL="-O0 -g"
        SIMD_FLAGS=""
        DIAG_LINK_FLAGS="-s ASSERTIONS=1 -s STACK_OVERFLOW_CHECK=2"
        log_info "Building with LLVM source coverage instrumentation"
        ;;
    *)
        log_error "Invalid BUILD_MODE: $BUILD_MODE (use debug, release, size, or coverage)"
        exit 1
        ;;
esac

# Rust core (rust/tda-core through the C ABI crate rust/tda-core-c): built as
# a static library for wasm32-unknown-emscripten and linked into this module,
# so the Rust engines share the module's one linear memory and its malloc
# (a second wasm module would need a second memory; iOS allows few). Always
# the release profile: it sets panic = "abort" (nothing unwinds across the C
# ABI) and fat LTO. SIMD follows the C++ flags. --remap-path-prefix keeps the
# checkout and home paths out of the binary's panic locations.
readonly RUST_DIR="$ROOT_DIR/rust"
readonly RUST_TARGET="wasm32-unknown-emscripten"
[ -f "$HOME/.cargo/env" ] && source "$HOME/.cargo/env"
if ! command -v cargo &> /dev/null; then
    log_error "cargo not found in PATH (the Rust core is linked into the module)"
    exit 1
fi
if command -v rustup &> /dev/null && ! rustup target list --installed | grep -qx "$RUST_TARGET"; then
    log_error "Rust target $RUST_TARGET is not installed: rustup target add $RUST_TARGET"
    exit 1
fi
RUST_FEATURES=""
if [ -n "$SIMD_FLAGS" ]; then RUST_FEATURES="-C target-feature=+simd128"; fi
log_info "Building the Rust core for $RUST_TARGET ($(rustc --version))"
if ! RUSTFLAGS="$RUST_FEATURES --remap-path-prefix=$ROOT_DIR=tda-wasm --remap-path-prefix=$HOME=~" \
    cargo build --manifest-path "$RUST_DIR/Cargo.toml" -p tda-core-c --release \
      --target "$RUST_TARGET" --locked; then
    log_error "Rust core build failed"
    exit 1
fi
readonly RUST_LIB_BUILT="$RUST_DIR/target/$RUST_TARGET/release/libtda_core_c.a"

# The staticlib bundles Rust's compiler_builtins, which carries weak copies of
# libc and libm functions (memcpy, memmove, memset, memcmp, bcmp, strlen,
# floor, sqrt, fma, fmod, ...). wasm-ld reaches this archive before
# emscripten's system libraries, so those copies would serve the whole
# module, the C++ included: compiler_builtins' memcpy in place of
# emscripten's (measured in wasm: 1 MiB copies 27% slower, small copies
# alike) and libm entry points (floor, fmod, sqrt, fma, cbrt, ...) from
# another implementation. The members that define them are
# deleted from the copy that is linked, so Rust and C++ both call
# emscripten's libc and libm, as the C++ did before the Rust core was linked.
# The compiler support routines (__multi3, __udivti3, ...) stay.
readonly RUST_LIB="$RUST_DIR/target/$RUST_TARGET/release/libtda_core_c.linked.a"
LLVM_ROOT="$(em-config LLVM_ROOT)"
cp "$RUST_LIB_BUILT" "$RUST_LIB"
libc_members() {
    "$LLVM_ROOT/llvm-nm" --defined-only --print-file-name "$RUST_LIB" 2>/dev/null |
        awk -v lib="$RUST_LIB:" 'index($0, lib) == 1 {
            rest = substr($0, length(lib) + 1)
            member = substr(rest, 1, index(rest, ": ") - 1)
            n = split(rest, f, " ")
            if (member ~ /^compiler_builtins-/ && f[n - 1] ~ /^[TW]$/ && f[n] !~ /^(_R|_ZN|__|anon[.])/) print member
        }' | sort -u
}
LIBC_MEMBERS="$(libc_members)"
if [ -n "$LIBC_MEMBERS" ]; then
    # shellcheck disable=SC2086 # one member name per word
    "$LLVM_ROOT/llvm-ar" d "$RUST_LIB" $LIBC_MEMBERS
fi
if [ -n "$(libc_members)" ]; then
    log_error "libc/libm definitions remain in $RUST_LIB"
    exit 1
fi
log_info "Rust core: $(echo "$LIBC_MEMBERS" | grep -c . || true) compiler_builtins members with libc/libm symbols left to emscripten"

# Compiler flags. -fwasm-exceptions = native WASM exception handling:
# keeps C++ throw -> JS error semantics (the wrapper depends on them) at a
# fraction of the cost of the JS-emulated DISABLE_EXCEPTION_CATCHING=0 path.
COMPILE_FLAGS=(
    "$SRC_FILE"
    "$ROOT_DIR/third_party/geogram_delaunay/Delaunay_psm.cpp"
    "$RIPSER_DIR/ripser.cpp"
    "$RUST_LIB"
    -DGEO_STATIC_LIBS
    -DRIPSER_AS_LIB
    -std="$CXX_STANDARD"
    $OPT_LEVEL
    $SIMD_FLAGS
    -fwasm-exceptions
    -frounding-math
    -fno-strict-aliasing
    -Wno-error
    -Wall
    -Wextra
    -Wpedantic
)

if [ "$BUILD_MODE" = "coverage" ]; then
    COMPILE_FLAGS+=(-DTDA_WASM_COVERAGE=1 -fprofile-instr-generate -fcoverage-mapping)
fi

# Auto-detect Boost headers (header-only, used by GUDHI)
BOOST_INCLUDE_DIR=${BOOST_INCLUDE_DIR:-""}
if [ -z "$BOOST_INCLUDE_DIR" ]; then
  for cand in /opt/homebrew/include /usr/local/include /usr/include; do
    if [ -d "$cand/boost" ]; then BOOST_INCLUDE_DIR="$cand"; break; fi
  done
fi

# Emscripten sysroot guard. Passing -I/usr/include to em++ puts the host libc
# headers ahead of the Emscripten sysroot, and the build dies in stdint.h on a
# missing bits/libc-header-start.h. That is what broke CI run 32740401696:
# ubuntu's libboost-dev installs to /usr/include/boost, so the Boost
# auto-detection above picked /usr/include. Anything that only exists there is
# staged into the build temp dir instead.
if [ "$GUDHI_INCLUDE_DIR" = "/usr/include" ]; then
  log_warn "GUDHI headers resolved to /usr/include - staging to temp directory"
  mkdir -p "$TEMP_INCLUDE_DIR"
  cp -r /usr/include/gudhi "$TEMP_INCLUDE_DIR/"
  GUDHI_INCLUDE_DIR="$TEMP_INCLUDE_DIR"
fi
if [ "$BOOST_INCLUDE_DIR" = "/usr/include" ]; then
  log_warn "Boost headers resolved to /usr/include - staging to temp directory"
  mkdir -p "$TEMP_INCLUDE_DIR"
  cp -r /usr/include/boost "$TEMP_INCLUDE_DIR/"
  BOOST_INCLUDE_DIR="$TEMP_INCLUDE_DIR"
fi

# Add include paths
COMPILE_FLAGS+=(-I"$GUDHI_INCLUDE_DIR")
COMPILE_FLAGS+=(-I"$RIPSER_DIR")
if [ -n "$BOOST_INCLUDE_DIR" ]; then
  COMPILE_FLAGS+=(-I"$BOOST_INCLUDE_DIR")
fi

# Add Eigen3 include path if detected
if [ -n "$EIGEN_INCLUDE_DIR" ]; then
  COMPILE_FLAGS+=(-I"$EIGEN_INCLUDE_DIR")
fi

# Keep maintainer and CI checkout paths out of the distributed binary. Several
# upstream assertion/error strings use __FILE__, so release builds otherwise
# expose paths such as /Users/name/... or /home/runner/work/... in the .wasm.
COMPILE_FLAGS+=("-ffile-prefix-map=$ROOT_DIR=tda-wasm")
COMPILE_FLAGS+=("-ffile-prefix-map=$GUDHI_INCLUDE_DIR=gudhi/include")
COMPILE_FLAGS+=("-ffile-prefix-map=$RIPSER_DIR=ripser")
if [ -n "$BOOST_INCLUDE_DIR" ]; then
  COMPILE_FLAGS+=("-ffile-prefix-map=$BOOST_INCLUDE_DIR=boost/include")
fi
if [ -n "$EIGEN_INCLUDE_DIR" ]; then
  COMPILE_FLAGS+=("-ffile-prefix-map=$EIGEN_INCLUDE_DIR=eigen/include")
fi

# Emscripten linker flags
LINK_FLAGS=(
    -s WASM=1
    -s MODULARIZE=1
    -s EXPORT_ES6=1
    -s EXPORT_NAME=createGudhiPersistentCohomologyModule
    -s ENVIRONMENT=web,worker,node
    -s ALLOW_MEMORY_GROWTH=1
    # Without these helpers a C++ throw reaches JS as an opaque
    # WebAssembly.Exception with no .message, so every wrapper error read
    # "...computation failed: undefined". The TypeScript wrapper decodes it with
    # getExceptionMessage and frees it with decrementExceptionRefcount.
    -s EXPORT_EXCEPTION_HANDLING_HELPERS=1
    $DIAG_LINK_FLAGS
    -fwasm-exceptions
    -s USE_ES6_IMPORT_META=1
    -s NODEJS_CATCH_EXIT=0
    -s NODEJS_CATCH_REJECTION=0
    --no-entry
    --bind
    -o "$DIST_DIR/persistent_cohomology.mjs"
)

log_info "Compiling GUDHI Persistent Cohomology module with $CXX_STANDARD standard..."
log_info "Features: Alpha Complex (Geogram, CGAL-free), Persistent Homology"

# Build with error handling
if em++ "${COMPILE_FLAGS[@]}" "${LINK_FLAGS[@]}"; then
    log_info "✓ Build successful!"
    log_info "Output files:"
    log_info "  - $DIST_DIR/persistent_cohomology.mjs"
    log_info "  - $DIST_DIR/persistent_cohomology.wasm"

    # Show file sizes
    if command -v ls &> /dev/null; then
        wasm_size=$(ls -lh "$DIST_DIR/persistent_cohomology.wasm" | awk '{print $5}')
        log_info "WASM size: $wasm_size"
    fi

    # Record what was actually built, so benchmark and docs toolchain lines are
    # derived rather than hand-maintained (and cannot go stale).
    cat > "$DIST_DIR/build_info.json" <<JSON
{
  "date": "$(date -u +%Y-%m-%dT%H:%M:%SZ)",
  "build_mode": "$BUILD_MODE",
  "cxx_standard": "$CXX_STANDARD",
  "emscripten": "$(em++ -dumpversion 2>/dev/null | head -n1)",
  "gudhi_version": "${GUDHI_VERSION:-3.11.0}",
  "rust": "$(rustc --version 2>/dev/null | head -n1)",
  "geometry": "src/geom over third_party/geogram_delaunay (no CGAL); Rips, 2D/3D cubical persistence and diagram distances in rust/tda-core; Rips representative cycles via third_party/ripser"
}
JSON
else
    log_error "Build failed!"
    exit 1
fi
