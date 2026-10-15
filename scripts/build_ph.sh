#!/usr/bin/env bash
set -euo pipefail

# Build the tda-wasm WebAssembly module (dist/tda.{mjs,wasm}; the package
# exports the binary as @topolab/tda-wasm/tda.wasm)
# from three sources, and nothing else:
# - src/persistent_cohomology.cpp and the headers of src/geom (this package:
#   alpha, Čech, Delaunay–Čech, witness, ellipsoid, wing, k-fold);
# - third_party/geogram_delaunay (BSD-3, the 2D regular triangulation and the
#   k-fold cover's exact predicates);
# - rust/ (this package: complexes and their persistence, zigzag, Rips and
#   cubical persistence, representatives, diagram distances, volume-optimal
#   cycles, the box filtration, the 3D regular triangulation), linked as a
#   static library.
# No GUDHI, Boost, Eigen or CGAL header is on the include path, and the build
# stops if the preprocessor reaches any gudhi/ or boost/ header.

readonly ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
readonly DIST_DIR="$ROOT_DIR/dist"
readonly SRC_DIR="$ROOT_DIR/src"
readonly SRC_FILE="$SRC_DIR/persistent_cohomology.cpp"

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
    "$RUST_LIB"
    -DGEO_STATIC_LIBS
    -std="$CXX_STANDARD"
    $OPT_LEVEL
    $SIMD_FLAGS
    -fwasm-exceptions
    -frounding-math
    -fno-strict-aliasing
    # Emit the JS invokers ahead of time: strict CSP can allow WASM without
    # permitting eval()/new Function(). AOT retains the fast binding path.
    -s DYNAMIC_EXECUTION=0
    -s EMBIND_AOT=1
    -Wno-error
    -Wall
    -Wextra
    -Wpedantic
)

# The package version, returned by the module's version(): the wrapper and
# the tests can then tell which binary they loaded.
readonly PACKAGE_VERSION="$(sed -n 's/^  "version": "\([^"]*\)",$/\1/p' "$ROOT_DIR/package.json")"
if [ -z "$PACKAGE_VERSION" ]; then
    log_error "No version in package.json"
    exit 1
fi
COMPILE_FLAGS+=("-DTDA_WASM_VERSION=\"$PACKAGE_VERSION\"")

if [ "$BUILD_MODE" = "coverage" ]; then
    COMPILE_FLAGS+=(-DTDA_WASM_COVERAGE=1 -fprofile-instr-generate -fcoverage-mapping)
fi

# Keep maintainer and CI checkout paths out of the distributed binary.
# Assertion and error strings that use __FILE__ would otherwise expose paths
# such as a home directory or /home/runner/work/... in the .wasm.
COMPILE_FLAGS+=("-ffile-prefix-map=$ROOT_DIR=tda-wasm")

# The module reaches no GUDHI and no Boost header: list every header the
# preprocessor opens for the two C++ translation units (em++ -M, the same
# flags as the build) and stop if one is under a gudhi/ or boost/ directory.
DEPENDENCIES="$(em++ -M -std="$CXX_STANDARD" -DGEO_STATIC_LIBS -DTDA_WASM_VERSION='"0"' "$SRC_FILE" \
    "$ROOT_DIR/third_party/geogram_delaunay/Delaunay_psm.cpp" 2>&1)" || {
    log_error "Dependency listing failed:"
    echo "$DEPENDENCIES" >&2
    exit 1
}
FORBIDDEN="$(echo "$DEPENDENCIES" | tr ' ' '\n' | grep -E '(^|/)(gudhi|boost)/' || true)"
if [ -n "$FORBIDDEN" ]; then
    log_error "The module reaches GUDHI or Boost headers:"
    echo "$FORBIDDEN" >&2
    exit 1
fi
# Every distinct header the two translation units open, by where it lives
# (each counted once, in the first group it matches).
HEADER_GROUPS="$(echo "$DEPENDENCIES" | tr ' ' '\n' | grep -v -E '^\\?$|:$|\.cpp$' | sort -u | awk '
    /\/emscripten\/cache\/sysroot\// { sysroot++; next }
    /\/lib\/clang\/[0-9]+\/include\// { clang++; next }
    /(^|\/)third_party\// { third++; next }
    /(^|\/)src\// { src++; next }
    { other++ }
    END { printf "%d distinct (%d Emscripten sysroot, %d Clang builtin, %d src/, %d third_party/, %d other)", \
          sysroot + clang + third + src + other, sysroot, clang, src, third, other }')"
log_info "Headers reached: $HEADER_GROUPS, none under gudhi/ or boost/"

# Emscripten linker flags
LINK_FLAGS=(
    -s WASM=1
    -s MODULARIZE=1
    -s EXPORT_ES6=1
    -s EXPORT_NAME=createTdaModule
    -s ENVIRONMENT=web,worker,node
    -s ALLOW_MEMORY_GROWTH=1
    # Without these helpers a C++ throw reaches JS as an opaque
    # WebAssembly.Exception with no .message, so every wrapper error read
    # "...computation failed: undefined". The TypeScript wrapper decodes it with
    # getExceptionMessage and frees it with decrementExceptionRefcount.
    -s EXPORT_EXCEPTION_HANDLING_HELPERS=1
    # A C++ exception that unwinds into JavaScript leaves the stack pointer
    # where the throw left it; the wrapper saves it before every call and
    # restores it after a throw (src/load.ts, call), or a few thousand
    # refused calls would exhaust the stack.
    -s EXPORTED_RUNTIME_METHODS=stackSave,stackRestore
    $DIAG_LINK_FLAGS
    -fwasm-exceptions
    -s USE_ES6_IMPORT_META=1
    -s NODEJS_CATCH_EXIT=0
    -s NODEJS_CATCH_REJECTION=0
    --no-entry
    --bind
    -o "$DIST_DIR/tda.mjs"
)

log_info "Compiling the tda-wasm module with $CXX_STANDARD standard..."
log_info "Sources: src/ (C++), third_party/geogram_delaunay, rust/ (static library)"

# Build with error handling
if em++ "${COMPILE_FLAGS[@]}" "${LINK_FLAGS[@]}"; then
    # Debug builds end many lines of the generated module with spaces (480 on
    # 2026-10-10; release builds none). Strip them, so copies of the module
    # committed in other repositories pass whitespace checks.
    perl -pi -e 's/[ \t]+$//' "$DIST_DIR/tda.mjs"
    log_info "✓ Build successful!"
    log_info "Output files:"
    log_info "  - $DIST_DIR/tda.mjs"
    log_info "  - $DIST_DIR/tda.wasm"

    # Show file sizes
    if command -v ls &> /dev/null; then
        wasm_size=$(ls -lh "$DIST_DIR/tda.wasm" | awk '{print $5}')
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
  "rust": "$(rustc --version 2>/dev/null | head -n1)",
  "sources": "src/ (C++, incl. src/geom) + third_party/geogram_delaunay + rust/ (tda-core via tda-core-c); no GUDHI, Boost, Eigen or CGAL header"
}
JSON
else
    log_error "Build failed!"
    exit 1
fi
