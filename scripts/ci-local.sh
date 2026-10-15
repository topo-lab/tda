#!/usr/bin/env bash
# Runs the jobs of .github/workflows/ci.yml that run on a pull request (build;
# test on Node 22 and 24; ladder-rust) on this machine, in a fresh clone of one
# commit, so uncommitted files and earlier build output cannot change the
# result. Keep the steps in step with ci.yml.
#
#   scripts/ci-local.sh               # HEAD
#   scripts/ci-local.sh <commit-ish>  # a branch, tag or commit
#   scripts/ci-local.sh <number>      # the head of that pull request, fetched from origin
#
# Tools, at the versions the tested commit's ci.yml pins. A different version
# stops the run; CI_LOCAL_ALLOW_VERSION_MISMATCH=1 continues with a warning.
#   - Rust RUST_TOOLCHAIN through rustup (selected with RUSTUP_TOOLCHAIN), with
#     the wasm32-unknown-unknown and wasm32-unknown-emscripten targets.
#   - Emscripten: emcc on PATH, else $EMSDK/emsdk_env.sh, else ~/emsdk.
#   - wasm-bindgen-cli at the version ci.yml installs.
#   - binaryen BINARYEN_VERSION. When wasm-opt on PATH is another version, the
#     release is downloaded once into ~/.cache/tda-wasm-ci-local and checked
#     against its SHA-256 (arm64 macOS and x86_64 Linux).
#   - Node 24 and 22: CI_LOCAL_NODE24 and CI_LOCAL_NODE22 name their bin
#     directories; otherwise the newest v24.* and v22.* under $NVM_DIR
#     (default ~/.nvm) are used.
#
# Prints one line per step and exits non-zero when a step fails. The logs stay
# in the directory printed at the start; the clone is deleted after a clean
# run unless CI_LOCAL_KEEP=1.
set -uo pipefail

die() { echo "ci-local: $*" >&2; exit 2; }
need() {
  if [ "${CI_LOCAL_ALLOW_VERSION_MISMATCH:-0}" = 1 ]; then echo "ci-local: warning: $*" >&2
  else die "$* (set CI_LOCAL_ALLOW_VERSION_MISMATCH=1 to run anyway)"; fi
}

ROOT=$(git rev-parse --show-toplevel 2>/dev/null) || die "run it inside the repository"
ARG=${1:-HEAD}
if [[ "$ARG" =~ ^[0-9]+$ ]]; then
  git -C "$ROOT" fetch --quiet origin "pull/$ARG/head" || die "cannot fetch pull request $ARG from origin"
  REV=$(git -C "$ROOT" rev-parse FETCH_HEAD)
else
  REV=$(git -C "$ROOT" rev-parse --verify --quiet "$ARG^{commit}") || die "unknown commit: $ARG"
fi

WORK=$(mktemp -d "${TMPDIR:-/tmp}/tda-wasm-ci-local.XXXXXX") || die "mktemp failed"
CLONE=$WORK/repo LOGS=$WORK/logs
mkdir -p "$LOGS"
git clone --quiet --no-checkout "$ROOT" "$CLONE" && git -C "$CLONE" checkout --quiet --detach "$REV" \
  || die "cannot clone $REV"
cd "$CLONE" || die "cannot enter $CLONE"

# Pinned versions, from the tested commit's ci.yml.
CI=.github/workflows/ci.yml
pin() { sed -nE "s/^[[:space:]]*$1:[[:space:]]*\"?([^\"[:space:]]+)\"?.*/\1/p" "$CI" | head -1; }
RUST_VERSION=$(pin RUST_TOOLCHAIN)
BINARYEN_VERSION=$(pin BINARYEN_VERSION)
BINARYEN_LINUX_SHA256=$(pin BINARYEN_SHA256)
EMSCRIPTEN_VERSION=$(sed -nE '/setup-emsdk/,/version:/ s/^[[:space:]]*version:[[:space:]]*([0-9.]+).*/\1/p' "$CI" | head -1)
BINDGEN_VERSION=$(sed -nE 's/.*wasm-bindgen-cli --locked --version ([0-9.]+).*/\1/p' "$CI" | head -1)
for v in RUST_VERSION BINARYEN_VERSION EMSCRIPTEN_VERSION BINDGEN_VERSION; do
  [ -n "${!v}" ] || die "cannot read $v from $CI; update this script"
done

# Rust: the default toolchain if it is the pinned version, else the pinned one.
[ -f "$HOME/.cargo/env" ] && . "$HOME/.cargo/env"
unset CARGO_TARGET_DIR
rustc --version 2>/dev/null | grep -q " $RUST_VERSION " || export RUSTUP_TOOLCHAIN=$RUST_VERSION
rustc --version 2>/dev/null | grep -q " $RUST_VERSION " \
  || need "Rust $RUST_VERSION is not installed (rustup toolchain install $RUST_VERSION --component rustfmt,clippy --target wasm32-unknown-unknown,wasm32-unknown-emscripten)"
for target in wasm32-unknown-unknown wasm32-unknown-emscripten; do
  rustup target list --installed 2>/dev/null | grep -qx "$target" \
    || need "the Rust target $target is missing (rustup target add $target${RUSTUP_TOOLCHAIN:+ --toolchain $RUSTUP_TOOLCHAIN})"
done

# Emscripten.
if ! command -v emcc >/dev/null 2>&1; then
  for dir in "${EMSDK:-}" "$HOME/emsdk"; do
    if [ -n "$dir" ] && [ -f "$dir/emsdk_env.sh" ]; then . "$dir/emsdk_env.sh" >/dev/null 2>&1; break; fi
  done
fi
emcc --version 2>/dev/null | head -1 | grep -q " $EMSCRIPTEN_VERSION " || need "Emscripten $EMSCRIPTEN_VERSION is not the emcc on PATH"

# wasm-bindgen-cli.
wasm-bindgen --version 2>/dev/null | grep -q " $BINDGEN_VERSION\$" \
  || need "wasm-bindgen-cli $BINDGEN_VERSION is not installed (cargo install wasm-bindgen-cli --locked --version $BINDGEN_VERSION)"

# binaryen (wasm-opt) for the ladder engine.
if ! wasm-opt --version 2>/dev/null | grep -qE "version $BINARYEN_VERSION([^0-9]|\$)"; then
  case "$(uname -s)-$(uname -m)" in
    Darwin-arm64) PLATFORM=arm64-macos
      case "$BINARYEN_VERSION" in
        132) SHA256=98aad827847af7ef990ed7098d885725c8e5b5aae75073403635617ae4e259aa ;;
        *) SHA256= ;;
      esac ;;
    Linux-x86_64) PLATFORM=x86_64-linux SHA256=$BINARYEN_LINUX_SHA256 ;;
    *) PLATFORM= SHA256= ;;
  esac
  [ -n "$SHA256" ] || die "put binaryen $BINARYEN_VERSION's wasm-opt on PATH (no pinned download for this platform)"
  CACHE=${XDG_CACHE_HOME:-$HOME/.cache}/tda-wasm-ci-local/binaryen-$BINARYEN_VERSION
  if [ ! -x "$CACHE/bin/wasm-opt" ]; then
    mkdir -p "$CACHE" || die "cannot create $CACHE"
    curl -fsSL -o "$CACHE.tar.gz" \
      "https://github.com/WebAssembly/binaryen/releases/download/version_$BINARYEN_VERSION/binaryen-version_$BINARYEN_VERSION-$PLATFORM.tar.gz" \
      || die "cannot download binaryen $BINARYEN_VERSION"
    echo "$SHA256  $CACHE.tar.gz" | shasum -a 256 -c - >/dev/null || { rm -f "$CACHE.tar.gz"; die "binaryen $BINARYEN_VERSION: SHA-256 mismatch"; }
    tar -xzf "$CACHE.tar.gz" -C "$CACHE" --strip-components 1 && rm -f "$CACHE.tar.gz" || die "cannot unpack binaryen"
  fi
  export PATH="$CACHE/bin:$PATH"
fi

# Node.
node_dir() {
  local var=CI_LOCAL_NODE$1 dir
  dir=${!var:-}
  if [ -z "$dir" ]; then
    dir=$(ls -d "${NVM_DIR:-$HOME/.nvm}"/versions/node/v"$1".*/bin 2>/dev/null | sort -V | tail -1)
  fi
  [ -n "$dir" ] && "$dir/node" --version 2>/dev/null | grep -q "^v$1\." || die "Node $1 not found; set CI_LOCAL_NODE$1 to its bin directory"
  echo "$dir"
}
NODE24=$(node_dir 24) || exit 2
NODE22=$(node_dir 22) || exit 2
export CYPRESS_INSTALL_BINARY=0   # CI never runs Cypress; skip its binary download

fail=0
step() {
  local name=$1 t0 status; shift
  t0=$(date +%s)
  if "$@" < /dev/null > "$LOGS/$name.log" 2>&1; then status=ok; else status=FAILED; fail=1; fi
  echo "$name $status ($(( $(date +%s) - t0 ))s)"
}
on24() { env PATH="$NODE24:$PATH" "$@"; }
on22() { env PATH="$NODE22:$PATH" "$@"; }

echo "commit: $(git log --oneline -1)"
echo "logs:   $LOGS"
echo "rustc $(rustc --version | cut -d' ' -f2), emcc $EMSCRIPTEN_VERSION, $(wasm-bindgen --version), wasm-opt $(wasm-opt --version | sed -E 's/.*version ([0-9]+).*/\1/'), node $("$NODE24/node" --version) and $("$NODE22/node" --version)"

# Job "build" (Node 24).
step rust_fmt bash -c 'cd rust && cargo fmt --all -- --check'
step rust_clippy bash -c 'cd rust && cargo clippy --workspace --all-targets --locked -- -D warnings'
step rust_clippy_wasm bash -c 'cd rust && cargo clippy -p tda-wasm -p musl-math-oracle --target wasm32-unknown-unknown --locked -- -D warnings'
step rust_test bash -c 'cd rust && cargo test --workspace --release --locked'
step musl_math_wasm on24 npm run test:musl-math
step native test/native/run.sh
step npm_ci on24 npm ci --no-audit --no-fund
step build_wasm on24 npm run build:wasm
step build_ladder on24 npm run build:ladder
step build_ts on24 npm run build:ts
step typecheck on24 npm run typecheck
step docs on24 npm run docs
step build_bindgen on24 npm run build:bindgen
# Job "test", on the dist/ the build made.
step test_node24 on24 npm test
step npm_ci_node22 on22 npm ci --no-audit --no-fund
step typecheck_node22 on22 npm run typecheck
step test_node22 on22 npm test
# Job "bindgen-shadow", on the dist-bindgen/ and dist-parity/ the build made.
step bindgen_node24 on24 npm run test:bindgen
step bindgen_node22 on22 npm run test:bindgen
# Job "ladder-rust".
step ladder_rust on24 npm run test:ladder:rust

echo "native: $(grep -h -E '^[0-9]+ test\(s\), [0-9]+ failure' "$LOGS/native.log" | awk '{t += $1; f += $3} END {print t " tests, " f " failures"}')"
for v in 24 22; do
  echo "node $v: $(grep -h -E '^(# |ℹ )(tests|pass|fail|skipped) [0-9]+' "$LOGS/test_node$v.log" | sed -E 's/^(# |ℹ )//' | tr '\n' ' ')"
done
for v in 24 22; do
  echo "bindgen node $v: $(grep -hE '^parity: every|^parity: [0-9]+ problem' "$LOGS/bindgen_node$v.log" | head -1)"
done
for f in dist/*.wasm dist/ladder/*.wasm dist-bindgen/tda.wasm; do [ -f "$f" ] && echo "$f: $(wc -c < "$f" | tr -d ' ') bytes"; done
if [ "$fail" = 0 ] && [ "${CI_LOCAL_KEEP:-0}" != 1 ]; then cd / && rm -rf "$CLONE"; fi
if [ "$fail" = 0 ]; then echo "ci-local: all steps passed"; else echo "ci-local: FAILED; the clone is kept at $CLONE"; fi
exit "$fail"
