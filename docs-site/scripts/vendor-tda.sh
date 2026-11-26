#!/bin/sh
# Vendors @topolab/tda as the npm-packed tarball, the same file npm users install.
#
#   scripts/vendor-tda.sh --tarball <path|url> --sha256 <hex> --commit <sha>
#       Vendor a tarball built elsewhere; refuses it unless its sha256 matches.
#   scripts/vendor-tda.sh --commit <sha> [--repo <git url|path>]
#       Clone the repo (default: the checkout this site sits in) at <sha> and
#       run its own `npm ci && npm run build && npm pack`. Needs node/npm, Rust with
#       wasm32-unknown-unknown, wasm-bindgen-cli and binaryen's wasm-opt (no Emscripten).
#
# Writes vendor/tda/:
#   tda.tgz                   the tarball; package.json depends on file:vendor/tda/tda.tgz
#   LICENSE, THIRD_PARTY_LICENSES.md
#                             copies from the tarball, for the app's licence page
#   PROVENANCE.json           package, version, commit, tarball sha256,
#                             dist/build_info.json, and the sha256 of every file in the tarball
# then refreshes package-lock.json and node_modules with `npm install`.
# Refuses anything other than @topolab/tda 0.3.x (the app calls the 0.3 API).
set -eu

usage() { sed -n '4,9p' "$0" >&2; exit 2; }
TARBALL= SHA= COMMIT= REPO=
while [ $# -gt 0 ]; do
  case "$1" in
    --tarball) TARBALL="$2"; shift 2 ;;
    --sha256) SHA="$2"; shift 2 ;;
    --commit) COMMIT="$2"; shift 2 ;;
    --repo) REPO="$2"; shift 2 ;;
    *) usage ;;
  esac
done
[ -n "$COMMIT" ] || usage
if [ -n "$TARBALL" ] && [ -z "$SHA" ]; then usage; fi

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
[ -n "$REPO" ] || REPO="$(git -C "$ROOT/.." rev-parse --show-toplevel)"
DEST="$ROOT/vendor/tda"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/tda-vendor.XXXXXX")"
echo "work dir: $WORK"

if [ -n "$TARBALL" ]; then
  case "$TARBALL" in
    http://* | https://*) SOURCE="$TARBALL"; curl -fsSL "$TARBALL" -o "$WORK/pkg.tgz" ;;
    *) SOURCE="$(basename "$TARBALL")"; cp "$TARBALL" "$WORK/pkg.tgz" ;;
  esac
else
  SOURCE="$REPO"
  git clone -q --no-hardlinks "$REPO" "$WORK/src"
  git -C "$WORK/src" checkout -q "$COMMIT"
  COMMIT="$(git -C "$WORK/src" rev-parse HEAD)"
  (cd "$WORK/src" && npm ci --no-audit --no-fund && npm run build && npm pack --pack-destination "$WORK") > "$WORK/build.log" 2>&1 \
    || { echo "build failed; see $WORK/build.log" >&2; exit 1; }
  mv "$WORK"/topolab-tda-*.tgz "$WORK/pkg.tgz"
fi

ACTUAL="$(shasum -a 256 "$WORK/pkg.tgz" | cut -d' ' -f1)"
if [ -n "$SHA" ] && [ "$ACTUAL" != "$SHA" ]; then
  echo "sha256 mismatch: expected $SHA, got $ACTUAL" >&2
  exit 1
fi

mkdir "$WORK/x"
tar -xzf "$WORK/pkg.tgz" -C "$WORK/x"
PKG="$WORK/x/package"

mkdir "$DEST.next"
cp "$WORK/pkg.tgz" "$DEST.next/tda.tgz"
cp "$PKG/LICENSE" "$PKG/THIRD_PARTY_LICENSES.md" "$DEST.next/"
node - "$PKG" "$SOURCE" "$COMMIT" "$ACTUAL" "$DEST.next/PROVENANCE.json" <<'NODE'
const fs = require('node:fs'), path = require('node:path'), crypto = require('node:crypto');
const [pkgDir, , commit, tarballSha256, out] = process.argv.slice(2);
const pkg = JSON.parse(fs.readFileSync(path.join(pkgDir, 'package.json'), 'utf8'));
if (pkg.name !== '@topolab/tda' || !/^0\.3\./.test(pkg.version)) {
  console.error(`${pkg.name}@${pkg.version} is not @topolab/tda 0.3.x; refusing to vendor it`);
  process.exit(1);
}
const files = {};
const walk = (dir) => fs.readdirSync(dir, { withFileTypes: true }).forEach((e) => {
  const p = path.join(dir, e.name);
  if (e.isDirectory()) walk(p);
  else files[path.relative(pkgDir, p).split(path.sep).join('/')] = crypto.createHash('sha256').update(fs.readFileSync(p)).digest('hex');
});
walk(pkgDir);
const sorted = Object.fromEntries(Object.keys(files).sort().map((k) => [k, files[k]]));
// The build record as the tarball has it, without its description of the
// sources; the vendored copy names its commit, not where it was cloned from.
const { sources: _sources, ...build } = JSON.parse(fs.readFileSync(path.join(pkgDir, 'dist/build_info.json'), 'utf8'));
const provenance = { package: pkg.name, version: pkg.version, commit, tarball: { file: 'tda.tgz', sha256: tarballSha256 }, vendoredAt: new Date().toISOString().replace(/\.\d+Z$/, 'Z'), build, sha256: sorted };
fs.writeFileSync(out, JSON.stringify(provenance, null, 2) + '\n');
NODE

if [ -d "$DEST" ]; then mv "$DEST" "$WORK/previous-vendor"; fi
mv "$DEST.next" "$DEST"
# The tarball keeps its file name, so write its new integrity into the lockfile
# (npm refuses a changed file under the old one and does not record a new one).
(cd "$ROOT" && node -e '
  const fs = require("fs"); const crypto = require("crypto"); const p = "package-lock.json";
  const lock = JSON.parse(fs.readFileSync(p, "utf8"));
  const e = lock.packages && lock.packages["node_modules/@topolab/tda"];
  if (e) e.integrity = "sha512-" + crypto.createHash("sha512").update(fs.readFileSync(e.resolved.replace(/^file:/, ""))).digest("base64");
  fs.writeFileSync(p, JSON.stringify(lock, null, 2) + "\n");
' && rm -rf node_modules/@topolab/tda && npm install --no-audit --no-fund)
echo "vendored @topolab/tda at $COMMIT (tarball sha256 $ACTUAL) into $DEST"
echo "previous vendor copy (if any) and logs are in $WORK"
