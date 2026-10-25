# Contributing

`@topolab/tda-wasm` is maintained by a small team. Issues and pull requests are welcome;
for anything larger than a fix, open an issue first so we can agree on the
approach before you write it. Security issues go through
[SECURITY.md](SECURITY.md), not public issues.

## Build and test

Prerequisites are listed in the README ([Build from Source](README.md#build-from-source)):
Rust 1.98.1 with the `wasm32-unknown-unknown` target, `wasm-bindgen-cli`
0.2.129, binaryen 132 (`wasm-opt`, `wasm-dis`) and Node 22 or 24. No C or C++ compiler
and no Emscripten: main is Rust (plus TypeScript and WGSL), and
`scripts/check_no_cpp.sh` (run by `scripts/ci-local.sh` and CI) fails when
a C or C++ file is tracked.

The C++ that the Rust ports replaced (the oracles in test/native, their
native test suite, the C ABI crate archive/cpp:rust/tda-core-c and the C++ benchmark
harnesses, benchmarks/cross_language included) is on the branch
`archive/cpp`, tag `archive/cpp-2026-10-16`
(`git checkout archive/cpp-2026-10-16`, or
`git show archive/cpp:test/native/<file>`). Main keeps the outputs
recorded from it as fixtures (`rust/tda-core/tests/fixtures/**`,
`test/fixtures/**`); a change that alters one of them is a behaviour
change (see below), not a fixture update.

```bash
npm ci
npm run build          # TypeScript wrapper, WebAssembly module, ladder engine
npm run typecheck
npm test               # Node tests; the WASM-backed ones need the build above
npm run test:consumer  # the packed package used from typed TypeScript (below)
npm run test:browser   # the packed package in Chrome, Edge, WebKit and Firefox, direct and bundled (below)
npm run test:rust      # Rust core: rustfmt, clippy -D warnings, tests
npm run test:ladder:rust
npm run docs           # TypeDoc reference; warnings are errors
```

`npm run test:consumer` packs the package with `npm pack`, installs the
tarball offline into a fresh `"type": "module"` project, and type-checks the
files of `test/consumer/src/` against it with the repository's TypeScript
under two strict configurations with `skipLibCheck` off (NodeNext; ESNext
with Bundler resolution and the DOM lib), both with
`exactOptionalPropertyTypes` and `noUncheckedIndexedAccess`. Their
`@ts-expect-error` lines must each be rejected. It then emits the files and
runs them in Node, and fails when a value export listed in
`test/exports.test.mjs` is not called in them: a new export needs a typed use
there. It needs `npm run build` first.

`npm run test:browser` packs the package with `npm pack`,
installs the tarball into a temporary directory, records the results of a set of
calls in Node and runs the same calls in headless Chrome, and in Playwright's
WebKit, Firefox and installed Microsoft Edge if available (`npx playwright install webkit firefox`;
WebKit is not Safari), on pages that load the package without a bundler and pages built by
Vite, esbuild and webpack 5. It needs `npm run build` first and Chrome
(`/Applications/Google Chrome.app`, `/usr/bin/google-chrome`, or `CHROME_PATH`).
`--browsers firefox` and `--targets vite,webpack` narrow a run.
Missing Edge, WebKit or Firefox prints `SKIP` in the default run; Chrome is required.
Selecting just one browser makes it required.
`EDGE_PATH` or `--edge-path` overrides Edge's executable.

`npm run test:browser:apple` opens Safari and a temporary iPhone simulator using
Xcode's installed iOS 27.1 runtime. It POSTs each page's encoded result to the
loopback server and applies the same Node comparison and wasm-byte checks.
No safaridriver or remote-automation setting is needed. The simulator is shut
down and deleted after the run. This GUI command is on demand, outside ci-local.
`TDA_BROWSER_TIMEOUT_MS` sets each page's timeout (default 120000).
`TDA_BROWSER_EVIDENCE_DIR` optionally saves a screenshot for each Apple page.
GUI runs do not collect DevTools console/pageerror events; page rejections and
missing POSTs fail, and HTTP request/wasm checks still apply.

`--keep` keeps the temporary directory. Details: `test/browser/run.mjs`.

CI (`.github/workflows/ci.yml`) runs these on Node 22 and 24. Run them
locally before you push; a pull request is merged only with every CI job
green.

`scripts/ci-local.sh` runs every job that CI runs on a pull request, in a
fresh clone of one commit (`scripts/ci-local.sh <commit>`, or
`scripts/ci-local.sh <number>` for a pull request's head), with the tool
versions `ci.yml` pins. Its header lists them.

## Rules for changes

- **Licence.** The package is MIT. Nothing copyleft, academic-only or
  unlicensed may be compiled into the module or copied, translated or
  ported into this repository (SPEC.md NFR-1, NFR-7). Algorithms are written
  from papers; say which in the source header and in
  [docs/REFERENCES.md](docs/REFERENCES.md). New vendored code needs its
  licence in [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md).
- **Oracles.** GUDHI, ripser.py, CubicalRipser, Dionysus, HomCloud and the
  other external tools are development-time oracles: installed outside the
  checkout, they generate or check fixtures and are never linked, vendored or
  shipped. Fresh comparisons run in temporary directories
  ([docs/NUMERICAL_CONTRACTS.md](docs/NUMERICAL_CONTRACTS.md)).
- **Fixtures.** A fixture is committed together with the script that
  generated it, and `npm test` compares against committed fixtures; the two
  live HomCloud tests skip when HomCloud is not installed. The cases that
  compare with CubicalRipser, giotto-tda, HomCloud and a reference F2
  reduction (`test/oracle_*.test.mjs`) use inputs written by
  `scripts/generate_oracle_inputs*.py` from seeds, never inputs copied from
  those projects; their outputs are recorded from the tools run on our inputs. Regenerate a
  fixture only from its generator, never by hand. When a change makes output
  differ from a recorded oracle, the difference is listed in CHANGELOG.md and
  checked against an independent reference (the definition, a brute force, a
  plain reduction) before the fixture is re-recorded (SPEC.md FR-2).
- **Claims.** Every statement in README.md, WASM_HONESTY.md and the JSDoc
  must match the code. A speed claim names its machine, build, date and
  input. The README's API Reference is generated from the JSDoc of the entry
  points `src/index.ts` and `src/ladder.ts` (and of the functions they
  export): edit the JSDoc and run `npm run docs:api`. A new
  exported function also needs its group in `scripts/gen-api-reference.mjs`.
- **No local paths.** Tracked files must not contain a home or temporary
  directory (`test/no_local_paths.test.mjs` checks); scripts take environment
  variables, and benchmark results record paths relative to the checkout.
- **CHANGELOG.** Add an entry under `[Unreleased]` in CHANGELOG.md for every
  user-visible change. `docs/DEVELOPMENT_HISTORY.md` is the record from before
  the first public release; it is cited as evidence and gets no new entries.

By contributing you agree that your contribution is licensed under the
[MIT License](LICENSE).
