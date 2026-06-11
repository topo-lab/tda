# Contributing to gudhi-wasm-alpha

Thanks for your interest in contributing!

## Development setup

The TypeScript wrapper can be developed without rebuilding the WASM binary
(a prebuilt binary is committed in `dist/`):

```bash
npm install
npm run build:ts   # compile the TypeScript wrapper into dist/
npm test           # run the full test suite (Node 18+)
```

All tests must pass. Ground-truth values were generated with Python GUDHI 3.11
(`test/generate_ground_truth.py`).

## Rebuilding the WASM binary

Only needed when changing `src/persistent_cohomology.cpp`:

- Emscripten SDK >= 3.1.6 (`source emsdk_env.sh`)
- GUDHI >= 3.5 headers, CGAL >= 5.0 headers, Eigen3 (auto-detected)

```bash
npm run build:wasm   # runs scripts/build_ph.sh
npm test
```

Please state in your PR which GUDHI/CGAL/Emscripten versions you built with.

## Pull requests

1. Fork, create a feature branch, and keep changes focused.
2. Add or update tests for any behavior change; validate numerical results
   against Python GUDHI where applicable.
3. Run `npm run typecheck`, `npm run build:ts`, and `npm test` before pushing.
4. If you changed `src/*.ts`, commit the rebuilt `dist/` JS/declaration files
   (CI verifies dist is in sync).

## Code style

- TypeScript strict mode; no `any` outside the Emscripten binding boundary.
- Every Emscripten object allocated must be released in a `finally` block —
  see the existing patterns in `src/persistent_cohomology.ts`.
- Public API functions need JSDoc.

## License

By contributing you agree that your contributions are licensed under
GPL-3.0-or-later (see LICENSE).
