# Alpha Complex Visualizer

A local React demo of weighted 3D alpha complexes and their persistence. It depends on the parent repository as the package `@topolab/tda-wasm` (`"file:.."` in `package.json`), so it runs whatever is in the parent's `dist/`: build that first (`npm run build` in `tda-wasm`).

The app calls `load()` once and then `alphaPersistence(points, { weights, complex: true })` for every point set: one call returns the diagram (one array of `[birth, death, …]` per dimension) and the complex it was computed from. `load()` fetches `tda.wasm` next to the package's code; Vite serves that file in development and emits it as an asset in a build.

## Run locally

From `tda-wasm/alpha-complex-demo`, using Node 24:

```sh
npm install
npm run dev -- --host 127.0.0.1
```

The presets, point controls, display toggles and filtration slider update the canvas. Drag with a mouse or touch, or focus the canvas and use the arrow keys to rotate. The filtration range includes negative weighted values. Statistics report the full complex and interval counts across its filtration, rather than Betti numbers at the selected threshold.

## Browser verification

From the parent `tda-wasm` directory, with the demo running:

```sh
npm run demo:e2e -- --browser electron --config baseUrl=http://127.0.0.1:5173
```

The suite (13 tests) covers known tetrahedron simplex and interval counts, preset changes, clear/recovery, repeated recomputes, negative filtration values, keyboard rotation, multi-touch drag isolation, WASM-load failure/reload recovery, and 320/390/1280px layouts. It runs the real shipped WASM binary; only the failure case deliberately returns an unavailable binary. The multi-pointer regression compares rendered frames using PointerEvents, stubbing only native capture because synthetic events cannot own it. The audit also verified real Chromium touch input and capture separately; physical-device testing remains separate.

The older standalone demos and the builders review page have separate coverage:

```sh
npm run review:serve
npm run review:e2e -- --browser electron
```

The older plots use pinned local Plotly and Chart.js assets, including license notices. Their suite blocks non-local requests to verify independence from CDNs. See `../demos/vendor/README.md` for the refresh command. To verify the production bundle, run `npm run build` and `npm run preview -- --host 127.0.0.1` in this demo, then point `demo:e2e` at the preview URL.
