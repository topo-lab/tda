# Alpha Complex Visualizer

A local React demo of weighted 3D alpha complexes and persistent homology. The demo uses the loader and binary from the parent repository's `dist/` directory; build those together before running it.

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

The suite covers known tetrahedron simplex counts, preset changes, clear/recovery, negative filtration values, keyboard rotation, multi-touch drag isolation, WASM-load failure/reload recovery, and 320/390/1280px layouts. It runs the real shipped WASM binary; only the failure case deliberately returns an unavailable binary. The multi-pointer regression compares rendered frames using PointerEvents, stubbing only native capture because synthetic events cannot own it. The audit also verified real Chromium touch input and capture separately; physical-device testing remains separate.

The older standalone demos and the builders review page have separate coverage:

```sh
npm run review:serve
npm run review:e2e -- --browser electron
```

The older plots use pinned local Plotly and Chart.js assets, including license notices. Their suite blocks non-local requests to verify independence from CDNs. See `../demos/vendor/README.md` for the refresh command. To verify the production bundle, run `npm run build` and `npm run preview -- --host 127.0.0.1` in this demo, then point `demo:e2e` at the preview URL.
