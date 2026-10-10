# Local chart assets

The standalone demos load these pinned assets locally, so chart rendering does not depend on a CDN or internet connection. The JavaScript files and their licenses are committed for plain static hosting; they are not included in the library's npm package.

After `npm ci`, regenerate them from the exact development dependencies:

```sh
npm run demo:assets
```

`manifest.json` records each version, license and SHA-256 digest. Update the dependency and generator pins together when intentionally upgrading. Plotly remains at the version the legacy demos already used; Chart.js is pinned instead of requesting an unversioned CDN release.

`plotly.min.js.LICENSE.txt` is preserved verbatim from `package/dist/plotly.min.js.LICENSE.txt` in the official [`plotly.js@2.27.0` npm archive](https://registry.npmjs.org/plotly.js/-/plotly.js-2.27.0.tgz). The smaller `plotly.js-dist-min` package omits this file even though its bundle references it. The archive's runtime bundle and main `LICENSE` were verified byte-for-byte against the vendored copies. The archive SHA-512 integrity, notice SHA-256, and exact archive member are recorded in `manifest.json`.

The source notice lives at `scripts/vendor-notices/plotly-2.27.0.min.js.LICENSE.txt`. `npm run demo:assets` verifies its pinned hash and matching runtime bundle hash, then copies it to the filename referenced by Plotly. Regeneration needs no network after `npm ci`. To independently restore this source notice, run `npm pack plotly.js@2.27.0 --ignore-scripts` in a temporary directory, verify the resulting archive against the recorded SHA-512 integrity, and extract only `package/dist/plotly.min.js.LICENSE.txt`. Do not substitute notices from another Plotly version.

The browser demo suite blocks all non-local network requests and exercises real computation and plots. Offline here means the locally served pages need no remote assets; a static server and the local WASM files are still required.
