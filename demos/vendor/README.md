# Local chart assets

The standalone demos load these pinned assets locally, so chart rendering does not depend on a CDN or internet connection. The JavaScript files and their licenses are committed for plain static hosting; they are not included in the library's npm package.

After `npm ci`, regenerate them from the exact development dependencies:

```sh
npm run demo:assets
```

`manifest.json` records each version, license and SHA-256 digest. Update the dependency and generator pins together when intentionally upgrading. Plotly and Chart.js are pinned to exact versions instead of requesting an unversioned CDN release.

Plotly 3 and later carry the licence notices of their bundled dependencies inline in `plotly.min.js` (the "Bundled license information" comments), so no separate notice file is kept. The vendored `plotly.min.js` and `plotly.js-dist-min.LICENSE` were checked byte-for-byte against `package/dist/plotly.min.js` and `package/LICENSE` in the official [`plotly.js@4.1.2` npm archive](https://registry.npmjs.org/plotly.js/-/plotly.js-4.1.2.tgz) (integrity `sha512-+0CpavZ4QofYgr1OBigX1Ut+CyMkx74gQWiWRBNoAHwBnyrOjKaLq7UWWa0YFArYF3TMx50HvnUh2RjVatedzg==`).

The browser demo suite blocks all non-local network requests and exercises real computation and plots. Offline here means the locally served pages need no remote assets; a static server and the local WASM files are still required.
