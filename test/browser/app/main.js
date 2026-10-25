import { report } from './report.js';
// The page every target runs: the package imported by name, bundled (or, for
// the "direct" targets, resolved by the browser through an import map), then
// the shared checks. The result is left in window.__tda for the runner.
import * as tda from '@topolab/tda-wasm';
import * as experimental from '@topolab/tda-wasm/experimental';
import * as ladder from '@topolab/tda-wasm/ladder';
import { runChecks } from './checks.mjs';

const wasmEntries = () => [...new Set(performance.getEntriesByType('resource').map((e) => e.name).filter((n) => /\.wasm(\?|#|$)/.test(n) && !n.includes('does-not-exist')))];

const env = {
  name: navigator.userAgent,
  memoryGrowthRefusal: new URL(location.href).searchParams.get('memory4gib') === 'refusal',
  memory4gib: new URL(location.href).searchParams.has('memory4gib'),
  fetchGlue: async () => (await fetch(new URL('pkg/tda_wasm.js', wasmEntries()[0]))).text(),
  // The first .wasm the page fetched is tda.wasm (the checks load it before the ladder engine).
  wasmUrl: () => wasmEntries()[0],
  fetchBytes: async () => (await fetch(wasmEntries()[0])).arrayBuffer(),
  ladderBytes: async () => new Uint8Array(await (await fetch(wasmEntries()[1])).arrayBuffer()),
  missingUrl: new URL('does-not-exist.wasm', location.href).href,
  isMissing: (e) => e instanceof Error && /failed: 404 /.test(e.message),
  requests: true,
  fetched: true
};

window.__tda = { done: false };
runChecks(tda, experimental, ladder, env).then(
  (result) => { report({ done: true, result, wasm: wasmEntries() }); },
  (error) => { report({ done: true, error: `at stage ${env.stage} (wasm entries ${JSON.stringify(wasmEntries())}): ${String(error && error.stack ? error.stack : error)}` }); }
);
