import { report } from './report.js';
// A bundle whose wasm file was not put next to it: load() must reject with
// the fetch failure and leave nothing loaded.
import * as tda from '@topolab/tda-wasm';

window.__tda = { done: false };
(async () => {
  let error = null;
  try { await tda.load(); } catch (e) { error = e; }
  const again = (() => { try { tda.version(); return null; } catch (e) { return e; } })();
  report({
    done: true,
    result: {
      rejected: error instanceof Error,
      message: error ? error.message.replace(/ \(.*\)$/, '') : null,
      isLoaded: tda.isLoaded(),
      notLoadedError: again ? again.message : null
    }
  });
})().catch((e) => { report({ done: true, error: String(e && e.stack ? e.stack : e) }); });
