/**
 * Runs the checks in Node against the package installed by name (the packed
 * tarball, see run.mjs) and prints the result as JSON on stdout. Run from the
 * consumer directory, where node_modules/@topolab/tda-wasm is the tarball.
 */
import { readFile } from 'node:fs/promises';
import { fileURLToPath, pathToFileURL } from 'node:url';
import * as tda from '@topolab/tda-wasm';
import * as experimental from '@topolab/tda-wasm/experimental';
import * as ladder from '@topolab/tda-wasm/ladder';
import { runChecks } from './checks.mjs';

const wasm = import.meta.resolve('@topolab/tda-wasm/tda.wasm');
const ladderWasm = import.meta.resolve('@topolab/tda-wasm/ladder.wasm');
const env = {
  name: `node ${process.version}`,
  memory4gib: process.env.TDA_TEST_4GIB === '1',
  fetchGlue: () => readFile(new URL('pkg/tda_wasm.js', wasm), 'utf8'),
  wasmUrl: () => wasm,
  fetchBytes: async () => {
    const b = await readFile(fileURLToPath(wasm));
    return b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength);
  },
  ladderBytes: async () => new Uint8Array(await readFile(fileURLToPath(ladderWasm))),
  missingUrl: pathToFileURL('/nonexistent/tda-wasm-missing.wasm').href,
  isMissing: (e) => e?.code === 'ENOENT',
  requests: false,
  fetched: false
};
const result = await runChecks(tda, experimental, ladder, env);
process.stdout.write(JSON.stringify(result));
