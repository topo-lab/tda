/**
 * The Node entry of the consumer project: runs every typed use against the
 * installed package. Node-only (it reads files), so it is compiled under the
 * NodeNext configuration; the files it imports also compile for browsers.
 */
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { useRoot } from './root.js';
import { useExperimental } from './experimental.js';
import { useLadder } from './ladder.js';
import { useTooLarge } from './too_large.js';
import { expect } from './expect.js';

const manifest = JSON.parse(readFileSync(fileURLToPath(import.meta.resolve('@topolab/tda-wasm/package.json')), 'utf8')) as { version: string };

await useRoot(manifest.version);
useExperimental();
// The ladder engine loads by default, and from the bytes of its exported binary.
await useLadder(manifest.version);
await useLadder(manifest.version, readFileSync(fileURLToPath(import.meta.resolve('@topolab/tda-wasm/ladder.wasm'))));
await useTooLarge(readFileSync(new URL('../limited.wasm', import.meta.url)));

// The removed Mapper entry point fails to resolve at run time too.
let code: unknown;
try {
  // @ts-expect-error Mapper was removed
  await import('@topolab/tda-wasm/mapper');
} catch (e) {
  code = (e as { code?: unknown }).code;
}
expect(code === 'ERR_PACKAGE_PATH_NOT_EXPORTED', `importing @topolab/tda-wasm/mapper fails with ${String(code)}`);

console.log('consumer ok');
