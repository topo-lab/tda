/**
 * The Node entry of the consumer project: runs every typed use against the
 * installed package. Node-only (it reads files), so it is compiled under the
 * NodeNext configuration; the files it imports also compile for browsers.
 */
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { useRoot } from './root.js';
import { useExperimental } from './experimental.js';
import { useTwoParameter } from './two_parameter.js';
import { useLadder } from './ladder.js';
import { useTooLarge } from './too_large.js';

const manifest = JSON.parse(readFileSync(fileURLToPath(import.meta.resolve('@topolab/tda/package.json')), 'utf8')) as { version: string };

await useRoot(manifest.version);
useExperimental();
useTwoParameter();
// The ladder engine loads by default, and from the bytes of its exported binary.
await useLadder(manifest.version);
await useLadder(manifest.version, readFileSync(fileURLToPath(import.meta.resolve('@topolab/tda/ladder.wasm'))));
await useTooLarge(readFileSync(new URL('../limited.wasm', import.meta.url)));

console.log('consumer ok');
