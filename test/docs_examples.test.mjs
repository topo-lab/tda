/**
 * Every runnable ```js block of the docs site (one that imports the package) runs here as the page runs
 * it: as the module docs-site/src/integrations/live-examples.mjs makes of it, with a console that records
 * what it prints. A block that throws fails. A `console.log(…); // <values>` line is also compared with
 * its comment, as in readme_examples.test.mjs; a console.log without a value comment is only run.
 */
import { describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { fileURLToPath } from 'node:url';
import { allBlocks, moduleOf } from '../docs-site/src/integrations/live-examples.mjs';

const root = fileURLToPath(new URL('../docs-site/', import.meta.url));

function plain(v) {
  if (ArrayBuffer.isView(v)) return Array.from(v);
  if (Array.isArray(v)) return v.map(plain);
  if (v !== null && typeof v === 'object') return Object.fromEntries(Object.entries(v).map(([k, x]) => [k, plain(x)]));
  return v;
}

/** The value comment of each console.log line, or undefined when the line has none. */
function comments(code) {
  return code.split('\n').filter((l) => l.includes('console.log(')).map((line) => {
    const sep = line.indexOf(' // ', line.indexOf('console.log('));
    if (sep === -1) return undefined;
    try {
      return { source: line.slice(sep + 4).trim(), value: new Function(`return [${line.slice(sep + 4)}];`)() };
    } catch {
      return undefined;
    }
  });
}

describe('docs examples, run as the page runs them', () => {
  for (const [id, block] of allBlocks(root)) {
    test(`${block.file} line ${block.line} (${id})`, async () => {
      const source = moduleOf(block.code).replace(/from '(@topolab\/tda(?:\/[a-z]+)?)'/g, (_, s) => `from '${import.meta.resolve(s)}'`);
      const mod = await import(`data:text/javascript;base64,${Buffer.from(source).toString('base64')}`);
      const printed = [];
      await mod.default({ log: (...args) => printed.push(args) });
      const expected = comments(block.code);
      printed.forEach((args, k) => {
        const e = expected[k];
        if (e) assert.deepStrictEqual(plain(args), e.value, `print ${k + 1}: ${JSON.stringify(plain(args))}, the comment says ${e.source}`);
      });
    });
  }
});
