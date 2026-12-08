/**
 * Citation form in the README files and the TypeScript doc comments. Text read outside the documentation site
 * (GitHub, npm, editors) carries no citation number, only a link to the entry of the site's References page:
 * ([reference](https://topolab.ai/tda/docs/references/#slug)). The bibliography and the per-page numbers are
 * the site's; its repository checks that every slug linked here is an entry of it.
 */

import { readdirSync, readFileSync } from 'node:fs';
import { relative } from 'node:path';
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { fileURLToPath } from 'node:url';

const root = fileURLToPath(new URL('..', import.meta.url));

const CITE = /\[@([\wÀ-ɏ-]+(?:\s*;\s*@[\wÀ-ɏ-]+)*)(?:,\s*([^\]]+))?\]/g;
const REF_LINK = /\[([^\][()]+)\]\(https:\/\/topolab\.ai\/tda\/docs\/references\/#([^)\s]+)\)/g;

function walk(dir, filter) {
  const out = [];
  for (const entry of readdirSync(dir, { withFileTypes: true })) {
    const full = `${dir}/${entry.name}`;
    if (entry.isDirectory()) out.push(...walk(full, filter));
    else if (filter(entry.name, full)) out.push(full);
  }
  return out.sort();
}

const externalFiles = [
  `${root}/README.md`,
  `${root}/MANUAL.md`,
  `${root}/README.npm.md`,
  ...walk(`${root}/src`, (name) => name.endsWith('.ts')),
];

test('README.md, MANUAL.md, README.npm.md and src/*.ts cite without numbers, by links reading "reference"', () => {
  let checked = 0;
  for (const file of externalFiles) {
    const rel = relative(root, file);
    const text = readFileSync(file, 'utf8');
    for (const match of text.matchAll(REF_LINK)) {
      const [, label, slug] = match;
      assert.match(slug, /^[\wÀ-ɏ-]+$/, `${rel}: a reference slug is one word: ${match[0]}`);
      assert.equal(label, 'reference', `${rel}: a reference link reads "reference", not "${label}": ${match[0]}`);
      checked++;
    }
    assert.doesNotMatch(text, CITE, `${rel}: a [@slug] citation is the site's form; link the entry instead`);
  }
  assert.ok(checked > 0, 'expected reference links in the README files and doc comments');
});
