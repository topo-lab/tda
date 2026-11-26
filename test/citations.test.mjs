/**
 * Citation invariants across the documentation site, README files, and TypeScript
 * doc comments. The single bibliography is docs-site/src/content/docs/references.md,
 * read through loadBibliography from the site's remark plugin.
 */

import { readdirSync, readFileSync } from 'node:fs';
import { relative } from 'node:path';
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { fileURLToPath } from 'node:url';

import { loadBibliography } from '../docs-site/src/plugins/remark-citations.mjs';

const root = fileURLToPath(new URL('..', import.meta.url));
const docsRoot = fileURLToPath(new URL('../docs-site/src/content/docs', import.meta.url));
const bibliographyPath = `${docsRoot}/references.md`;
const bibliography = loadBibliography(bibliographyPath);

const CITE = /\[@([\wÀ-ɏ-]+(?:\s*;\s*@[\wÀ-ɏ-]+)*)(?:,\s*([^\]]+))?\]/g;
const REF_LINK = /\[([^\]]+)\]\(https:\/\/topolab\.ai\/tda\/docs\/references\/#([^)\s]+)\)/g;

function walk(dir, filter) {
  const out = [];
  for (const entry of readdirSync(dir, { withFileTypes: true })) {
    const full = `${dir}/${entry.name}`;
    if (entry.isDirectory()) out.push(...walk(full, filter));
    else if (filter(entry.name, full)) out.push(full);
  }
  return out.sort();
}

const docsPages = walk(docsRoot, (name) => /\.mdx?$/.test(name));
const nonExcludedDocsPages = docsPages.filter((p) => {
  const rel = relative(docsRoot, p);
  return rel !== 'references.md' && rel !== 'licences.md' && !rel.startsWith('api/');
});

test('every [@slug] citation in docs-site/src/content/docs resolves to references.md', () => {
  assert.ok(bibliography.size > 0, 'references.md bibliography must not be empty');
  let checked = 0;
  for (const file of docsPages) {
    const rel = relative(docsRoot, file);
    if (rel === 'references.md' || rel.startsWith('api/')) continue;
    const text = readFileSync(file, 'utf8');
    for (const match of text.matchAll(CITE)) {
      const slugs = match[1].split(';').map((s) => s.trim().replace(/^@/, ''));
      for (const slug of slugs) {
        assert.ok(bibliography.has(slug), `${rel}: unknown citation slug "${slug}" in ${match[0]}`);
        checked++;
      }
    }
  }
  assert.ok(checked > 0, 'expected at least one [@slug] citation in docs-site/src/content/docs');
});

test('every numbered reference link in README.md, README.npm.md and src/*.ts matches references.md', () => {
  const externalFiles = [
    `${root}/README.md`,
    `${root}/README.npm.md`,
    ...walk(`${root}/src`, (name) => name.endsWith('.ts')),
  ];
  let checked = 0;
  for (const file of externalFiles) {
    const rel = relative(root, file);
    const text = readFileSync(file, 'utf8');
    for (const match of text.matchAll(REF_LINK)) {
      const [, label, slug] = match;
      const entry = bibliography.get(slug);
      assert.ok(entry, `${rel}: unknown reference slug "${slug}" in ${match[0]}`);
      const m = /^(\d+)(?:,\s*.+)?$/.exec(label.trim());
      assert.ok(m, `${rel}: reference link text "${label}" must start with the entry number (${entry.n})`);
      assert.equal(
        Number(m[1]),
        entry.n,
        `${rel}: reference #${slug} is [${entry.n}] on references.md, not [${m[1]}] in ${match[0]}`
      );
      checked++;
    }
  }
  assert.ok(checked > 0, 'expected at least one numbered reference link outside docs-site');
});

test('no docs page outside references.md, licences.md and api/ contains arXiv or /references/#', () => {
  assert.ok(nonExcludedDocsPages.length > 0);
  for (const file of nonExcludedDocsPages) {
    const rel = relative(docsRoot, file);
    const text = readFileSync(file, 'utf8');
    assert.doesNotMatch(text, /arXiv/i, `${rel}: contains "arXiv"`);
    assert.ok(!text.includes('/references/#'), `${rel}: contains a direct link to "/references/#"`);
  }
});
