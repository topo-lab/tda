import { readdirSync, readFileSync } from 'node:fs';
import { test } from 'node:test';
import assert from 'node:assert/strict';
import MarkdownIt from 'markdown-it';

const read = path => readFileSync(new URL('../' + path, import.meta.url), 'utf8');
const bibliography = read('docs/REFERENCES.md');
const slugs = [...bibliography.matchAll(/^### (.+)$/gm)].map(([,title]) =>
  title.toLowerCase().replace(/[^\p{L}\p{M}\p{N}\p{Pc} -]/gu, '').replaceAll(' ', '-'));
const md = new MarkdownIt();
const files = ['README.md', 'README.npm.md', 'MANUAL.md', 'python/README.md', 'rust/tda-core/README.md'];
for (const dir of ['docs', 'src', 'dist', 'examples', 'rust/tda-core/src']) {
  for (const path of readdirSync(new URL('../' + dir, import.meta.url), { recursive: true })) {
    if (path === 'REFERENCES.md' || path.startsWith('distances/')) continue; // mirrored OT sources
    if (/\.(?:md|ts|mjs|rs)$/.test(path)) files.push(dir + '/' + path);
  }
}

test('citations_follow_founder_rule: bibliography', () => {
  assert.doesNotMatch(bibliography, /Used for:/i);
  assert.equal(slugs.length, new Set(slugs).size);
  assert.ok(slugs.includes('reani-and-bobrowski-2021'));
});

test('citations_follow_founder_rule: rendered links and generated comments', () => {
  const errors = [];
  const linked = new Set();
  for (const file of files) {
    let text = read(file);
    if (file.endsWith('.rs')) text = text.split('\n').filter(l => /^\s*\/\/[!\/]/.test(l)).map(l => l.replace(/^\s*\/\/[!\/] ?/, '')).join('\n');
    if (/\.(ts|mjs)$/.test(file)) text = [...text.matchAll(/\/\*\*([\s\S]*?)\*\//g)].map(m => m[1].replace(/^\s*\* ?/gm, '')).join('\n\n');
    if (/(?:SoCG|SIAM|ALENEX|JMLR|Discrete Comput\. Geom\.)[^\n]*\b(?:19|20)\d{2}\b|arxiv[:.]|doi(?:\.org\/|:10\.)|\[@[\w-]+\]|\[reference\]\(/i.test(text)) errors.push(file);
    const prose = text.replace(/https?:\/\/[^\s)]+/g, '');
    if (/\b(?:de Silva, Morozov|Bubenik 2015|Joldes, Muller|Higham,|Chen and Kerber|Lesnick and Wright|Escolar–Hiraoka|Friedman, Bentley)/u.test(prose)) errors.push(file + ': inline attribution');
    const refs = [...text.matchAll(/https:\/\/topolab\.ai\/tda\/docs\/references\/#([\wÀ-ɏ-]+)/g)];
    if (!refs.length) continue;
    const html = md.render(text);
    const links = [...html.matchAll(/<a href="https:\/\/topolab\.ai\/tda\/docs\/references\/#([^"]+)">([^<]+)<\/a>/g)];
    if (links.length !== refs.length) errors.push(file + ': unlinked reference');
    for (const [,fragment,label] of links) {
      const slug = decodeURIComponent(fragment);
      if (slugs[Number(label) - 1] !== slug || !/^[1-9]\d*$/.test(label)) errors.push(file + ': ' + slug);
      linked.add(file);
    }
  }
  assert.deepEqual([...new Set(errors)], []);
  for (const file of ['MANUAL.md','docs/COUPLED_ALPHA_2D.md','src/complex.ts','dist/complex.d.ts']) assert.ok(linked.has(file), file);
});
