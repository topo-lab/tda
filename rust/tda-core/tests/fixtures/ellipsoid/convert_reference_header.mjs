// Converts archive/cpp:test/native/ellipsoid_fixture.hpp (written by
// gen_ellipsoid_fixture.py, in test/native until 2026-10-16 and beside this
// file since, from the paper's reference implementation, Oracle A, and
// t-uda/ellphi 0.1.2, Oracle C) into reference_oracles.txt beside this file,
// so that the data outlives the C++ test that read it
// (archive/cpp:test/native/test_ellipsoid.cpp; on branch archive/cpp since
// 2026-10-16). The number texts are copied verbatim, not reparsed.
//
//   node rust/tda-core/tests/fixtures/ellipsoid/convert_reference_header.mjs
//   <archive/cpp:test/native/ellipsoid_fixture.hpp>
//
// Run once on 2026-10-16 at 9bbbef70; the header is not on main any more, so
// this script is kept for provenance (run it on a checkout of archive/cpp).
import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';

const src = process.argv[2];
if (!src) throw new Error('usage: convert_reference_header.mjs <ellipsoid_fixture.hpp>');
const text = readFileSync(src, 'utf8');
const out = [
  'tda-wasm ellipsoid reference oracles, format 1',
  '# Converted verbatim (number texts unchanged) by convert_reference_header.mjs from',
  '# test/native/ellipsoid_fixture.hpp at 9bbbef70 (2026-10-16), which',
  '# test/native/gen_ellipsoid_fixture.py generated (on branch archive/cpp since then).',
  '# Oracle A: github.com/a-zeg/ellipsoids @ d19c40ce, the paper\'s reference implementation,',
  '#   only RUN out of tree (no licence; nothing of it is in this repository but these numbers);',
  '#   bisection tolerance 1e-3 on the radius, so 2e-3 on the filtration value.',
  '# Oracle C: t-uda/ellphi 0.1.2 (MIT), an independent solver, accurate to rounding.',
  '# Per case: name, dim, k (neighbourhood size), axes (a ratio or pca), points,',
  '# semi_axes (n * dim, Oracle A), sigma (n * dim * dim row-major, Oracle A), then one',
  '# `edge u v filtration_a filtration_c` line per pair (2 * r*). Never edit.',
];
const field = (body, key) => {
  const m = body.match(new RegExp(`c\\.${key} = (.*);`));
  if (!m) throw new Error(`no ${key}`);
  return m[1].trim();
};
const list = (s) => s.replace(/^\{/, '').replace(/\}$/, '').split(',').map((t) => t.trim()).filter(Boolean);
const blocks = text.split('EllipsoidFixtureCase c;').slice(1);
for (const body of blocks) {
  const name = JSON.parse(field(body, 'name'));
  const pca = field(body, 'pca_axes') === 'true';
  out.push(`case ${name}`);
  out.push(`dim ${field(body, 'dim')}`);
  out.push(`k ${field(body, 'neighborhood_size')}`);
  out.push(`axes ${pca ? 'pca' : field(body, 'axes_ratio')}`);
  out.push(`points ${list(field(body, 'points')).join(' ')}`);
  out.push(`semi_axes ${list(field(body, 'semi_axes')).join(' ')}`);
  out.push(`sigma ${list(field(body, 'sigma')).join(' ')}`);
  const edges = field(body, 'edges').replace(/^\{\{/, '').replace(/\}\}$/, '').split('},{');
  for (const e of edges) out.push(`edge ${e.split(',').map((t) => t.trim()).join(' ')}`);
}
const here = dirname(fileURLToPath(import.meta.url));
writeFileSync(join(here, 'reference_oracles.txt'), out.join('\n') + '\n');
console.log(`${blocks.length} cases`);
