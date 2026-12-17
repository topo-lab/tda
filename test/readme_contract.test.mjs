/**
 * The statements of MANUAL.md that are not examples, checked against the
 * package: what it exports and how it loads, the data conventions (scales,
 * cutoffs, defaults, diagram dimensions, image axis order), the error
 * classes, the coefficient bound, the files, scripts and links it names, and
 * the copy rules (no 0.2 names outside the passages about 0.2, no
 * promotional words, no local paths, no other email domains). The examples
 * themselves run in test/readme_examples.test.mjs.
 *
 * What this catches:
 * - a statement about loading that the code no longer keeps (the default
 *   binary URL, writing to globalThis, the not-loaded message, the exports);
 * - a scale or cutoff in the README's table that a function does not report
 *   or does not check under that name;
 * - a default (maxDim, maxSimplexDim) or a diagram's number of dimensions
 *   that moved;
 * - an error that is not a TypeError, RangeError or Error, or carries a code;
 * - a result that does not survive structuredClone;
 * - the coefficient bound, the npm pack file name, a script, a file, a test
 *   or a link that no longer exists, a src/*.ts file missing from the
 *   project tree (or listed but gone);
 * - the generated API Reference markers moved out of their section.
 */
import { existsSync, readdirSync, readFileSync, statSync } from 'node:fs';
import { gzipSync } from 'node:zlib';
import { test } from 'node:test';
import assert from 'node:assert/strict';

const root = new URL('../', import.meta.url);
const readme = readFileSync(new URL('MANUAL.md', root), 'utf8');
const pkg = JSON.parse(readFileSync(new URL('package.json', root), 'utf8'));

/** The text of a `## ` section (up to the next `## ` heading). */
function section(title) {
  const start = readme.indexOf(`\n## ${title}\n`);
  assert.ok(start !== -1, `MANUAL.md has no "## ${title}" section`);
  const end = readme.indexOf('\n## ', start + 1);
  return readme.slice(start, end === -1 ? undefined : end);
}

/** The text of a `### ` subsection (up to the next `## ` or `### ` heading). */
function subsection(title) {
  const start = readme.indexOf(`\n### ${title}\n`);
  assert.ok(start !== -1, `MANUAL.md has no "### ${title}" subsection`);
  const rest = readme.slice(start + 1);
  const end = rest.search(/\n#{2,3} /);
  return end === -1 ? rest : rest.slice(0, end);
}

/** MANUAL.md without its fenced code blocks. */
const prose = readme.replace(/^```[\s\S]*?^```$/gm, '');

/** Text with its line breaks, blockquote markers and runs of white space as single spaces, for matching sentences. */
const flat = (text) => text.replace(/\n>[ ]?/g, '\n').replace(/\s+/g, ' ');

// Order matters for the first two tests: they run before anything loads the module.

test('a function that needs the module throws the README\'s Error before load()', async () => {
  const tda = await import('@topolab/tda');
  assert.equal(tda.isLoaded(), false);
  assert.ok(flat(readme).includes("Error('@topolab/tda is not loaded: await load() first')"));
  assert.throws(() => tda.ripsPersistence(tda.pointCloud([[0, 0], [1, 0]])), (e) => e.constructor === Error && e.message === '@topolab/tda is not loaded: await load() first');
  // The pure TypeScript functions the README lists need no module; the Betti functions do.
  const D = { pairs: [Float64Array.of(0, Infinity)], scale: 'value', coeff: 2 };
  assert.throws(() => tda.bettiNumbers(D, 1), (e) => e.constructor === Error && e.message === '@topolab/tda is not loaded: await load() first');
  assert.throws(() => tda.bettiCurve(D, [0]), (e) => e.constructor === Error && e.message === '@topolab/tda is not loaded: await load() first');
  assert.deepEqual(tda.materialize(tda.flatten([{ vertices: [0], filtration: 0 }])), [{ vertices: [0], filtration: 0 }]);
  assert.deepEqual(tda.insertOp(0, [], 0), { type: 'insert', cell: 0, boundary: [], dim: 0 });
});

test('load() reads tda.wasm next to the code, writes nothing to globalThis, and is shared', async () => {
  assert.match(readme, /new URL\('\.\/tda\.wasm', import\.meta\.url\)/);
  assert.match(readFileSync(new URL('src/load.ts', root), 'utf8'), /new URL\('\.\/tda\.wasm', import\.meta\.url\)/);
  assert.match(flat(readme), /`load` writes nothing to `globalThis`/);
  const tda = await import('@topolab/tda');
  const before = Object.getOwnPropertyNames(globalThis).sort();
  const first = tda.load();
  assert.equal(tda.load(), first, 'a second load() returns the same promise');
  await first;
  assert.deepEqual(Object.getOwnPropertyNames(globalThis).sort(), before);
  assert.equal(tda.isLoaded(), true);
  assert.equal(tda.version(), pkg.version);
});

test('installation: the npm install line, the exports and the binaries; the tarball route is under Development', () => {
  const install = section('Installation');
  assert.equal(pkg.name, '@topolab/tda');
  assert.ok(install.includes(`\`\`\`bash\nnpm install ${pkg.name}@${pkg.version}\n\`\`\``));
  // The manual names the tarball of a local build with a version placeholder.
  const tarball = `${pkg.name.replace(/^@/, '').replace('/', '-')}-<version>.tgz`;
  assert.ok(section('Development').includes(tarball), `README names another npm pack file than ${tarball}`);
  assert.ok(!install.includes('git clone'), 'building from source is not the install path');
  assert.deepEqual(Object.keys(pkg.exports), ['.', './ladder', './experimental', './tda.wasm', './ladder.wasm', './package.json']);
  for (const specifier of ['@topolab/tda/ladder', '@topolab/tda/experimental']) {
    assert.ok(flat(install).includes(specifier), `${specifier} is not in the README's installation section`);
  }
  for (const [specifier, file] of [['@topolab/tda/tda.wasm', './tda.wasm'], ['@topolab/tda/ladder.wasm', './ladder.wasm']]) {
    assert.ok(install.includes(specifier), `${specifier} is not in the README`);
    assert.ok(existsSync(new URL(pkg.exports[file], root)), `${pkg.exports[file]} is not built`);
  }
  // The tarball is not a source-build route: no build inputs in "files".
  for (const input of ['rust/', 'ladder/', 'third_party/']) assert.ok(!pkg.files.includes(input), input);
  // The README states the approximate module size (checked against the build below).
  assert.match(flat(install), /`dist\/tda\.wasm`, about \d+\.\d MB/);
});

test('every stated module size is the built file, rounded as written', () => {
  // A size is "about N MB", optionally "(about G MB gzipped)", after the module's name.
  const modules = [
    { names: ['`tda.wasm`', '`dist/tda.wasm`'], bytes: readFileSync(new URL('dist/tda.wasm', root)) },
    { names: ['`ladder.wasm`', '`dist/ladder/tda_ladder_bg.wasm`'], bytes: readFileSync(new URL('dist/ladder/tda_ladder_bg.wasm', root)) },
  ];
  // The documentation site's repository checks the sizes its pages state against the published module.
  const pages = ['MANUAL.md', 'README.npm.md'];
  const rounded = (n, written) => (n / 1e6).toFixed((written.split('.')[1] ?? '').length);
  const seen = new Set();
  for (const page of pages) {
    const text = readFileSync(new URL(page, root), 'utf8').replace(/\s+/g, ' ');
    for (const m of text.matchAll(/about (\d+(?:\.\d+)?) MB(?: \(about (\d+(?:\.\d+)?) MB gzipped\))?/g)) {
      const before = text.slice(Math.max(0, m.index - 200), m.index);
      const at = modules.map((mod) => Math.max(...mod.names.map((name) => before.lastIndexOf(name))));
      const i = at[0] >= at[1] ? 0 : 1;
      assert.ok(at[i] >= 0, `${page}: "${m[0]}" follows no module name`);
      const { names, bytes } = modules[i];
      assert.equal(m[1], rounded(bytes.length, m[1]), `${page}: ${names[0]} is ${bytes.length} bytes, not ${m[0]}`);
      if (m[2]) {
        const gz = gzipSync(bytes).length;
        assert.equal(m[2], rounded(gz, m[2]), `${page}: ${names[0]} is ${gz} bytes gzipped, not about ${m[2]} MB`);
      }
      seen.add(`${page} ${i}`);
    }
  }
  for (const page of pages) assert.ok(seen.has(`${page} 0`), `${page} no longer states the size of tda.wasm`);
});

test('npm test runs the distances copy check first; every npm script the README names exists', () => {
  assert.ok(pkg.scripts.test.startsWith('node scripts/sync-ot-diagram.mjs --check && '));
  const named = [...readme.matchAll(/npm run ([a-z:-]+)/g)].map((m) => m[1]);
  assert.ok(named.length > 10);
  for (const name of new Set(named)) assert.ok(name in pkg.scripts, `npm run ${name}: no such script`);
  for (const gone of ['test:types', 'test:wrapper']) assert.ok(!readme.includes(gone), `${gone} is gone`);
});

test('the scales table: each function reports its row\'s scale and checks its row\'s cutoff by that name', async () => {
  const tda = await import('@topolab/tda');
  await tda.load();
  const octagon = [];
  for (let i = 0; i < 8; i++) octagon.push([Math.cos((2 * Math.PI * i) / 8), Math.sin((2 * Math.PI * i) / 8)]);
  const P2 = tda.pointCloud(octagon);
  const P3 = tda.pointCloud([[0, 0, 0], [1, 0.1, 0], [0.2, 1, 0.1], [0.1, 0.2, 1], [0.9, 0.8, 0.7], [0.4, 0.6, 0.3]]);
  const ellipsoid = { neighbors: 3, axes: 2 };
  const wing = { q: 1 / 3, theta: Math.PI / 2, normals: 3 };
  const box = { stepSize: 0.5, weight: 0.5 };
  const calls = {
    ripsComplex: (o) => tda.ripsComplex(P2, { maxEdgeLength: Infinity, maxSimplexDim: 2, ...o }),
    ripsPersistence: (o) => tda.ripsPersistence(P2, o),
    ripsTypeEllipsoidComplex: (o) => tda.ripsTypeEllipsoidComplex(P2, { ...ellipsoid, ...o }),
    ripsTypeEllipsoidPersistence: (o) => tda.ripsTypeEllipsoidPersistence(P2, { ...ellipsoid, ...o }),
    cechComplex: (o) => tda.cechComplex(P2, { maxRadius: Infinity, maxSimplexDim: 2, ...o }),
    cechPersistence: (o) => tda.cechPersistence(P2, { maxRadius: Infinity, ...o }),
    delaunayCechComplex: (o) => tda.delaunayCechComplex(P2, { maxRadius: Infinity, ...o }),
    ellipsoidalCechComplex: (o) => tda.ellipsoidalCechComplex(P2, { ...ellipsoid, ...o }),
    ellipsoidalCechPersistence: (o) => tda.ellipsoidalCechPersistence(P2, { ...ellipsoid, ...o }),
    alphaComplex: (o) => tda.alphaComplex(P3, o),
    alphaPersistence: (o) => tda.alphaPersistence(P3, o),
    chromaticAlphaComplex: (o) => tda.chromaticAlphaComplex(P2, { colors: [0, 1, 2, 0, 1, 2, 0, 1], ...o }),
    coupledAlphaComplex: (o) => tda.coupledAlphaComplex(P2, { colors: [0, 1, 0, 1, 0, 1, 0, 1], maxSimplexDim: 2, ...o }),
    orderKDelaunayMosaic: (o) => tda.orderKDelaunayMosaic(P3, { k: 2, ...o }),
    orderKDelaunayMosaicPersistence: (o) => tda.orderKDelaunayMosaicPersistence(P3, { k: 2, ...o }),
    witnessComplex: (o) => tda.witnessComplex(P2, { numLandmarks: 4, maxAlphaSquare: 1, ...o }),
    wingComplex: (o) => tda.wingComplex(P2, { ...wing, ...o }),
    wingPersistence: (o) => tda.wingPersistence(P2, { ...wing, ...o }),
    boxFiltration: (o) => tda.boxFiltration(P2, { ...box, ...o }),
    boxFiltrationPersistence: (o) => tda.boxFiltrationPersistence(P2, { ...box, ...o }),
    cubicalComplex: () => tda.cubicalComplex({ values: Float64Array.of(0, 1, 2, 3), shape: [2, 2] }),
    cubicalPersistence: () => tda.cubicalPersistence({ values: Float64Array.of(0, 1, 2, 3), shape: [2, 2] }),
    zigzagPersistence: () => tda.zigzagPersistence([tda.insertOp(0, [], 0)])
  };
  const table = subsection('Scales and cutoffs')
    .split('\n')
    .filter((line) => /^\| `'/.test(line))
    .map((line) => line.split('|').slice(1, -1).map((cell) => cell.trim()));
  const scales = readFileSync(new URL('dist/types.d.ts', root), 'utf8').match(/export type Scale =([^;]*);/)[1].match(/'(\w+)'/g).map((s) => s.slice(1, -1));
  assert.deepEqual(table.map((row) => /'(\w+)'/.exec(row[0])[1]), scales, 'one row per Scale, in the order of src/types.ts');
  const listed = new Set();
  for (const [scaleCell, , functionsCell, cutoffCell] of table) {
    const scale = /'(\w+)'/.exec(scaleCell)[1];
    const functions = [...functionsCell.matchAll(/`(\w+)`/g)].map((m) => m[1]);
    const cutoffs = [...cutoffCell.matchAll(/`(\w+)`/g)].map((m) => m[1]);
    for (const name of functions) {
      assert.ok(name in calls, `${name} in the scales table has no call here`);
      listed.add(name);
      assert.equal(calls[name]({}).scale, scale, `${name} reports another scale than '${scale}'`);
      for (const cutoff of cutoffs) {
        assert.throws(() => calls[name]({ [cutoff]: -1 }), (e) => e instanceof RangeError && e.message.startsWith(`${cutoff} `), `${name} does not check ${cutoff}`);
      }
    }
  }
  assert.deepEqual([...listed].sort(), Object.keys(calls).sort(), 'a function with a scale is missing from the table');
  // "a complex built by hand" is on 'value'.
  assert.equal(tda.persistence(tda.flatten([{ vertices: [0], filtration: 0 }])).scale, 'value');
});

test('defaults and the dimensions a diagram lists, as the README states them', async () => {
  const tda = await import('@topolab/tda');
  await tda.load();
  assert.match(flat(subsection('Scales and cutoffs')), /`maxSimplexDim` \(default 3; 2 for the ellipsoid complexes\), the homology of `ripsPersistence` by `maxDim` \(default 1\)/);
  const rows = [];
  for (let i = 0; i < 8; i++) rows.push([Math.cos((2 * Math.PI * i) / 8), Math.sin((2 * Math.PI * i) / 8)]);
  const P = tda.pointCloud(rows);
  const top = (c) => {
    let t = -1;
    for (let i = 0; i + 1 < c.offsets.length; i++) t = Math.max(t, c.offsets[i + 1] - c.offsets[i] - 1);
    return t;
  };
  assert.equal(tda.ripsPersistence(P).pairs.length, 2, 'ripsPersistence: H0 to H1 by default');
  assert.equal(top(tda.ripsComplex(P, { maxEdgeLength: Infinity })), 3, 'ripsComplex: maxSimplexDim 3 by default');
  assert.equal(top(tda.cechComplex(P, { maxRadius: Infinity })), 3, 'cechComplex: maxSimplexDim 3 by default');
  assert.equal(top(tda.ripsTypeEllipsoidComplex(P, { neighbors: 3, axes: 2 })), 2, 'ripsTypeEllipsoidComplex: maxSimplexDim 2 by default');
  assert.equal(top(tda.ellipsoidalCechComplex(P, { neighbors: 3, axes: 2 })), 2, 'ellipsoidalCechComplex: maxSimplexDim 2 by default');
  assert.equal(tda.ripsTypeEllipsoidPersistence(P, { neighbors: 3, axes: 2 }).pairs.length, 3);
  assert.equal(tda.cechPersistence(P, { maxRadius: Infinity }).pairs.length, 4, 'cechPersistence: up to maxSimplexDim (3)');
  const tet = tda.pointCloud([[0, 0, 0], [1, 0, 0], [0.5, Math.sqrt(3) / 2, 0], [0.5, Math.sqrt(3) / 6, Math.sqrt(2 / 3)]]);
  assert.equal(tda.alphaPersistence(tet).pairs.length, 4, 'alphaPersistence: up to 3');
  assert.equal(tda.persistence(tda.ripsComplex(P, { maxEdgeLength: Infinity, maxSimplexDim: 2 })).pairs.length, 3, 'persistence: up to the top dimension');
  assert.equal(tda.cubicalPersistence({ values: new Float64Array(6), shape: [2, 3] }).pairs.length, 3, 'cubicalPersistence: up to the number of axes');
  assert.equal(tda.cubicalPersistence({ values: new Float64Array(8), shape: [2, 2, 2] }).pairs.length, 4);
  // "An empty complex has an empty diagram."
  assert.deepEqual(tda.persistence({ vertices: [], offsets: [0], filtrations: [] }).pairs, []);
  // "Pairs with birth = death are not listed."
  for (const p of tda.ripsPersistence(P).pairs) for (let i = 0; i < p.length; i += 2) assert.ok(p[i] < p[i + 1]);
});

test('errors: TypeError, RangeError or Error, with the messages the README prints; only TOO_LARGE has a code', async () => {
  const tda = await import('@topolab/tda');
  await tda.load();
  const errors = subsection('Errors');
  assert.match(flat(errors), /`TOO_LARGE` is the only error with a `code`/);
  assert.doesNotMatch(flat(errors), /There are no error classes or codes/);
  assert.match(flat(errors), /\*\*`code: 'TOO_LARGE'`\*\*/);
  const P = tda.pointCloud([[0, 0], [1, 0], [0, 1]]);
  const cases = [
    [TypeError, () => tda.ripsPersistence({ coords: [0, 0, 1, 0], d: 2 })],
    [TypeError, () => tda.ripsComplex(P, {})],
    [RangeError, () => tda.ripsPersistence(P, { maxEdgeLength: -1 })],
    [RangeError, () => tda.ripsPersistence(P, { coeff: 4 })],
    [RangeError, () => tda.persistence({ vertices: [0, 1], offsets: [0, 2], filtrations: [0] })],
    [RangeError, () => tda.orderKDelaunayMosaic(tda.pointCloud([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, 0]]), { k: 1 })],
    [RangeError, () => tda.cubicalPersistence({ values: new Float64Array(8), shape: [2, 2, 2] }, { construction: 'V' })]
  ];
  for (const [kind, f] of cases) {
    assert.throws(f, (e) => e.constructor === kind && !('code' in e), `${f}`);
  }
  assert.ok(!('ValidationError' in tda));
});

test('coefficient fields: every prime up to 2147483647, the bound in src/check.ts, and why', async () => {
  const tda = await import('@topolab/tda');
  const { MAX_COEFF } = await import('../dist/check.js');
  await tda.load();
  assert.equal(MAX_COEFF, 2147483647);
  assert.equal(MAX_COEFF, 2 ** 31 - 1);
  const fields = subsection('Coefficient fields');
  assert.match(flat(fields), /any prime from 2 to 2147483647 \(2\^31 − 1\), default 2/);
  assert.ok(flat(fields).includes('`coeff must be a prime from 2 to 2147483647, got …`'));
  assert.match(readFileSync(new URL('rust/tda-core/src/field.rs', root), 'utf8'), /`mul`: `a \* b <= \(p - 1\)\^2 < 2\^62`, computed in a `u64`/);
  const P = tda.pointCloud([[0, 0], [1, 0], [0, 1]]);
  for (const coeff of [2, 3, 46349, 65537, 2147483647]) assert.equal(tda.ripsPersistence(P, { coeff }).coeff, coeff);
  for (const coeff of [1, 4, 46340, 2147483649, 2147483659, 1.5]) {
    assert.throws(() => tda.ripsPersistence(P, { coeff }), { name: 'RangeError', message: `coeff must be a prime from 2 to 2147483647, got ${coeff}` });
  }
});

test('results are plain data: structuredClone gives them back whole', async () => {
  const tda = await import('@topolab/tda');
  await tda.load();
  const rows = [];
  for (let i = 0; i < 8; i++) rows.push([Math.cos((2 * Math.PI * i) / 8), Math.sin((2 * Math.PI * i) / 8)]);
  const P = tda.pointCloud(rows);
  const P3 = tda.pointCloud([[0, 0, 0], [1, 0.1, 0], [0.2, 1, 0.1], [0.1, 0.2, 1], [0.9, 0.8, 0.7], [0.4, 0.6, 0.3]]);
  const results = [
    tda.ripsPersistence(P, { representatives: true }),
    tda.orderKDelaunayMosaicPersistence(P3, { k: 2, complex: true }),
    tda.boxFiltrationPersistence(P, { stepSize: 0.5, weight: 0.5, boxes: true, complex: true }),
    tda.cubicalComplex({ values: Float64Array.of(0, 1, 2, 3), shape: [2, 2] }),
    tda.zigzagPersistence([tda.insertOp(0, [], 0, 0), tda.removeOp(0, 1)]),
    tda.volumeOptimalCycles(tda.alphaComplex(P3), { dim: 2 }),
    tda.persistenceImage([0, 1], { resolution: 2 }),
    tda.ellipsoids(P, { neighbors: 3, axes: 2 }),
    tda.wings(P, { q: 0.5, theta: 1, normals: 3 })
  ];
  for (const r of results) assert.deepStrictEqual(structuredClone(r), r);
});

test('images: NumPy order, the reversed-shape warning, and the V-construction in 2D only', () => {
  const images = subsection('Images and volumes');
  assert.match(flat(images), /`shape: \[height, width\]`/);
  assert.match(flat(images), /\*\*A reversed shape on a non-square image runs and gives a wrong diagram\.\*\*/);
  const cubical = flat(subsection('Cubical complexes (images and volumes)'));
  assert.match(cubical, /\*\*top-dimensional-cell filtration \(T-construction\)\*\*/);
  assert.match(cubical, /\*\*vertex lower-star filtration \(V-filtration\)\*\*/);
  assert.match(cubical, /The V-construction covers 2D images only \(another shape is a `RangeError`\)/);
  assert.match(readFileSync(new URL('src/persistence.ts', root), 'utf8'), /construction 'V' takes a 2-D image/);
});

test('the project tree lists exactly the TypeScript sources of src/', () => {
  const tree = section('Project structure');
  const listed = [...tree.matchAll(/^│   [├└]── ([\w.]+\.ts) /gm)].map((m) => m[1]).sort();
  const actual = readdirSync(new URL('src/', root)).filter((f) => f.endsWith('.ts')).sort();
  assert.deepEqual(listed, actual);
  for (const crate of ['tda-core', 'tda-wasm', 'tda-ladder-wasm', 'musl-math', 'musl-math-oracle']) {
    assert.ok(tree.includes(`── ${crate}/`), crate);
    assert.ok(existsSync(new URL(`rust/${crate}/Cargo.toml`, root)), crate);
  }
  assert.ok(!tree.includes('tda-core-c'), 'the tree lists rust/tda-core-c');
  assert.ok(!/── native\//.test(tree), 'the tree lists test/native');
});

test('every file, test and link the README names exists', () => {
  // Relative links, and anchors of this README.
  const slug = (heading) => heading.toLowerCase().replace(/[^\p{L}\p{N}\s_-]/gu, '').replace(/\s/g, '-');
  const anchors = new Set([...prose.matchAll(/^#{1,5} (.*)$/gm)].map((m) => slug(m[1])));
  for (const [, target] of readme.matchAll(/\]\(([^)\s]+)\)/g)) {
    if (/^(https?|mailto):/.test(target)) continue;
    const [file, anchor] = target.split('#');
    if (file) assert.ok(existsSync(new URL(file, root)), `link to ${file}: no such file`);
    else assert.ok(anchors.has(anchor), `link to #${anchor}: no such heading`);
  }
  // Repository paths in code spans.
  const prefixes = 'docs|test|benchmarks|src|rust|scripts|examples|demos|ladder|dist|third_party';
  for (const [, path] of readme.matchAll(new RegExp(`\`((?:${prefixes})/[^\`\\s*…]*)\``, 'g'))) {
    if (path.startsWith('docs/api')) continue;
    assert.ok(existsSync(new URL(path, root)), `${path}: no such file`);
  }
  // Test files named in the Testing section.
  const named = [...section('Testing').matchAll(/node scripts\/run_test_files\.mjs (\S+)/g)];
  assert.ok(named.length > 0, 'the Testing section names per-file commands');
  for (const [, file] of named) assert.ok(existsSync(new URL(file, root)), file);
  for (const [, name] of section('Testing').matchAll(/npm run ([a-z:-]+)/g)) assert.ok(name in pkg.scripts, name);
});

test('the generated API Reference sits under "## API Reference", markers once each', () => {
  const begin = '<!-- BEGIN GENERATED API REFERENCE -->';
  const end = '<!-- END GENERATED API REFERENCE -->';
  assert.equal(readme.split(begin).length, 2);
  assert.equal(readme.split(end).length, 2);
  const heading = readme.indexOf('\n## API Reference\n');
  const next = readme.indexOf('\n## ', heading + 1);
  assert.ok(heading !== -1 && heading < readme.indexOf(begin) && readme.indexOf(begin) < readme.indexOf(end) && readme.indexOf(end) < next);
  assert.equal(readme.slice(heading, readme.indexOf(begin)).match(/\n## /g).length, 1, 'no other ## heading between the heading and the markers');
});

test('the intro states what the package is and what GUDHI is to it', () => {
  assert.ok(readme.startsWith('# @topolab/tda\n'));
  const intro = flat(readme.slice(0, readme.indexOf('\n## ')));
  // The port is named; nothing says what was not compiled or what is only an oracle (founder, 2026-11-13 and 2026-11-23).
  assert.doesNotMatch(intro, /header is compiled|development-time oracle|not (read|copied|vendored|linked|shipped)/i);
  // The port's notice is where its licence asks for it: the notice file and the source header.
  assert.doesNotMatch(intro, /GUDHI/);
  assert.match(readFileSync(new URL('THIRD_PARTY_LICENSES.md', root), 'utf8'), /rust\/tda-core\/src\/geometry\/sampling\.rs/);
  assert.ok(!/not affiliated|independent of GUDHI|unofficial/i.test(intro));
  assert.ok(!intro.includes('historical name'));
  assert.ok(existsSync(new URL('rust/tda-core/src/geometry/sampling.rs', root)));
});

test('no 0.2 names outside the passages about 0.2', () => {
  const generated = readme.slice(readme.indexOf('<!-- BEGIN GENERATED API REFERENCE -->'), readme.indexOf('<!-- END GENERATED API REFERENCE -->'));
  const old = /\b(GudhiPersistentCohomology|getDefaultInstance|initialize\(|dispose\(|compute[A-Z]\w+|build\w+Handle|ComplexHandle|withSimplices|ValidationError|coeffField|maxSimplexDimension|persistent_cohomology\.(js|mjs|wasm|ts)|persistent_cohomology_types|createInsertOp|createRemoveOp|flatComplexStats|initLadder|ladderVersion)\b|(?<!@topolab\/)\btda-wasm\/(ladder|dist)/;
  assert.ok(!readme.includes('\n## Migrating from 0.2\n'), 'the README has no migration section: 0.2 was never published');
  assert.match(generated, /maxAlphaSquare: number/, 'the witness cutoff follows GUDHI');
  // In 0.6 maxFiltration belongs only to the two Rips-type ellipsoid calls.
  assert.equal((generated.match(/maxFiltration\?: number/g) ?? []).length, 2);
  for (const line of readme.split('\n').filter((s) => /\bmaxFiltration\b/.test(s))) {
    assert.match(line, /ellipsoid|2r|twiceRadius/i, line);
  }
  const outside = readme.replace(generated, '');
  // A paragraph (or table) that names a 0.2 call says it is 0.2's.
  for (const block of outside.split(/\n\s*\n/)) {
    if (old.test(block)) assert.match(block, /0\.2/, `a 0.2 name outside a passage about 0.2:\n${block.slice(0, 300)}`);
  }
  assert.ok(!old.test(generated), 'the generated reference names a 0.2 call');
});

test('copy rules: no promotional words, no "token", no local paths, emails only @topolab.ai', () => {
  const banned = /\b(powerful|blazing|blazingly|seamless|seamlessly|easy|easily|effortless|effortlessly|cutting-edge|state-of-the-art|lightning|best-in-class|world-class|revolutionary|token|tokens)\b/i;
  const hit = banned.exec(readme);
  assert.equal(hit, null, hit && `"${hit[0]}" at ${readme.slice(Math.max(0, hit.index - 60), hit.index + 60)}`);
  assert.ok(!/\/Users\/|\/private\/tmp\/|\/home\/[a-z]/.test(readme), 'a local path');
  for (const [email] of readme.matchAll(/[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}/g)) {
    assert.ok(email.endsWith('@topolab.ai'), email);
  }
});
