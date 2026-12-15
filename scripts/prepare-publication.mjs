// Produce an approval artifact, then test its real installed exports. No
// registry/hosting writes, Git tags, releases or visibility changes occur.
import { execFileSync } from 'node:child_process';
import { cpSync, existsSync, mkdirSync, mkdtempSync, readFileSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join, resolve } from 'node:path';
import { createHash } from 'node:crypto';
import { format } from 'node:util';

const args = process.argv.slice(2);
const root = resolve(args[0] ?? '.');
const outIndex = args.indexOf('--out');
const out = resolve(outIndex < 0 ? join(root, 'release') : args[outIndex + 1]);
const run = (cmd, argv, cwd = root) => execFileSync(cmd, argv, { cwd, encoding: 'utf8', maxBuffer: 1 << 24 });
const manifest = JSON.parse(readFileSync(join(root, 'package.json'), 'utf8'));
const tda = manifest.name === '@topolab/tda';
if (!tda && manifest.name !== '@topolab/ot') throw new Error('Expected a topolab engine package.');
if (manifest.private !== true) throw new Error('Keep the source manifest private until publication approval.');
const preview = JSON.parse(run('npm', ['pack', '--dry-run', '--ignore-scripts', '--json']))[0];
const expected = tda ? ['dist/ladder/tda_ladder_bg.wasm', 'dist/tda.wasm'] : ['pkg/ot_wasm_bg.wasm'];
const binaries = preview.files.map((f) => f.path).filter((f) => f.endsWith('.wasm')).sort();
if (JSON.stringify(binaries) !== JSON.stringify(expected)) throw new Error(`Unexpected WASM files (${binaries}); rebuild in a clean checkout.`);
for (const file of ['LICENSE', 'THIRD_PARTY_LICENSES.md', 'README.md']) {
  if (!preview.files.some((f) => f.path === file)) throw new Error(`Package omits ${file}`);
}
// README.npm.md, when the package has one, is the README of the archive: the
// registry page shows it, with every link absolute and one example, which is
// run below from the installed archive. The archive then carries neither the
// repository's README nor CONTRIBUTING.md nor docs/*.md (the documentation
// site holds what they say).
const SHORT_README = 'README.npm.md';
const short = existsSync(join(root, SHORT_README)) ? readFileSync(join(root, SHORT_README), 'utf8') : null;
const dropped = (path) => short !== null && (path === SHORT_README || path === 'CONTRIBUTING.md' || /^docs\/[^/]+\.md$/.test(path));
/** The one ```js block of a README, as the lines between its fences. */
const exampleOf = (text) => {
  const blocks = [...text.matchAll(/^```js\n([\s\S]*?)^```$/gm)].map((m) => m[1]);
  if (blocks.length !== 1) throw new Error(`${SHORT_README} must hold exactly one js example, found ${blocks.length}`);
  return blocks[0];
};
if (short !== null) {
  const relative = [...short.matchAll(/\]\((?!https?:\/\/|#|mailto:)[^)]*\)?/g)].map((m) => m[0]);
  if (relative.length) throw new Error(`${SHORT_README} has relative links, which the registry page cannot resolve: ${relative.join(' ')}`);
}
const stage = mkdtempSync(join(tmpdir(), 'topolab-publication-stage-'));
for (const { path } of preview.files) {
  if (dropped(path)) continue;
  const dest = join(stage, path);
  mkdirSync(dirname(dest), { recursive: true });
  cpSync(join(root, path), dest);
}
if (short !== null) writeFileSync(join(stage, 'README.md'), short);
// Only the approval archive is publishable; the repository remains private.
delete manifest.private;
delete manifest.scripts;
delete manifest.devDependencies;
delete manifest.overrides;
manifest.publishConfig = { access: 'public' };
if (short !== null) manifest.files = manifest.files.filter((entry) => !dropped(entry));
writeFileSync(join(stage, 'package.json'), JSON.stringify(manifest, null, 2) + '\n');
if (short !== null) {
  // Absolute Markdown links resolve on their host. Local paths must resolve in the archive.
  const gone = preview.files.map((f) => f.path).filter(dropped);
  const dangling = [];
  for (const { path } of preview.files) {
    if (dropped(path) || !/\.(md|cff|json|ts|js|map)$/.test(path)) continue;
    const text = readFileSync(join(stage, path), 'utf8').replace(/\]\(https?:\/\/[^\s)]+\)/g, ']()');
    for (const name of gone) if (text.includes(name)) dangling.push(`${path} names ${name}`);
  }
  if (dangling.length) throw new Error(`The archive would point at files it does not carry:\n${dangling.join('\n')}`);
}
mkdirSync(out, { recursive: true });
const packed = JSON.parse(run('npm', ['pack', '--ignore-scripts', '--json', '--pack-destination', out], stage))[0];
const archive = join(out, packed.filename);
if (short !== null) {
  const left = packed.files.map((f) => f.path).filter((path) => dropped(path) || path.startsWith('docs/'));
  if (left.length) throw new Error(`The archive still carries ${left.join(', ')}`);
}
const consumer = mkdtempSync(join(tmpdir(), 'topolab-installed-consumer-'));
writeFileSync(join(consumer, 'package.json'), '{"private":true,"type":"module"}\n');
run('npm', ['install', '--ignore-scripts', '--no-audit', '--no-fund', archive], consumer);
const check = tda
  ? `const d = api.ripsPersistence(api.pointCloud([[0,0],[1,0],[0,1]]), {maxDim:1,maxEdgeLength:2}); if(d.pairs[0].length !== 6) throw new Error('Rips smoke failed'); await import('${manifest.name}/ladder');`
  : `const r=api.emd([0.5,0.5],[0.5,0.5],[0,1,1,0]); if(r.cost!==0 || !api.emdVerify([0.5,0.5],[0.5,0.5],[0,1,1,0],r).ok) throw new Error('EMD smoke failed'); await import('${manifest.name}/experimental');`;
const source = `import {readFile} from 'node:fs/promises'; import * as api from '${manifest.name}'; await api.load(await readFile(new URL(import.meta.resolve('${manifest.name}/${tda ? 'tda' : 'ot'}.wasm')))); if(api.version()!==${JSON.stringify(manifest.version)}) throw new Error('Version mismatch'); ${check} api.unload();`;
writeFileSync(join(consumer, 'worker.mjs'), source);
writeFileSync(join(consumer, 'smoke.mjs'), source + `\nimport {Worker} from 'node:worker_threads'; await new Promise((resolve,reject)=>{const w=new Worker(new URL('./worker.mjs',import.meta.url)); w.on('error',reject);w.on('exit',code=>code===0?resolve():reject(new Error('Worker failed '+code)));});\n`);
run(process.execPath, ['smoke.mjs'], consumer);
// The README the archive installed is the short one, and its example, saved
// and run as the README says, prints the values of its comments.
let readme = null;
if (short !== null) {
  const installed = readFileSync(join(consumer, 'node_modules', manifest.name, 'README.md'), 'utf8');
  if (installed !== short) throw new Error(`The installed README.md is not ${SHORT_README}`);
  const example = exampleOf(installed);
  const expected = example.split('\n').filter((line) => line.includes('console.log(')).map((line) => {
    const at = line.indexOf(' // ');
    if (at < 0) throw new Error(`${SHORT_README}: a console.log without the value it prints: ${line}`);
    return format(...new Function(`return [${line.slice(at + 4)}];`)()) + '\n';
  }).join('');
  writeFileSync(join(consumer, 'quickstart.mjs'), example);
  const printed = run(process.execPath, ['quickstart.mjs'], consumer);
  if (printed !== expected) throw new Error(`The README example printed\n${printed}expected\n${expected}`);
  readme = { source: SHORT_README, exampleSha256: createHash('sha256').update(example).digest('hex'), exampleRan: true };
}
const sha256 = createHash('sha256').update(readFileSync(archive)).digest('hex');
const evidence = { package: manifest.name, version: manifest.version, commit: run('git', ['rev-parse', 'HEAD']).trim(), archive: packed.filename, sha256, wasm: binaries, installedNode: true, installedWorker: true, ...(readme && { readme }), uploaded: false };
writeFileSync(join(out, packed.filename + '.json'), JSON.stringify(evidence, null, 2) + '\n');
console.log(JSON.stringify(evidence, null, 2));
