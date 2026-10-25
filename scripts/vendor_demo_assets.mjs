/** Refresh the pinned, offline chart assets used by the standalone demos. */
import { readFile, writeFile, mkdir, copyFile } from 'node:fs/promises';
import { createHash } from 'node:crypto';

const root = new URL('../', import.meta.url);
const output = new URL('demos/vendor/', root);
const assets = [
  { name: 'chart.js', version: '4.5.1', source: 'dist/chart.umd.min.js', target: 'chart.umd.min.js', license: 'LICENSE.md' },
  { name: 'plotly.js-dist-min', version: '4.1.2', source: 'plotly.min.js', target: 'plotly.min.js', license: 'LICENSE' },
];
await mkdir(output, { recursive: true });
const manifest = [];
for (const asset of assets) {
  const base = new URL(`node_modules/${asset.name}/`, root);
  const pkg = JSON.parse(await readFile(new URL('package.json', base), 'utf8'));
  if (pkg.version !== asset.version) throw new Error(`${asset.name}: expected ${asset.version}, found ${pkg.version}. Update the pin deliberately before refreshing.`);
  const bytes = await readFile(new URL(asset.source, base));
  const sha256 = createHash('sha256').update(bytes).digest('hex');
  await writeFile(new URL(asset.target, output), bytes);
  await copyFile(new URL(asset.license, base), new URL(`${asset.name}.LICENSE`, output));
  manifest.push({ package: asset.name, version: pkg.version, file: asset.target, license: pkg.license, sha256 });
}
await writeFile(new URL('manifest.json', output), `${JSON.stringify(manifest, null, 2)}\n`);
console.log('Refreshed pinned local chart assets and their licenses.');
