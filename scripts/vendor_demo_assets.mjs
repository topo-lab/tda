/** Refresh the pinned, offline chart assets used by the standalone demos. */
import { readFile, writeFile, mkdir, copyFile } from 'node:fs/promises';
import { createHash } from 'node:crypto';

const root = new URL('../', import.meta.url);
const output = new URL('demos/vendor/', root);
// plotly.js-dist-min omits the notice file referenced by its bundle header.
// Keep the matching upstream notice as a source input so normal refreshes stay offline.
const plotlyNotices = {
  input: 'scripts/vendor-notices/plotly-2.27.0.min.js.LICENSE.txt',
  file: 'plotly.min.js.LICENSE.txt',
  sha256: '49349c63dd1280d54b6c55d4573c672374bacc380ec192b4904852df083ace34',
  bundleSha256: '7f4930eba8f8541dbec28dca5bd5f787f8eef1cde0369ac9657b70bed230b3e0',
  source: {
    package: 'plotly.js',
    version: '2.27.0',
    tarball: 'https://registry.npmjs.org/plotly.js/-/plotly.js-2.27.0.tgz',
    integrity: 'sha512-48LjCf+A7MmgNTPBBomYdIcFaY/oWjIdRT7k+qmXz9opcMCAJiBrpbslWyfmR8HwmTxJRGdeyoWWlO8AHkvq5A==',
    member: 'package/dist/plotly.min.js.LICENSE.txt',
  },
};
const assets = [
  { name: 'chart.js', version: '4.5.1', source: 'dist/chart.umd.min.js', target: 'chart.umd.min.js', license: 'LICENSE.md' },
  { name: 'plotly.js-dist-min', version: '2.27.0', source: 'plotly.min.js', target: 'plotly.min.js', license: 'LICENSE', notices: plotlyNotices },
];
await mkdir(output, { recursive: true });
const manifest = [];
for (const asset of assets) {
  const base = new URL(`node_modules/${asset.name}/`, root);
  const pkg = JSON.parse(await readFile(new URL('package.json', base), 'utf8'));
  if (pkg.version !== asset.version) throw new Error(`${asset.name}: expected ${asset.version}, found ${pkg.version}. Update the pin deliberately before refreshing.`);
  const bytes = await readFile(new URL(asset.source, base));
  const sha256 = createHash('sha256').update(bytes).digest('hex');
  let noticeBytes;
  if (asset.notices) {
    const notice = asset.notices;
    noticeBytes = await readFile(new URL(notice.input, root));
    if (notice.source.version !== pkg.version || notice.bundleSha256 !== sha256 ||
        createHash('sha256').update(noticeBytes).digest('hex') !== notice.sha256) {
      throw new Error(`${asset.name}: the bundle and upstream notices must match the recorded release hashes. Refresh them together deliberately.`);
    }
  }
  await writeFile(new URL(asset.target, output), bytes);
  await copyFile(new URL(asset.license, base), new URL(`${asset.name}.LICENSE`, output));
  const entry = { package: asset.name, version: pkg.version, file: asset.target, license: pkg.license, sha256 };
  if (asset.notices) {
    const { file, sha256: noticeSha256, source } = asset.notices;
    await writeFile(new URL(file, output), noticeBytes);
    entry.notices = { file, sha256: noticeSha256, source };
  }
  manifest.push(entry);
}
await writeFile(new URL('manifest.json', output), `${JSON.stringify(manifest, null, 2)}\n`);
console.log('Refreshed pinned local chart assets and license notices.');
