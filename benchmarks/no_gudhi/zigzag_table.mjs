/**
 * Renders the comparison of two time_build.mjs results as the Markdown table
 * of docs/ZIGZAG_BACKEND.md §6, and checks that the barcodes are equal.
 *
 *   node benchmarks/no_gudhi/zigzag_table.mjs <before.json> <after.json>
 */
import { readFileSync } from 'node:fs';

const [beforePath, afterPath] = process.argv.slice(2);
const before = JSON.parse(readFileSync(beforePath, 'utf8'));
const after = JSON.parse(readFileSync(afterPath, 'utf8'));
const f = (x, d = 1) => (x == null ? '–' : x >= 100 ? Math.round(x).toLocaleString('en-US') : x.toFixed(d));
const ratio = (a, b) => (a == null || b == null ? '–' : `${(a / b).toFixed(2)}x`);
let equal = 0;
let compared = 0;
const lines = [
  '| case | shape | ops | bars | GUDHI filtered (ms) | old `*Fast` filtered (ms) | **now filtered (ms)** | vs GUDHI | vs old `*Fast` | GUDHI index (ms) | now index (ms) | vs GUDHI |',
  '| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |',
];
for (const a of after.rows) {
  const b = before.rows.find((r) => r.case === a.case);
  if (!b) throw new Error(`no ${a.case} in ${beforePath}`);
  for (const [x, y] of [[a.filtered, b.filtered], [a.index, b.index], [a.filtered, b.fast_filtered], [a.index, b.fast_index]]) {
    if (!x || !y) continue;
    compared++;
    if (x.digest === y.digest) equal++;
    else console.error(`${a.case}: barcode differs (${x.digest} vs ${y.digest})`);
  }
  lines.push(
    `| ${a.case} | ${a.shape} | ${a.ops.toLocaleString('en-US')} | ${a.filtered.bars.toLocaleString('en-US')} | ` +
    `${f(b.filtered?.ms)} | ${f(b.fast_filtered?.ms)} | **${f(a.filtered.ms)}** | ${ratio(b.filtered?.ms, a.filtered.ms)} | ` +
    `${ratio(b.fast_filtered?.ms, a.filtered.ms)} | ${f(b.index?.ms)} | ${f(a.index.ms)} | ${ratio(b.index?.ms, a.index.ms)} |`
  );
}
console.log(lines.join('\n'));
console.log(`\n${equal} of ${compared} barcodes equal (digests of the sorted bars).`);
