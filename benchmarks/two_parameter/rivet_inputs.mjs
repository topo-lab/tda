#!/usr/bin/env node
/**
 * RIVET input files read by `rivetPresentation`, against RIVET's own reading
 * of them: the bigraded Betti numbers ξ₀, ξ₁, ξ₂ that `rivet_console <file>
 * --betti -H <degree>` prints, against `bigradedBetti(rivetPresentation(file,
 * { degree }))`.
 *
 *     node benchmarks/two_parameter/rivet_inputs.mjs [cases]
 *
 * Random files of the kinds `metric_fn` (function-Rips), `metric` (degree-Rips),
 * `bifiltration` (one grade or several a simplex) and `firep` (the boundary
 * maps of a random bifiltered complex), with integer data so that every grade
 * is exact in both programs; degrees 0 and 1. RIVET prints the grades as
 * indices into its x- and y-grades (for degree-Rips, minus the degree, as
 * this package writes it). Needs `npm run build` and TWO_PARAMETER_TOOLS, the folder that
 * holds rivet/build/rivet_console; scratch files go to `work/` beside this
 * file (git-ignored) or WORK.
 */
import { execFileSync } from 'node:child_process';
import { mkdirSync, writeFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { load, rivetPresentation, bigradedBetti } from '../../dist/index.js';

const here = dirname(fileURLToPath(import.meta.url));
const tools = process.env.TWO_PARAMETER_TOOLS;
if (!tools) throw new Error('set TWO_PARAMETER_TOOLS to the folder with rivet/build/rivet_console');
const rivet = join(tools, 'rivet', 'build', 'rivet_console');
const work = process.env.WORK ?? join(here, 'work');
mkdirSync(work, { recursive: true });
const cases = Number(process.argv[2] ?? 40);
await load();

let state = 20261128;
const below = (n) => {
  state = (Math.imul(state, 1103515245) + 12345) >>> 0;
  return (state >>> 8) % n;
};

/** RIVET's Betti numbers: [[x, y, multiplicity] ...] for ξ₀, ξ₁, ξ₂. */
function theirs(text, degree) {
  const file = join(work, 'input.txt');
  writeFileSync(file, text);
  const out = execFileSync(rivet, [file, '--betti', '-H', String(degree)], { encoding: 'utf8' }).split('\n');
  const grades = (tag) => {
    const from = out.indexOf(tag) + 1;
    const v = [];
    for (let i = from; i < out.length && out[i].trim() !== ''; i++) {
      const [p, q] = out[i].trim().split('/');
      v.push(Number(p) / (q === undefined ? 1 : Number(q)));
    }
    return v;
  };
  const xs = grades('x-grades');
  const ys = grades('y-grades');
  const xi = (tag, next) => {
    const from = out.indexOf(tag) + 1;
    const v = [];
    for (let i = from; i < out.length && out[i].startsWith('('); i++) {
      const [a, b, m] = out[i].slice(1, -1).split(',').map(Number);
      v.push([xs[a], ys[b], m]);
    }
    return v.sort((p, q) => p[0] - q[0] || p[1] - q[1]);
  };
  return [xi('xi_0:'), xi('xi_1:'), xi('xi_2:')];
}

/** Ours, in the same form. */
function ours(text, degree) {
  const b = bigradedBetti(rivetPresentation(text, { degree }));
  return [b.b0, b.b1, b.b2].map((g) => {
    const count = new Map();
    for (let i = 0; i < g.length; i += 2) {
      const key = `${g[i]},${g[i + 1]}`;
      count.set(key, (count.get(key) ?? 0) + 1);
    }
    return [...count].map(([k, m]) => [...k.split(',').map(Number), m]).sort((p, q) => p[0] - q[0] || p[1] - q[1]);
  });
}

/** A random complex: simplices on up to 6 vertices with monotone integer grades (one or two a simplex). */
function complex(multi) {
  const n = 3 + below(4);
  const cells = new Map();
  for (let t = 0; t < 3 + below(4); t++) {
    let top = [];
    for (let v = 0; v < n; v++) if (below(2)) top.push(v);
    if (top.length === 0) top = [below(n)];
    if (top.length > 3) top = top.slice(0, 3);
    const subsets = (s) => (s.length === 0 ? [[]] : subsets(s.slice(1)).flatMap((r) => [r, [s[0], ...r]]));
    for (const s of subsets(top)) if (s.length) cells.set(s.join(' '), s);
  }
  const list = [...cells.values()].sort((a, b) => a.length - b.length || a.join(' ').localeCompare(b.join(' ')));
  const grade = new Map();
  for (const s of list) {
    const faces = s.length > 1 ? s.map((_, i) => s.filter((_, j) => j !== i).join(' ')) : [];
    let x = 0, y = 0;
    for (const f of faces) for (const [fx, fy] of grade.get(f)) { x = Math.max(x, fx); y = Math.max(y, fy); }
    const g = [[x + below(3), y + below(3)]];
    if (multi && below(2)) g.push([g[0][0] + 1 + below(2), Math.max(y, g[0][1] - 1 - below(2))]);
    // Keep only incomparable extra grades.
    grade.set(s.join(' '), g.filter((p, i) => i === 0 || !(p[0] >= g[0][0] && p[1] >= g[0][1])));
  }
  return { list, grade };
}

const kinds = ['metric_fn', 'metric', 'bifiltration', 'multicritical', 'firep'];
let agree = 0;
const failures = [];
for (let c = 0; c < cases; c++) {
  const kind = kinds[c % kinds.length];
  const degree = Math.floor(c / kinds.length) % 2;
  let text;
  if (kind === 'metric_fn' || kind === 'metric') {
    const n = 5 + below(10);
    const d = Array.from({ length: n }, () => new Array(n).fill(0));
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) d[i][j] = d[j][i] = 1 + below(9);
    text = `--datatype ${kind}\n` + (kind === 'metric_fn' ? Array.from({ length: n }, () => below(5)).join(' ') + '\n' : '') + d.map((r) => r.join(' ')).join('\n') + '\n';
  } else if (kind === 'bifiltration' || kind === 'multicritical') {
    const { list, grade } = complex(kind === 'multicritical');
    text = '--datatype bifiltration\n' + list.map((s) => `${s.join(' ')} ; ${grade.get(s.join(' ')).flat().join(' ')}`).join('\n') + '\n';
  } else {
    // The chain complex C(k+1) -> C(k) -> C(k-1) of a one-grade complex, k = degree + 1 here
    // so that both maps are non-trivial: the module is H_(degree+1).
    const { list, grade } = complex(false);
    const k = degree + 1;
    const of = (dim) => list.filter((s) => s.length === dim + 1);
    const [hi, mid, lo] = [of(k + 1), of(k), of(k - 1)];
    const index = (cells) => new Map(cells.map((s, i) => [s.join(' '), i]));
    const midIndex = index(mid), loIndex = index(lo);
    const facets = (s, idx) => s.map((_, i) => idx.get(s.filter((_, j) => j !== i).join(' ')));
    text = `--datatype firep\n${hi.length} ${mid.length} ${lo.length}\n` +
      hi.map((s) => `${grade.get(s.join(' '))[0].join(' ')} ; ${facets(s, midIndex).join(' ')}`).join('\n') + (hi.length ? '\n' : '') +
      mid.map((s) => `${grade.get(s.join(' '))[0].join(' ')} ; ${k === 0 ? '' : facets(s, loIndex).join(' ')}`).join('\n') + '\n';
  }
  // A firep's module is H at its middle whatever -H says; RIVET reads -H only to build complexes.
  let a, b;
  try {
    a = theirs(text, degree);
  } catch (e) {
    failures.push(`case ${c} (${kind}): RIVET failed: ${String(e.message).split('\n')[0]}`);
    continue;
  }
  b = ours(text, degree);
  if (JSON.stringify(a) === JSON.stringify(b)) agree++;
  else failures.push(`case ${c} (${kind}, H${degree}):\n  RIVET ${JSON.stringify(a)}\n  ours  ${JSON.stringify(b)}\n${text}`);
}
for (const f of failures.slice(0, 5)) console.log(f);
console.log(`${agree}/${cases} files: the same Betti numbers`);
process.exit(agree === cases ? 0 : 1);
