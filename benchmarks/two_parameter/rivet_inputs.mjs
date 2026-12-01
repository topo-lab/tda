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
 * maps of a random bifiltered complex), with integer data (a third of the
 * `metric_fn` files with one decimal place instead) so that every grade is
 * exact in both programs, and `function`: a point cloud or a metric space,
 * with or without values in the file, with one of RIVET's built-in functions
 * (`--function balldensity[r]`, `gaussian[σ]`, `eccentricity[p]`, empty
 * brackets or not, `--xreverse` or not) or `--bifil function` alone; degrees
 * 0 and 1. The built-in functions filter by decreasing value, as RIVET's
 * documentation says; RIVET truncates the eccentricity exponent to an
 * integer, so the exponents here are integers. RIVET computes the built-in functions partly in single precision,
 * so grades are compared to 7 significant digits. Half the files of the first
 * five kinds also set `--xbins` or `--ybins` or both (1 to 6 bins, RIVET's
 * coarsening), and a third of all files set `--homology` to the degree, with
 * which both programs are then run without a degree (no `-H`, no `degree`).
 * RIVET prints the grades as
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
  // RIVET 1.1 ignores --function written in a points or metric file (it builds the
  // degree-Rips bifiltration), though its documentation lets flags sit in the file;
  // on the command line it follows the documentation, so it is passed there.
  const lines = text.split('\n');
  const moved = /^--datatype (points|metric)$/.test(lines[0]) ? lines.filter((l) => l.startsWith('--function ')) : [];
  writeFileSync(file, lines.filter((l) => !moved.includes(l)).join('\n'));
  const args = moved.flatMap((l) => ['--function', l.slice('--function '.length)]);
  const h = degree === null ? [] : ['-H', String(degree)];
  const out = execFileSync(rivet, [file, '--betti', ...h, ...args], { encoding: 'utf8', stdio: ['ignore', 'pipe', 'pipe'] }).split('\n');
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
    return merged(v);
  };
  return [xi('xi_0:'), xi('xi_1:'), xi('xi_2:')];
}

/** Two numbers equal to a relative 1e-6 (RIVET reads coordinates to limited precision). */
const near = (a, b) => Math.abs(a - b) <= 1e-6 * Math.max(1, Math.abs(a), Math.abs(b));

/** Sorted grades, with grades equal to 1e-6 merged. */
function merged(v) {
  v.sort((p, q) => p[0] - q[0] || p[1] - q[1]);
  const out = [];
  for (const [x, y, m] of v) {
    const same = out.find((g) => near(g[0], x) && near(g[1], y));
    if (same) same[2] += m;
    else out.push([x, y, m]);
  }
  return out;
}

/** The Betti numbers of both programs equal, grade by grade to 1e-6. */
function equal(a, b) {
  return a.every((xi, k) => xi.length === b[k].length && xi.every((g, i) => {
    const h = b[k].find((h) => near(g[0], h[0]) && near(g[1], h[1]));
    return h !== undefined && h[2] === g[2];
  }));
}

/** Ours, in the same form (`degree` null: the file's). */
function ours(text, degree) {
  const b = bigradedBetti(rivetPresentation(text, degree === null ? undefined : { degree }));
  return [b.b0, b.b1, b.b2].map((g) => {
    const v = [];
    for (let i = 0; i < g.length; i += 2) v.push([g[i], g[i + 1], 1]);
    return merged(v);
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

const kinds = ['metric_fn', 'metric', 'bifiltration', 'multicritical', 'firep', 'function'];
let agree = 0;
const failures = [];
const crashed = [];
for (let c = 0; c < cases; c++) {
  const kind = kinds[c % kinds.length];
  const degree = Math.floor(c / kinds.length) % 2;
  let text;
  if (kind === 'function') {
    const datatype = ['points', 'points_fn', 'metric', 'metric_fn'][below(4)];
    const n = 4 + below(9);
    const fns = ['balldensity[]', 'balldensity[2.5]', 'gaussian[]', 'gaussian[1.5]', 'eccentricity[]', 'eccentricity[2]', 'eccentricity[3]'];
    const flags = [`--datatype ${datatype}`];
    if (datatype.startsWith('points') || datatype.startsWith('metric')) {
      if (below(6) === 0 && !datatype.endsWith('_fn')) flags.push('--bifil function');
      else flags.push(`--function ${fns[below(fns.length)]}`);
    }
    // RIVET 1.1 filters gaussian by increasing value on a file with values unless
    // --xreverse is given (its documentation: decreasing, as for the others).
    if (below(2) || (datatype.endsWith('_fn') && flags.some((f) => f.startsWith('--function gaussian')))) flags.push('--xreverse');
    const values = datatype.endsWith('_fn') ? [Array.from({ length: n }, () => below(5)).join(' ')] : [];
    let rows;
    if (datatype.startsWith('points')) {
      rows = Array.from({ length: n }, () => `${below(7)},${below(7)}`);
    } else {
      // The upper-triangular form: row i lists the distances to points i + 1 .. n − 1.
      rows = Array.from({ length: n - 1 }, (_, i) => Array.from({ length: n - 1 - i }, () => 1 + below(9)).join(' '));
    }
    text = [...flags, ...values, ...rows].join('\n') + '\n';
  } else if (kind === 'metric_fn' || kind === 'metric') {
    const n = 5 + below(10);
    // A third of the metric_fn files in tenths: grades equal to a grid value in decimal.
    const tenths = kind === 'metric_fn' && below(3) === 0;
    const unit = (k) => (tenths ? String(k / 10) : String(k));
    const d = Array.from({ length: n }, () => new Array(n).fill('0'));
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) d[i][j] = d[j][i] = unit(1 + below(9));
    text = `--datatype ${kind}\n` + (kind === 'metric_fn' ? Array.from({ length: n }, () => unit(below(5))).join(' ') + '\n' : '') + d.map((r) => r.join(' ')).join('\n') + '\n';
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
  // Bins on the kinds with exact grades (RIVET computes the built-in functions in single
  // precision, so a value near a grid value can round either way); --homology on any kind.
  const flags = [];
  if (kind !== 'function' && below(2)) {
    const axes = below(3);
    if (axes !== 1) flags.push(`--xbins ${1 + below(6)}`);
    if (axes !== 0) flags.push(`--ybins ${1 + below(6)}`);
  }
  const fileDegree = below(3) === 0;
  if (fileDegree) flags.push(`--homology ${degree}`);
  if (flags.length) text = text.replace('\n', `\n${flags.join('\n')}\n`);
  // A firep's module is H at its middle whatever -H says; RIVET reads -H only to build complexes.
  let a, b;
  try {
    a = theirs(text, fileDegree ? null : degree);
  } catch (e) {
    // RIVET 1.1 stops on some inputs (gaussian[] with a default deviation of 0).
    crashed.push(`case ${c} (${kind}): RIVET failed: ${String(e.message).split('\n')[0]}`);
    continue;
  }
  b = ours(text, fileDegree ? null : degree);
  if (equal(a, b)) agree++;
  else failures.push(`case ${c} (${kind}, H${degree}):\n  RIVET ${JSON.stringify(a)}\n  ours  ${JSON.stringify(b)}\n${text}`);
}
for (const f of failures.slice(0, Number(process.env.SHOW ?? 5))) console.log(f);
const compared = cases - crashed.length;
console.log(`${agree}/${compared} files: the same Betti numbers` + (crashed.length ? `; RIVET stopped on ${crashed.length} more` : ''));
process.exit(agree === compared ? 0 : 1);
