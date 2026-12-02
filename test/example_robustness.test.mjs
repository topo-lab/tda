/**
 * No docs or README example is fragile: moving its input far below the precision it prints changes nothing it
 * prints.
 *
 * An example shows what a builder does with a typical input. An input with exact ties (a perfectly symmetric
 * sample, cocircular points, equal distances, a query exactly at a critical value) can sit where the output is
 * discontinuous in the input, and then a perturbation far below the printed precision changes the answer: a
 * 1e-5 change of the twelve evenly spaced points of the ellipsoid example once moved its nerve's H1 death from
 * 2.097 to 2.026 and its simplex count from 235 to 241. The last bit an engine's Math.sin returns is such a
 * perturbation (test/engine_independent_examples.test.mjs), and so is rounding an input to five decimals.
 *
 * Every runnable block (the docs blocks test/docs_examples.test.mjs runs, as the page runs them, and the ```js
 * blocks of MANUAL.md and README.npm.md; a block that appears in several places runs once) runs here as
 * written, then TRIALS times at each perturbation size of SIZES with its geometric input perturbed:
 * - every coordinate of every point cloud { coords, d } it passes to the package,
 * - every off-diagonal entry of a distance matrix { distances } (the two entries of a pair alike),
 * - every alpha weight (option `weights`),
 * moves by its own amount, uniform in [-size, size], from a linear congruential generator seeded per block and
 * size. Equal inputs move alike (a cloud passed to two builders, or built twice from the same rows, is one
 * perturbed cloud); distinct inputs move independently. The block's code is not changed: the package is reached
 * through a module that re-exports it with each function wrapped to perturb its arguments.
 *
 * Each trial's prints are compared with the prints as written. The block is fragile when a print changes
 * discretely (another string or boolean, another array length or key, an integer that becomes another integer —
 * a count —, an error) or a number moves by more than RELATIVE · size relative to its size; a number within
 * ABSOLUTE / RELATIVE of zero may move by ABSOLUTE · size, so that a coordinate 0 printed back may move by about
 * the perturbation. At 1e-7 these are 1e-4 relative and 1e-6.
 *
 * Inputs that are not point geometry stay as written: the filtration values of a complex given by its simplices,
 * pixel values, diagrams, zigzag operations. Their blocks run here too, and are robust trivially.
 *
 * ALLOWED lists the prints of intentionally exact examples that may change, each with its reason; an allowance
 * that no trial needs fails, so the list cannot go stale.
 */
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { allBlocks, moduleOf } from '../docs-site/src/integrations/live-examples.mjs';

const TRIALS = 20;
/** 1e-7, far below every printed precision; 1e-5, the last decimal of an input rounded with round5. */
const SIZES = [1e-7, 1e-5];
const RELATIVE = 1000;
const ABSOLUTE = 10;
const SEED = 20261128;

/**
 * The prints of intentionally exact examples that a perturbation may change. `block` is a line of the block's
 * code; prints are numbered from 1 in the order the block's console.log calls run.
 * - `shortBars`: prints of persistence pairs, flat [birth, death, …] arrays (or arrays of them), in which pairs
 *   no longer than ABSOLUTE · size may appear or vanish: they lie within that distance of the diagonal, so the
 *   diagram moves by about the perturbation in the bottleneck distance. The other pairs are compared as usual.
 * - `any`: prints that may change in any way.
 */
const ALLOWED = [
  {
    block: 'rows.push([i + j / 2, (j * Math.sqrt(3)) / 2]);',
    shortBars: [1],
    any: [2],
    reason:
      'the triangular lattice is exact on purpose: the example is about the bars one ulp long that its exact ties ' +
      'leave, and minPersistence leaving them out. Moved, the ties break into bars about as long as the move ' +
      '(print 1), which minPersistence: 1e-12 no longer leaves out (print 2).'
  },
  {
    block: 'const D = cechPersistence(points, { maxRadius: Infinity, maxSimplexDim: 2 });',
    shortBars: [2, 4],
    reason:
      'the regular octagon is exact on purpose (sin(π/8), and the loop filled at 1, the radius of the circle its ' +
      'points lie on; the page has a section on these ties). Its points include four antipodal pairs, so a ' +
      'triangulation has right triangles on a diameter; moved, one becomes slightly acute and its neighbour ' +
      'slightly obtuse, and a bar a few ulps long appears at 1 beside the loop.'
  },
  {
    block: 'const square = pointCloud([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]]);',
    shortBars: [1],
    reason:
      'the unit square in the plane z = 0 is exact on purpose (sides at 0.25, the loop filled at the squared ' +
      'circumradius 0.5). Its corners are on one circle; moved off the circle and the plane they span a flat ' +
      'tetrahedron whose faces enter within ulps of 0.5, and a bar a few ulps long appears there beside the loop.'
  }
];

const root = fileURLToPath(new URL('../', import.meta.url));

/** The ```js blocks of a Markdown file of the repository, as readme_examples.test.mjs reads MANUAL.md. */
function jsBlocks(file) {
  const lines = readFileSync(`${root}${file}`, 'utf8').split('\n');
  const out = [];
  for (let i = 0; i < lines.length; i++) {
    const fence = /^```(\S*)\s*$/.exec(lines[i]);
    if (!fence) continue;
    let j = i + 1;
    while (j < lines.length && lines[j] !== '```') j++;
    if (fence[1] === 'js') out.push({ file, line: i + 2, code: lines.slice(i + 1, j).join('\n') });
    i = j;
  }
  return out;
}

/** Every runnable block, those with the same code once, named by every place it appears. */
const blocks = (() => {
  const all = [
    ...[...allBlocks(`${root}docs-site/`).values()].map((b) => ({ file: `docs-site/${b.file}`, line: b.line, code: b.code })),
    ...jsBlocks('MANUAL.md'),
    ...jsBlocks('README.npm.md')
  ].sort((a, b) => a.file.localeCompare(b.file) || a.line - b.line);
  const byCode = new Map();
  for (const b of all) byCode.set(b.code, [...(byCode.get(b.code) ?? []), `${b.file} line ${b.line}`]);
  return [...byCode].map(([code, places]) => ({ name: places.join(', '), code }));
})();

// ---------------------------------------------------------------------------------------------------------------
// The perturbation.

/** Numerical Recipes' LCG, x ← 1664525 x + 1013904223 mod 2^32, as uniform numbers in [0, 1). */
function lcg(seed) {
  let x = seed >>> 0;
  return () => {
    x = (Math.imul(x, 1664525) + 1013904223) >>> 0;
    return x / 4294967296;
  };
}

/** The current trial: null runs the input as written; else its size, generator and the inputs perturbed so far. */
let trial = null;

/** The perturbed copy of an input, made once per trial for equal contents. */
function once(kind, values, make) {
  const key = `${kind}:${Array.prototype.join.call(values, ',')}`;
  let out = trial.seen.get(key);
  if (out === undefined) trial.seen.set(key, (out = make()));
  return out;
}

const shift = () => (2 * trial.random() - 1) * trial.size;

function perturbed(arg) {
  if (trial === null || arg === null || typeof arg !== 'object' || ArrayBuffer.isView(arg)) return arg;
  if (Array.isArray(arg)) {
    const out = arg.map(perturbed);
    return out.some((x, i) => x !== arg[i]) ? out : arg;
  }
  let out = arg;
  if (arg.coords instanceof Float64Array) {
    out = { ...out, coords: once('coords', arg.coords, () => arg.coords.map((x) => x + shift())) };
  }
  if (arg.distances instanceof Float64Array) {
    const distances = arg.distances;
    out = {
      ...out,
      distances: once('distances', distances, () => {
        const n = Math.round(Math.sqrt(distances.length));
        const m = Float64Array.from(distances);
        for (let i = 0; i < n; i++) {
          for (let j = i + 1; j < n; j++) {
            const s = shift();
            if (Number.isFinite(m[i * n + j])) m[i * n + j] += s;
            if (Number.isFinite(m[j * n + i])) m[j * n + i] += s;
          }
        }
        return m;
      })
    };
  }
  if (Array.isArray(arg.weights) || arg.weights instanceof Float64Array) {
    const weights = arg.weights;
    out = { ...out, weights: once('weights', weights, () => weights.map((w) => Math.max(0, w + shift()))) };
  }
  return out;
}

globalThis[Symbol.for('topolab.exampleRobustness')] = (f) => (...args) => f(...args.map(perturbed));

/** A data: module re-exporting an entry point of the package, each function wrapped to perturb its arguments. */
async function wrapped(specifier) {
  const url = import.meta.resolve(specifier);
  const lines = [`import * as real from '${url}';`, `const wrap = globalThis[Symbol.for('topolab.exampleRobustness')];`];
  for (const [name, value] of Object.entries(await import(url))) {
    lines.push(typeof value === 'function' ? `export const ${name} = wrap(real.${name});` : `export const ${name} = real.${name};`);
  }
  return `data:text/javascript;base64,${Buffer.from(lines.join('\n')).toString('base64')}`;
}

const entries = new Map();
for (const s of ['@topolab/tda', '@topolab/tda/ladder', '@topolab/tda/experimental']) entries.set(s, await wrapped(s));

// ---------------------------------------------------------------------------------------------------------------
// Running and comparing.

/** A block as a function of a console (as the page runs it), the package reached through the wrapped entries. */
async function runnable(code) {
  const source = moduleOf(code).replace(/from '(@topolab\/tda(?:\/[a-z]+)?)'/g, (_, s) => `from '${entries.get(s)}'`);
  return (await import(`data:text/javascript;base64,${Buffer.from(source).toString('base64')}`)).default;
}

/** What one run prints: the arguments of each console.log, and the error the block threw, if any. */
async function run(fn, perturbation) {
  trial = perturbation && { ...perturbation, seen: new Map() };
  const printed = [];
  try {
    await fn({ log: (...args) => printed.push(args) });
    return { printed };
  } catch (e) {
    return { printed, error: `${e.name}: ${e.message}` };
  } finally {
    trial = null;
  }
}

/** A printed value as [path, leaf] pairs: arrays and typed arrays by index after their length, objects by key. */
function leaves(v, path, out = []) {
  if (ArrayBuffer.isView(v) || Array.isArray(v)) {
    out.push([`${path}.length`, v.length]);
    Array.from(v).forEach((x, i) => leaves(x, `${path}[${i}]`, out));
  } else if (v !== null && typeof v === 'object') {
    out.push([`${path} keys`, Object.keys(v).join(', ')]);
    for (const [k, x] of Object.entries(v)) leaves(x, `${path}.${k}`, out);
  } else {
    out.push([path, v]);
  }
  return out;
}

/** A print with the pairs no longer than `limit` left out of every flat [birth, death, …] array in it. */
function withoutShortBars(v, limit) {
  const values = ArrayBuffer.isView(v) || Array.isArray(v) ? Array.from(v) : null;
  if (values === null) return v;
  if (values.length % 2 === 0 && values.every((x) => typeof x === 'number')) {
    const out = [];
    for (let i = 0; i < values.length; i += 2) if (!(Math.abs(values[i + 1] - values[i]) <= limit)) out.push(values[i], values[i + 1]);
    return out;
  }
  return values.map((x) => withoutShortBars(x, limit));
}

/**
 * How far a leaf moved, as a multiple of what it may move: at most 1 is robust, Infinity a discrete change. A
 * number may move by RELATIVE · size relative, or ABSOLUTE · size near zero; anything else must not change.
 */
function score(a, b, size) {
  if (typeof a !== 'number' || typeof b !== 'number') return Object.is(a, b) ? 0 : Infinity;
  if (a === b) return 0;
  if (Number.isInteger(a) && Number.isInteger(b)) return Infinity;
  if (!Number.isFinite(a) || !Number.isFinite(b)) return Infinity;
  return Math.abs(a - b) / Math.max(RELATIVE * size * Math.max(Math.abs(a), Math.abs(b)), ABSOLUTE * size);
}

const show = (x) => (typeof x === 'string' ? `'${x}'` : String(x));

/** The worst change of one print in one trial: its score and what changed. */
function change(expected, actual, size) {
  const [e, a] = [leaves(expected, ''), leaves(actual, '')];
  let worst = { score: 0 };
  for (let i = 0; i < Math.max(e.length, a.length); i++) {
    if (e[i]?.[0] !== a[i]?.[0]) return { score: Infinity, what: `${e[i]?.[0] ?? a[i][0]}: as written ${show(e[i]?.[1])}, now ${a[i] ? `${a[i][0]} ${show(a[i][1])}` : 'nothing'}` };
    const s = score(e[i][1], a[i][1], size);
    if (s > worst.score) worst = { score: s, what: `${e[i][0] || 'the value'}: ${show(e[i][1])} → ${show(a[i][1])}` };
    if (s === Infinity) break;
  }
  return worst;
}

/**
 * Per size, the worst change of each print over the trials, with the block's allowance applied, and the prints
 * whose allowance a trial needed.
 */
async function measure(code, allowance) {
  const fn = await runnable(code);
  const written = await run(fn, null);
  assert.equal(written.error, undefined, `the block as written throws ${written.error}`);
  const bySize = [];
  for (const size of SIZES) {
    const worst = written.printed.map(() => ({ score: 0 }));
    const allowed = new Set();
    const random = lcg(SEED ^ Math.round(size * 1e12));
    for (let t = 0; t < TRIALS; t++) {
      const got = await run(fn, { size, random: lcg(Math.floor(random() * 4294967296)) });
      written.printed.forEach((args, k) => {
        let w;
        if (k >= got.printed.length) w = { score: Infinity, what: got.error ? `throws ${got.error}` : 'not printed' };
        else w = change(args, got.printed[k], size);
        if (w.score > 1 && allowance?.shortBars?.includes(k + 1)) {
          const limit = ABSOLUTE * size;
          w = change(withoutShortBars(args, limit), withoutShortBars(got.printed[k], limit), size);
          allowed.add(k + 1);
        }
        if (w.score > 1 && allowance?.any?.includes(k + 1)) {
          w = { score: 0 };
          allowed.add(k + 1);
        }
        if (w.score > worst[k].score) worst[k] = { ...w, trial: t };
      });
      if (got.printed.length > written.printed.length) {
        worst.push({ score: Infinity, what: `${got.printed.length} prints, ${written.printed.length} as written`, trial: t });
      }
    }
    bySize.push({ size, worst, allowed });
  }
  return bySize;
}

/** A change in words. */
function words(w) {
  if (w.score === 0) return 'unchanged';
  const how = w.score === Infinity ? 'a discrete change' : `${w.score.toPrecision(2)} of the tolerance`;
  return `${w.what} (${how}, trial ${w.trial + 1})`;
}

describe(`no example changes what it prints when its input moves by up to ${SIZES.join(' or ')} (${TRIALS} trials each)`, () => {
  const needed = new Set();
  for (const block of blocks) {
    test(block.name, async (t) => {
      const allowance = ALLOWED.find((a) => block.code.includes(a.block));
      const fragile = [];
      for (const { size, worst, allowed } of await measure(block.code, allowance)) {
        for (const k of allowed) needed.add(`${allowance.block} print ${k}`);
        const top = worst.reduce((m, w, k) => (w.score > m.score ? { ...w, k } : m), { score: 0 });
        const used = allowed.size > 0 ? `; the allowance of print ${[...allowed].sort((a, b) => a - b).join(', ')} was needed` : '';
        t.diagnostic(`${size}: ${top.k === undefined ? 'unchanged' : `print ${top.k + 1}, ${words(top)}`}${used}`);
        worst.forEach((w, k) => {
          if (w.score > 1) fragile.push(`at ${size}, print ${k + 1}: ${words(w)}`);
        });
      }
      if (allowance) t.diagnostic(`allowance: ${allowance.reason}`);
      assert.deepEqual(fragile, [], 'a print of the example changes when its input moves far below the printed precision');
    });
  }
  test('every allowance matches a block and is needed', () => {
    for (const a of ALLOWED) {
      assert.equal(blocks.filter((b) => b.code.includes(a.block)).length, 1, `one block has the line ${a.block}`);
      for (const k of [...(a.shortBars ?? []), ...(a.any ?? [])]) {
        assert.ok(needed.has(`${a.block} print ${k}`), `${a.block}: print ${k} never needs its allowance; remove it`);
      }
    }
  });
});
