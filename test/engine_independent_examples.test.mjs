/**
 * The docs and README examples read the same input in every JavaScript engine, so they print the same values.
 *
 * The package computes bit for bit the same from the same input bits in every engine. The input of an example is
 * its own code, and ECMAScript leaves most Math functions implementation-approximated (ECMA-262 §21.3.2): V8 13.6
 * (Node 24) and V8 13.8 (Chromium 138) already differ in the last bit of Math.sin(4π/3), and Firefox and Safari
 * use other implementations. A last bit moves a printed value, and through an exact tie a whole complex.
 *
 * The rule, for every runnable docs block (the blocks a page runs, as test/docs_examples.test.mjs finds them) and
 * every ```js block of README.md and README.npm.md:
 *
 * 1. A use of `Math.f` for f in APPROXIMATED below, or of the `**` operator (Math.pow), lies inside the argument
 *    of a rounding helper defined in the same block as
 *        const <name> = (x) => Math.round(x * 1e<k>) / 1e<k>;
 *    on the same line (`round5(2 * Math.cos(a))`), or its line says why it is engine-independent with a comment
 *    `// engine-independent: <reason>`.
 *    Exact or correctly rounded operations are allowed: + − × ÷, Math.sqrt (IEEE 754 requires all five correctly
 *    rounded), Math.round / floor / ceil / trunc / abs / min / max / sign / fround, and the constants (Math.PI,
 *    Math.SQRT1_2, …: the specification gives their double).
 * 2. A rounding helper never rounds a value that lies within 1e-9 of a rounding boundary (x · 10^k within
 *    1e-9 · 10^k of an integer plus ½). An engine's last-bit difference, about 1e-16 here, then cannot change the
 *    rounded value. Checked on this engine's values, which are within a few ulps of every other engine's.
 */
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { allBlocks, moduleOf } from '../docs-site/src/integrations/live-examples.mjs';

/** The Math functions ECMA-262 leaves implementation-approximated (§21.3.2), and Math.random. */
const APPROXIMATED = [
  'acos', 'acosh', 'asin', 'asinh', 'atan', 'atanh', 'atan2', 'cbrt', 'cos', 'cosh', 'exp', 'expm1', 'hypot',
  'log', 'log1p', 'log10', 'log2', 'pow', 'sin', 'sinh', 'tan', 'tanh', 'random'
];
const USE = new RegExp(`\\bMath\\.(?:${APPROXIMATED.join('|')})\\b|\\*\\*`, 'g');
const HELPER = /const (\w+) = \((\w+)\) => Math\.round\(\2 \* (1e\d+)\) \/ \3;/g;
const JUSTIFIED = '// engine-independent:';

const root = fileURLToPath(new URL('../', import.meta.url));

/** The ```js blocks of a Markdown file, each with its first line number. */
function jsBlocks(file) {
  const lines = readFileSync(new URL(`../${file}`, import.meta.url), 'utf8').split('\n');
  const out = [];
  for (let i = 0; i < lines.length; i++) {
    const fence = /^```(\S*)\s*$/.exec(lines[i]);
    if (!fence) continue;
    let j = i + 1;
    while (j < lines.length && lines[j] !== '```') j++;
    if (fence[1] === 'js') out.push({ name: `${file} line ${i + 2}`, line: i + 2, code: lines.slice(i + 1, j).join('\n') });
    i = j;
  }
  return out;
}

const blocks = [
  ...[...allBlocks(`${root}docs-site/`)].map(([id, b]) => ({ name: `docs-site/${b.file} line ${b.line} (${id})`, line: b.line, code: b.code })),
  ...jsBlocks('README.md'),
  ...jsBlocks('README.npm.md')
];

/** The names of a block's rounding helpers, with their scale. */
const helpersOf = (code) => new Map([...code.matchAll(HELPER)].map((m) => [m[1], Number(m[3])]));

/** Whether position `at` of `line` lies inside the parentheses of a call of one of `names`. */
function insideCallOf(line, at, names) {
  let depth = 0;
  for (let i = at - 1; i >= 0; i--) {
    if (line[i] === ')') depth++;
    else if (line[i] === '(') {
      if (depth > 0) depth--;
      else if (names.some((n) => new RegExp(`\\b${n}\\s*$`).test(line.slice(0, i)))) return true;
    }
  }
  return false;
}

/** The uses of the rule that break it, as 'file line N: text'. */
function violations(block) {
  const names = [...helpersOf(block.code).keys()];
  return block.code.split('\n').flatMap((line, k) => {
    if (line.includes(JUSTIFIED)) return [];
    const commentAt = line.search(/(^|\s)\/\/ /);
    const code = commentAt === -1 ? line : line.slice(0, commentAt);
    return [...code.matchAll(USE)]
      .filter((m) => !insideCallOf(code, m.index, names))
      .map((m) => `${block.name.replace(/ line \d+.*/, '')} line ${block.line + k}: ${m[0]} in ${line.trim()}`);
  });
}

describe('the examples read the same input in every JavaScript engine', () => {
  test('the rule sees what it should (a check of the check)', () => {
    const block = (code) => ({ name: 'x line 1', line: 1, code });
    const round = 'const round5 = (x) => Math.round(x * 1e5) / 1e5;\n';
    assert.equal(violations(block('rows.push([Math.cos(a), Math.sin(a)]);')).length, 2);
    assert.equal(violations(block(`${round}rows.push([round5(2 * Math.cos(a)), round5(Math.sin(a))]);`)).length, 0);
    assert.equal(violations(block(`${round}rows.push([round5(Math.cos(a)), Math.sin(a)]);`)).length, 1);
    assert.equal(violations(block(`${round}const y = round5(a) + Math.exp(b);`)).length, 1);
    assert.equal(violations(block('const d = Math.hypot(dx, dy);')).length, 1);
    assert.equal(violations(block('const d = x ** 0.5;')).length, 1);
    assert.equal(violations(block('const r = Math.random();')).length, 1);
    assert.equal(violations(block('const t = Math.atan2(1, 1); // engine-independent: printed only to two decimals')).length, 0);
    assert.equal(violations(block('const d = Math.sqrt(dx * dx + dy * dy); // not Math.hypot')).length, 0);
    assert.equal(violations(block('const s = Math.SQRT1_2, p = Math.PI / 2;')).length, 0);
    assert.equal(violations(block('const rounded = (x) => Math.round(x * 100) / 100;\nrounded(Math.sin(a));')).length, 1, 'not a helper of the form');
  });

  test('every approximated Math call of a runnable block is rounded or justified', () => {
    assert.ok(blocks.length > 50, `${blocks.length} blocks`);
    assert.deepEqual(blocks.flatMap(violations), []);
  });

  test('no rounding helper rounds a value within 1e-9 of a rounding boundary', async () => {
    const rounded = blocks.filter((b) => helpersOf(b.code).size > 0);
    assert.ok(rounded.length > 0, 'no block rounds; then this test has nothing to check');
    for (const block of rounded) {
      // The block as a module, each helper recording what it rounds.
      let code = block.code;
      for (const [name, scale] of helpersOf(block.code)) {
        code = code.replace(new RegExp(`const ${name} = \\((\\w+)\\) => Math\\.round\\(\\1 \\* 1e\\d+\\) / 1e\\d+;`), `const ${name} = (x) => globalThis.__engineIndependentRound(x, ${scale});`);
      }
      const seen = [];
      globalThis.__engineIndependentRound = (x, scale) => {
        seen.push([x, scale]);
        return Math.round(x * scale) / scale;
      };
      try {
        const source = moduleOf(code).replace(/from '(@topolab\/tda(?:\/[a-z]+)?)'/g, (_, s) => `from '${import.meta.resolve(s)}'`);
        const mod = await import(`data:text/javascript;base64,${Buffer.from(source).toString('base64')}`);
        await mod.default({ log() {} });
      } finally {
        delete globalThis.__engineIndependentRound;
      }
      assert.ok(seen.length > 0, `${block.name}: a rounding helper that rounds nothing`);
      for (const [x, scale] of seen) {
        const t = x * scale;
        const fromBoundary = Math.abs(t - Math.floor(t) - 0.5) / scale;
        assert.ok(fromBoundary >= 1e-9, `${block.name}: ${x} is ${fromBoundary} from a rounding boundary at ${scale}`);
      }
    }
  });
});
