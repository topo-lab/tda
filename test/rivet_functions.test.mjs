/**
 * RIVET's built-in functions in rivetPresentation (`--function
 * balldensity[r]`, `gaussian[σ]`, `eccentricity[p]`). In degree 0 of a
 * function-Rips bifiltration every point is a generator at (value, 0), so the
 * presentation's xs are the values the function took, here negated (RIVET
 * filters these functions by decreasing value).
 *
 * Checks:
 *  F1 the three functions on five points of a line, against RIVET 1.1.0's
 *     own values for this file (printed by `--minpres`) and the definitions
 *  F2 empty brackets: r and σ entry ⌊M/5⌋ − 1 of the pairs’ distances in
 *     increasing order (coincident points' zeros counted), p = 1
 *  F3 fewer than five pairs: every point counts only the points at its
 *     place, so all values are equal
 *  F4 the same function on the points and on their distance matrix
 *  F5 the file's values, --xreverse and --bifil degree do not change a
 *     built-in function; --bifil function alone is balldensity[]
 *  F6 refusals: a malformed --function, a parameter out of range,
 *     --function user on a file without values
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { load, rivetPresentation } from '@topolab/tda';

await load();

const line = [0, 1, 3, 3.5, 7];
const pointsFile = (flags, xs = line) => `--datatype points\n${flags.join('\n')}\n${xs.join('\n')}\n`;
/** The distinct values of the function, decreasing (xs negated). */
const values = (text) => Array.from(rivetPresentation(text, { degree: 0 }).xs, (x) => -x).sort((a, b) => b - a);
const close = (actual, expected, what) => {
  assert.equal(actual.length, expected.length, `${what}: ${actual} against ${expected}`);
  actual.forEach((a, i) => assert.ok(Math.abs(a - expected[i]) <= 1e-15 * Math.max(1, Math.abs(a)), `${what}: ${actual} against ${expected}`));
};
const distinct = (v) => [...new Set(v)].sort((a, b) => b - a);
const dist = (xs) => xs.map((a) => xs.map((b) => Math.abs(a - b)));

test('F1: the three functions, as RIVET computes them on this file', () => {
  // RIVET 1.1.0, --minpres -H 0: x-grades -2/9 and -1/9.
  close(values(pointsFile(['--function balldensity[1.2]'])), [2 / 9, 1 / 9], 'balldensity[1.2]');
  // Eccentricity, p = 1: the mean distance over the five points, the point itself included.
  close(values(pointsFile(['--function eccentricity[1]'])), [4.1, 2.9, 2.3, 2, 1.9], 'eccentricity[1]');
  const ecc2 = dist(line).map((row) => Math.sqrt(row.reduce((s, d) => s + d * d, 0) / 5));
  close(values(pointsFile(['--function eccentricity[2]'])), distinct(ecc2), 'eccentricity[2]');
  const ecc35 = dist(line).map((row) => (row.reduce((s, d) => s + d ** 3.5, 0) / 5) ** (1 / 3.5));
  close(values(pointsFile(['--function eccentricity[3.5]'])), distinct(ecc35), 'eccentricity[3.5]');
  for (const sigma of [1, 2]) {
    const g = dist(line).map((row) => row.reduce((s, d) => s + Math.exp(-(d * d) / (2 * sigma * sigma)), 0));
    const total = g.reduce((s, x) => s + x, 0);
    const got = values(pointsFile([`--function gaussian[${sigma}]`]));
    const want = distinct(g.map((x) => x / total));
    assert.equal(got.length, want.length);
    got.forEach((a, i) => assert.ok(Math.abs(a - want[i]) < 1e-15, `gaussian[${sigma}]: ${got} against ${want}`));
  }
});

test('F2: empty brackets take RIVET\'s defaults', () => {
  // Ten pairs: entry 1 of 0.5, 1, 2, 2.5, 3, 3.5, 3.5, 4, 6, 7 is 1.
  assert.deepEqual(values(pointsFile(['--function balldensity[]'])), values(pointsFile(['--function balldensity[1]'])));
  assert.deepEqual(values(pointsFile(['--function gaussian[]'])), values(pointsFile(['--function gaussian[1]'])));
  assert.deepEqual(values(pointsFile(['--function eccentricity[]'])), values(pointsFile(['--function eccentricity[1]'])));
  // Coincident points' zeros count. 0, 0, 1, 3, 3.5, 7: 0, 0.5, 1, 1, 2, ... (15 pairs), entry 2 is 1,
  // so counts 3, 3, 3, 2, 2, 1 of 14 (RIVET 1.1.0: 3/14, 2/14, 1/14).
  close(values(pointsFile(['--function balldensity[]'], [0, 0, 1, 3, 3.5, 7])), [3 / 14, 2 / 14, 1 / 14], 'a doubled point');
  // 0, 0, 0, 5, 9: 0, 0, 0, 4, 5, ... (10 pairs), entry 1 is 0, so a point counts the points at its
  // place (RIVET 1.1.0: 3/11, 1/11).
  close(values(pointsFile(['--function balldensity[]'], [0, 0, 0, 5, 9])), [3 / 11, 1 / 11], 'a tripled point');
});

test('F3: fewer than five pairs, every value equal', () => {
  const three = '--datatype metric\n--function balldensity[]\n1 5\n9\n';
  close(values(three), [1 / 3], 'balldensity[] on three points');
  close(values(three.replace('balldensity', 'gaussian')), [1 / 3], 'gaussian[] on three points');
});

test('F4: the points and their distance matrix give the same function', () => {
  const metric = (flag) => `--datatype metric\n${flag}\n` + dist(line).map((r) => r.join(' ')).join('\n') + '\n';
  for (const f of ['balldensity[2.5]', 'gaussian[]', 'eccentricity[2]']) {
    assert.deepEqual(values(metric(`--function ${f}`)), values(pointsFile([`--function ${f}`])), f);
  }
});

test('F5: file values, --xreverse and --bifil do not change a built-in function', () => {
  const want = values(pointsFile(['--function eccentricity[]']));
  const withValues = `--datatype points_fn\n--function eccentricity[]\n9 9 9 9 9\n${line.join('\n')}\n`;
  assert.deepEqual(values(withValues), want, 'values in the file');
  assert.deepEqual(values(withValues.replace('\n9 9', '\n--xreverse\n9 9')), want, '--xreverse');
  assert.deepEqual(values(pointsFile(['--function eccentricity[]', '--bifil degree'])), want, '--bifil degree');
  assert.deepEqual(values(pointsFile(['--bifil function'])), values(pointsFile(['--function balldensity[]'])), '--bifil function');
});

test('F6: refusals', () => {
  const refuses = (flag, re, text = pointsFile([flag])) =>
    assert.throws(() => rivetPresentation(text), (e) => e instanceof RangeError && re.test(e.message), flag);
  refuses('--function balldensity', /--function must be "user", "balldensity\[r\]".*got "balldensity"/);
  refuses('--function density[1]', /--function must be .*got "density\[1\]"/);
  refuses('--function constructor[]', /--function must be .*got "constructor\[\]"/);
  refuses('--function gaussian[x]', /--function must be .*got "gaussian\[x\]"/);
  refuses('--function', /--function must be .*got no value/);
  refuses('--function balldensity[0]', /balldensity radius must be a finite positive number, got 0/);
  refuses('--function gaussian[-1]', /gaussian standard deviation must be a finite positive number, got -1/);
  refuses('--function eccentricity[0.5]', /eccentricity exponent must be a finite number at least 1, got 0\.5/);
  refuses('--function user', /--function user needs function values in the file \(--datatype points_fn\)/);
});
