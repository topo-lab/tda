import { before, test } from 'node:test';
import assert from 'node:assert/strict';
import { load, flatten, persistence, persistenceLandscape, persistenceImage, bettiNumbers, bettiCurve } from '@topolab/tda-wasm';
const pairs = [0, 1]; // one dimension's pairs: [birth, death, …]
const simplex = flatten([{vertices:[0],filtration:0}]);
const range = (message) => ({ name: 'RangeError', message });
const type = (message) => ({ name: 'TypeError', message });
const NOT_A_PAIR = '(need a finite birth and death >= birth or Infinity)';
before(() => load());

test('landscape rejects invalid layers, grid points and pair values', () => {
  for (const layers of [NaN, Infinity, 1.5]) assert.throws(() => persistenceLandscape(pairs, { grid: [0.5], layers }), range(`layers must be an integer from 1 to 2147483647, got ${layers}`));
  for (const point of [NaN, Infinity, -Infinity]) assert.throws(() => persistenceLandscape(pairs, { grid: [point] }), range(`grid[0] must be finite, got ${point}`));
  for (const [birth, death] of [[NaN, 1], [0, NaN], [2, 1]]) assert.throws(() => persistenceLandscape([birth, death], { grid: [0.5] }), range(`pairs[0], pairs[1] = (${birth}, ${death}) is not a pair this function reads ${NOT_A_PAIR}`));
});
test('image rejects invalid pixel dimensions, bandwidth, exponent and bounds', () => {
  for (const resolution of [NaN, Infinity, 1.5, 2 ** 31]) assert.throws(() => persistenceImage(pairs, { resolution }), range(`resolution must be an integer from 1 to 2147483647, got ${resolution}`));
  for (const resolution of [[2, NaN], [2, 1.5]]) assert.throws(() => persistenceImage(pairs, { resolution }), range(`resolution[1] must be an integer from 1 to 2147483647, got ${resolution[1]}`));
  for (const sigma of [NaN, Infinity]) assert.throws(() => persistenceImage(pairs, { resolution: 2, sigma }), range(`sigma must be finite, got ${sigma}`));
  for (const weightPower of [NaN, Infinity]) assert.throws(() => persistenceImage(pairs, { resolution: 2, sigma: 0.1, weightPower }), range(`weightPower must be finite, got ${weightPower}`));
  for (const bounds of [{birthMin:2,birthMax:1,persMin:0,persMax:1},{birthMin:0,birthMax:1,persMin:1,persMax:1}]) assert.throws(() => persistenceImage(pairs, { resolution: 2, bounds }), range('bounds must have birthMax > birthMin and persMax > persMin'));
  assert.throws(() => persistenceImage(pairs, { resolution: 2, bounds: {birthMin:NaN,birthMax:1,persMin:0,persMax:1} }), range('bounds.birthMin must be finite, got NaN'));
  assert.throws(() => persistenceImage(pairs, { resolution: 2, bounds: 'manual' }), type("bounds must be 'auto' or { birthMin, birthMax, persMin, persMax }, got string manual"));
});
test('essential-only image needs explicit finite bounds, then returns a zero image', () => {
  const essential = [0, Infinity];
  assert.throws(() => persistenceImage(essential, { resolution: 2, bounds: 'auto' }), range("bounds 'auto' needs a finite pair; give the bounds for a diagram without one"));
  assert.deepEqual(Array.from(persistenceImage(essential, { resolution: 2, bounds: {birthMin:0,birthMax:1,persMin:0,persMax:1} }).values), [0,0,0,0]);
});
test('a pair born at -Infinity has no place in an image: refused, as in 0.2', () => {
  const bounds = {birthMin:0,birthMax:1,persMin:0,persMax:1};
  assert.throws(() => persistenceImage([-Infinity, 1, 0, 0.5], { resolution: 2, bounds }),
    range('pairs[0], pairs[1] = (-Infinity, 1) is not a pair this function reads (need a finite birth and death >= birth or Infinity)'));
});
test('Betti query rejects NaN and reads infinite endpoints off the diagram', () => {
  const D = persistence(simplex);
  assert.throws(() => bettiNumbers(D, NaN), range('t must not be NaN'));
  assert.throws(() => bettiCurve(D, [0,NaN]), range('grid[1] must not be NaN'));
  // One entry per dimension of the diagram (0.2 returned [] below the first simplex).
  assert.deepEqual(Array.from(bettiNumbers(D, -Infinity)), [0]);
  assert.deepEqual(Array.from(bettiNumbers(D, 0)), [1]);
  assert.deepEqual(Array.from(bettiNumbers(D, 1e308)), [1]);
});
test('Betti query at t = Infinity counts the essential class (rank of H_0 of the whole complex)', () => {
  const D = persistence(simplex);
  assert.deepEqual(Array.from(bettiNumbers(D, Infinity)), [1]);
  // One curve per dimension (here only dimension 0), over the two grid values.
  assert.deepEqual(bettiCurve(D, [-Infinity,Infinity]).map(c => Array.from(c)), [[0, 1]]);
});
