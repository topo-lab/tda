import { after, before, test } from 'node:test';
import assert from 'node:assert/strict';
import { GudhiPersistentCohomology, flatten } from '../dist/index.js';
let engine;
const diagram = [{dimension:1,birth:0,death:1}];
const simplex = flatten([{vertices:[0],filtration:0}]);
before(async () => { engine = new GudhiPersistentCohomology(); await engine.initialize(); });
after(() => engine.dispose());

test('landscape rejects invalid levels, evaluation points and diagram values', () => {
  for (const level of [NaN, Infinity, 1.5]) assert.throws(() => engine.computePersistenceLandscape(diagram, level, [0.5]), /level/i);
  for (const point of [NaN, Infinity, -Infinity]) assert.throws(() => engine.computePersistenceLandscape(diagram, 1, [point]), /finite/i);
  for (const pair of [{dimension:1,birth:NaN,death:1},{dimension:1,birth:0,death:NaN},{dimension:1,birth:2,death:1}]) assert.throws(() => engine.computePersistenceLandscape([pair], 1, [0.5]), /pair|diagram|birth|death/i);
});
test('image rejects invalid pixel dimensions, bandwidth, exponent and bounds', () => {
  for (const resolution of [NaN, Infinity, 1.5, [2, NaN], [2, 1.5], 2 ** 31]) assert.throws(() => engine.computePersistenceImage(diagram, resolution, 'auto'), /Resolution/);
  for (const sigma of [NaN, Infinity]) assert.throws(() => engine.computePersistenceImage(diagram, 2, 'auto', sigma), /Sigma/);
  for (const power of [NaN, Infinity]) assert.throws(() => engine.computePersistenceImage(diagram, 2, 'auto', 0.1, power), /weightPower/);
  for (const bounds of [{birthMin:2,birthMax:1,persMin:0,persMax:1},{birthMin:0,birthMax:1,persMin:1,persMax:1},{birthMin:NaN,birthMax:1,persMin:0,persMax:1}]) assert.throws(() => engine.computePersistenceImage(diagram, 2, bounds), /bounds/i);
});
test('essential-only image needs explicit finite bounds, then returns a zero image', () => {
  const pairs = [{dimension:0,birth:0,death:Infinity}];
  assert.throws(() => engine.computePersistenceImage(pairs, 2, 'auto'), /finite.*pair|explicit.*bounds/i);
  assert.deepEqual(engine.computePersistenceImage(pairs, 2, {birthMin:0,birthMax:1,persMin:0,persMax:1}).image, [0,0,0,0]);
});
test('Betti query rejects NaN and preserves infinite filtration endpoints', () => {
  assert.throws(() => engine.computeBettiNumbers(simplex, NaN), /NaN/i);
  assert.throws(() => engine.computeBettiCurve(simplex, [0,NaN]), /NaN/i);
  assert.deepEqual(Array.from(engine.computeBettiNumbers(simplex, Infinity)), [1]);
  assert.deepEqual(Array.from(engine.computeBettiNumbers(simplex, -Infinity)), []);
  // One curve per dimension (here only dimension 0), over the two grid values.
  assert.deepEqual(engine.computeBettiCurve(simplex, [-Infinity,Infinity]).map(c => Array.from(c)), [[0, 1]]);
});
