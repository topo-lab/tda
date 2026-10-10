/**
 * The README API Reference is generated from src/persistent_cohomology.ts.
 * These tests fail when it is stale, so a new or renamed wrapper method cannot
 * land without the reference following it.
 */

import { readFileSync } from 'node:fs';
import { test } from 'node:test';
import assert from 'node:assert/strict';

import {
  generate,
  spliceReadme,
  BEGIN_MARKER,
  END_MARKER
} from '../scripts/gen-api-reference.mjs';

const readmePath = new URL('../README.md', import.meta.url);
const readme = readFileSync(readmePath, 'utf8');

test('README API Reference matches the generated output', () => {
  const { section } = generate();
  const expected = spliceReadme(readme, section);
  assert.equal(
    readme,
    expected,
    'README.md API Reference is stale. Run `npm run docs:api` and commit the result.'
  );
});

test('README API Reference carries the generated-section markers exactly once', () => {
  assert.equal(readme.split(BEGIN_MARKER).length - 1, 1);
  assert.equal(readme.split(END_MARKER).length - 1, 1);
  assert.ok(readme.indexOf(BEGIN_MARKER) < readme.indexOf(END_MARKER));
});

test('every public wrapper method appears in the README', () => {
  const { section, count } = generate();
  // 68 until the flat API merged the seven *Flat twins and computePersistenceFlat
  // into the methods they shadowed (2026-10-05); 65 with computeDelaunayCechComplex
  // and its Flat, Pipeline and Handle forms; 62 since the integration merged
  // the three Čech builders' *Flat twins into them; 60 since GUDHI left the
  // module and computeZigzagPersistenceFast / computeFilteredZigzagPersistenceFast
  // were folded into computeZigzagPersistence / computeFilteredZigzagPersistence;
  // 61 with computeCoupledAlphaComplex2D (2026-10-10).
  assert.equal(count, 61, 'public method count changed; update this expectation deliberately');

  const documented = [...section.matchAll(/^##### `([A-Za-z0-9_]+)\(/gm)].map((m) => m[1]);
  assert.equal(documented.length, count);
  assert.equal(new Set(documented).size, count, 'a method is documented twice');

  for (const name of documented) {
    assert.ok(readme.includes(`##### \`${name}(`), `${name} is missing from README.md`);
  }
});

test('the reference covers the methods the hand-written section used to omit', () => {
  // These were public and undocumented before the reference was generated
  // (computeRipsPersistence* replaced computeRipsPersistenceRipser* and
  // computeRipsComplexPersistence on 2026-10-05, and
  // computeRipsPersistenceWithRepresentatives* replaced
  // computeRipsPersistenceRipserWithRepresentatives* the same day).
  const previouslyMissing = [
    'computeRipsPersistence',
    'computeRipsPersistenceFromDistanceMatrix',
    'computeRipsPersistenceWithRepresentatives',
    'computeRipsPersistenceWithRepresentativesFromDistanceMatrix',
    'computeVolumeOptimalCycle',
    'computeVolumeOptimalCyclesMergeTree'
  ];
  for (const name of previouslyMissing) {
    assert.ok(readme.includes(`##### \`${name}(`), `${name} is missing from README.md`);
  }
});

test('the README does not document methods the wrapper does not have', () => {
  // These three exist on the raw WASM module interface only; the hand-written
  // section listed them as if they were wrapper methods.
  for (const name of ['filterByLifetime', 'getPersistencePairsByDimension', 'getEssentialPairs']) {
    assert.ok(
      !readme.includes(`##### \`${name}(`),
      `${name} is not a method of GudhiPersistentCohomology`
    );
  }
});
