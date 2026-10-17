import { test } from 'node:test';
import assert from 'node:assert';
import * as fs from 'node:fs';
import * as path from 'node:path';
import * as tda from '@topolab/tda-wasm';

await tda.load();

const FIXTURES_DIR = path.resolve('test/fixtures/upstream/hera');

function mapInf(val) {
  if (val === 'inf' || val === '+inf') return Infinity;
  if (val === '-inf') return -Infinity;
  return val;
}

function parseDiagram(arr) {
  return arr.map(mapInf);
}

function readFixture(filename) {
  const filepath = path.join(FIXTURES_DIR, filename);
  return JSON.parse(fs.readFileSync(filepath, 'utf8'));
}

test('Hera upstream - bottleneck simple cases', () => {
  const cases = readFixture('bottleneck_simple.json');
  for (const [name, c] of Object.entries(cases)) {
    const da = parseDiagram(c.diagram_a);
    const db = parseDiagram(c.diagram_b);
    const expected = mapInf(c.expected);
    const res = tda.diagramBottleneck(da, db);
    if (!Number.isFinite(expected)) {
      assert.strictEqual(
        res.distance,
        Infinity,
        `Case ${name} expected Infinity, got ${res.distance}`
      );
    } else {
      const diff = Math.abs(res.distance - expected);
      const tol = c.tolerance || 1e-12;
      assert.ok(
        diff <= tol,
        `Case ${name} failed: got ${res.distance}, expected ${expected}, diff ${diff} > ${tol}`
      );
    }
  }
});

test('Hera upstream - bottleneck file benchmark cases', () => {
  const cases = readFixture('bottleneck_files.json');
  for (const [name, c] of Object.entries(cases)) {
    const da = parseDiagram(c.diagram_a);
    const db = parseDiagram(c.diagram_b);
    const expected = mapInf(c.expected);
    const res = tda.diagramBottleneck(da, db);
    if (!Number.isFinite(expected)) {
      assert.strictEqual(
        res.distance,
        Infinity,
        `Case ${name} expected Infinity, got ${res.distance}`
      );
    } else {
      const diff = Math.abs(res.distance - expected);
      const tol = c.tolerance || 1e-4;
      assert.ok(
        diff <= tol,
        `Case ${name} failed: got ${res.distance}, expected ${expected}, diff ${diff} > ${tol}`
      );
    }
  }
});

test('Hera upstream - wasserstein simple cases', () => {
  const cases = readFixture('wasserstein_simple.json');
  for (const [name, c] of Object.entries(cases)) {
    const da = parseDiagram(c.diagram_a);
    const db = parseDiagram(c.diagram_b);
    const expected = mapInf(c.expected);
    const internalP = c.internal_p === 'infinity' ? Infinity : Number(c.internal_p);
    const res = tda.diagramWasserstein(da, db, {
      order: c.order,
      internalP,
    });
    if (!Number.isFinite(expected)) {
      assert.strictEqual(
        res.distance,
        Infinity,
        `Case ${name} expected Infinity, got ${res.distance}`
      );
    } else {
      const diff = Math.abs(res.distance - expected);
      const tol = c.tolerance || 1e-11;
      assert.ok(
        diff <= tol,
        `Case ${name} failed: got ${res.distance}, expected ${expected}, diff ${diff} > ${tol}`
      );
    }
  }
});

test('Hera upstream - wasserstein file benchmark cases', () => {
  const cases = readFixture('wasserstein_files.json');
  for (const [name, c] of Object.entries(cases)) {
    const da = parseDiagram(c.diagram_a);
    const db = parseDiagram(c.diagram_b);
    const expected = mapInf(c.expected);
    const internalP = c.internal_p === 'infinity' ? Infinity : Number(c.internal_p);
    const res = tda.diagramWasserstein(da, db, {
      order: c.order,
      internalP,
    });
    if (!Number.isFinite(expected)) {
      assert.strictEqual(
        res.distance,
        Infinity,
        `Case ${name} expected Infinity, got ${res.distance}`
      );
    } else {
      const diff = Math.abs(res.distance - expected);
      const tol = c.tolerance || 1e-4;
      assert.ok(
        diff <= tol,
        `Case ${name} failed: got ${res.distance}, expected ${expected}, diff ${diff} > ${tol}`
      );
    }
  }
});

import { registerObservations } from './upstream_observed_helpers.mjs';
registerObservations('hera');
