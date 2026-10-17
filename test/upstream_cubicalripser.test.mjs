import { test, describe } from 'node:test';
import assert from 'node:assert';
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import * as tda from '@topolab/tda-wasm';

await tda.load();

const __dirname = dirname(fileURLToPath(import.meta.url));
const FIXTURES_DIR = join(__dirname, 'fixtures', 'upstream', 'cubicalripser');

function sortPairs(pairs) {
  return [...pairs].sort((a, b) => {
    if (a[0] !== b[0]) return a[0] - b[0];
    const ad = a[1] === 'Infinity' ? Infinity : a[1];
    const bd = b[1] === 'Infinity' ? Infinity : b[1];
    return ad - bd;
  });
}

function parseWasmDiagram(res, maxDim) {
  const out = [];
  for (let d = 0; d <= maxDim; d++) {
    const list = [];
    const p = res.pairs[d];
    if (p) {
      for (let i = 0; i < p.length; i += 2) {
        const birth = p[i];
        const death = p[i + 1] === Infinity ? 'Infinity' : p[i + 1];
        list.push([birth, death]);
      }
    }
    out.push(sortPairs(list));
  }
  return out;
}

function assertDiagramsMatch(actual, expected, tol, name) {
  assert.strictEqual(actual.length, expected.length, `${name}: number of homology dimensions matches`);
  for (let d = 0; d < expected.length; d++) {
    const actD = actual[d];
    const expD = sortPairs(expected[d]);
    assert.strictEqual(actD.length, expD.length, `${name} (dim ${d}): pair count matches (${actD.length} vs ${expD.length})`);
    for (let i = 0; i < expD.length; i++) {
      const [ab, ad] = actD[i];
      const [eb, ed] = expD[i];
      if (tol === 'exact') {
        assert.strictEqual(ab, eb, `${name} (dim ${d}, pair ${i}): birth exact match`);
        assert.strictEqual(ad, ed, `${name} (dim ${d}, pair ${i}): death exact match`);
      } else {
        const numTol = Number(tol);
        assert.ok(Math.abs(ab - eb) <= numTol, `${name} (dim ${d}, pair ${i}): birth ${ab} vs ${eb} within tol ${numTol}`);
        if (ed === 'Infinity') {
          assert.strictEqual(ad, 'Infinity', `${name} (dim ${d}, pair ${i}): death is Infinity`);
        } else {
          assert.ok(Math.abs(ad - ed) <= numTol, `${name} (dim ${d}, pair ${i}): death ${ad} vs ${ed} within tol ${numTol}`);
        }
      }
    }
  }
}

describe('Upstream CubicalRipser test suite', () => {
  const manifest = JSON.parse(readFileSync(join(FIXTURES_DIR, 'MANIFEST.json'), 'utf8'));

  for (const caseName of manifest.legacyCases) {
    test(`upstream cubicalripser: ${caseName}`, () => {
      const caseData = JSON.parse(readFileSync(join(FIXTURES_DIR, `${caseName}.json`), 'utf8'));
      const input = caseData.input;
      const opts = input.construction === 'V' ? { construction: 'V' } : {};
      const res = tda.cubicalPersistence(
        { values: Float64Array.from(input.values), shape: input.shape },
        opts
      );

      const actualDiagrams = parseWasmDiagram(res, input.maxDim ?? (input.shape.length - 1));
      assertDiagramsMatch(actualDiagrams, caseData.expected.diagrams, caseData.tolerance, caseName);
    });
  }
});

import { registerObservations } from './upstream_observed_helpers.mjs';
registerObservations('cubicalripser');
