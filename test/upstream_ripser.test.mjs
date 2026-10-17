import { test, describe } from 'node:test';
import assert from 'node:assert';
import { readFileSync, readdirSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import * as tda from '@topolab/tda-wasm';

await tda.load();

const __dirname = dirname(fileURLToPath(import.meta.url));
const FIXTURES_DIR = join(__dirname, 'fixtures', 'upstream', 'ripser');

function sortPairs(pairs) {
  return [...pairs].sort((a, b) => {
    if (a[0] !== b[0]) return a[0] - b[0];
    const ad = a[1] === 'Infinity' ? Infinity : a[1];
    const bd = b[1] === 'Infinity' ? Infinity : b[1];
    return ad - bd;
  });
}

function parseWasmDiagram(res) {
  return res.pairs.map((p) => {
    const list = [];
    for (let i = 0; i < p.length; i += 2) {
      const birth = p[i];
      const death = p[i + 1] === Infinity ? 'Infinity' : p[i + 1];
      list.push([birth, death]);
    }
    return sortPairs(list);
  });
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

describe('Upstream Ripser and ripser.py test suite', () => {
  const manifest = JSON.parse(readFileSync(join(FIXTURES_DIR, 'MANIFEST.json'), 'utf8'));

  for (const caseName of manifest.legacyCases) {
    test(`upstream ripser: ${caseName}`, () => {
      const caseData = JSON.parse(readFileSync(join(FIXTURES_DIR, `${caseName}.json`), 'utf8'));
      const input = caseData.input;
      let res;
      if (input.type === 'distance_matrix') {
        const n = input.n;
        const flat = new Float64Array(n * n);
        for (let i = 0; i < n; i++) {
          for (let j = 0; j < n; j++) {
            flat[i * n + j] = input.matrix[i][j];
          }
        }
        res = tda.ripsPersistence(
          { distances: flat, n },
          { maxDim: input.maxDim ?? 1, coeff: input.coeff ?? 2, maxEdgeLength: input.maxEdgeLength ?? Infinity }
        );
      } else if (input.type === 'point_cloud') {
        const d = input.d;
        const coords = Float64Array.from(input.coords.flat());
        res = tda.ripsPersistence(
          { coords, d },
          { maxDim: input.maxDim ?? 1, coeff: input.coeff ?? 2, maxEdgeLength: input.maxEdgeLength ?? Infinity }
        );
      } else {
        throw new Error(`Unsupported input type: ${input.type}`);
      }

      const actualDiagrams = parseWasmDiagram(res);
      assertDiagramsMatch(actualDiagrams, caseData.expected.diagrams, caseData.tolerance, caseName);
    });
  }
});

import { registerObservations } from './upstream_observed_helpers.mjs';
registerObservations('ripser');
