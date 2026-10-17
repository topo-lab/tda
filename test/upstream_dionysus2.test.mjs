import { test, describe } from 'node:test';
import assert from 'node:assert';
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import * as tda from '@topolab/tda-wasm';

await tda.load();

const __dirname = dirname(fileURLToPath(import.meta.url));
const FIXTURES_DIR = join(__dirname, 'fixtures', 'upstream', 'dionysus2');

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

function sortBars(bars) {
  return [...bars].sort((a, b) => {
    if (a.dimension !== b.dimension) return a.dimension - b.dimension;
    if (a.birth !== b.birth) return a.birth - b.birth;
    const ad = a.death === 'Infinity' ? Infinity : a.death;
    const bd = b.death === 'Infinity' ? Infinity : b.death;
    return ad - bd;
  });
}

describe('Upstream Dionysus 2 test suite', () => {
  const manifest = JSON.parse(readFileSync(join(FIXTURES_DIR, 'MANIFEST.json'), 'utf8'));

  for (const caseName of manifest.legacyCases) {
    test(`upstream dionysus2: ${caseName}`, () => {
      const caseData = JSON.parse(readFileSync(join(FIXTURES_DIR, `${caseName}.json`), 'utf8'));
      const input = caseData.input;

      if (input.type === 'bottleneck') {
        const dgm1 = Float64Array.from(
          input.diagram1.flatMap(([b, d]) => [b, d === 'Infinity' ? Infinity : d])
        );
        const dgm2 = Float64Array.from(
          input.diagram2.flatMap(([b, d]) => [b, d === 'Infinity' ? Infinity : d])
        );
        const res = tda.diagramBottleneck(dgm1, dgm2);
        assert.strictEqual(res.distance, caseData.expected.distance, `${caseName}: bottleneck distance matches`);
      } else if (input.type === 'point_cloud') {
        const coords = Float64Array.from(input.coords.flat());
        const res = tda.ripsPersistence(
          { coords, d: input.d },
          { maxDim: input.maxDim ?? 1, maxEdgeLength: input.maxEdgeLength ?? Infinity }
        );
        const actual = parseWasmDiagram(res, input.maxDim ?? 1);
        const expected = caseData.expected.diagrams.map(sortPairs);
        assert.deepStrictEqual(actual, expected, `${caseName}: diagram matches`);
      } else if (input.type === 'zigzag') {
        const ops = input.operations.map((op) => {
          if (op.op_type === 0) {
            return tda.insertOp(op.cell_id, op.boundary, op.dimension, op.value);
          } else {
            return tda.removeOp(op.cell_id, op.value);
          }
        });
        const res = tda.zigzagPersistence(ops);
        const actualBars = [];
        const pairsSource = res.pairs ?? res.indexPairs;
        pairsSource.forEach((pairs, dim) => {
          for (let i = 0; i < pairs.length; i += 2) {
            actualBars.push({
              dimension: dim,
              birth: pairs[i],
              death: pairs[i + 1] === Infinity ? 'Infinity' : pairs[i + 1]
            });
          }
        });
        assert.deepStrictEqual(sortBars(actualBars), sortBars(caseData.expected.bars), `${caseName}: zigzag bars match`);
      } else {
        throw new Error(`Unsupported input type: ${input.type}`);
      }
    });
  }
});

import { registerObservations } from './upstream_observed_helpers.mjs';
registerObservations('dionysus2');
