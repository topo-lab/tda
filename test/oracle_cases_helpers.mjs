import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
// The evaluation and the checks are shared with the suites of permissively
// licensed upstream cases (test/upstream_*.test.mjs).
import { evaluateObservation, checkObservation } from './upstream_observed_helpers.mjs';
export { evaluateObservation, checkObservation };

/**
 * Registers the cases of test/fixtures/oracle_inputs/<suite>/ (written by
 * scripts/generate_oracle_inputs.py): an integrity test, then one test per case.
 * A case with `ourCurrentOutput` is a known disagreement between the oracle
 * tool and the independent reference: it asserts this package's output.
 */
export function registerOracleSuite(suite) {
  const root = new URL(`./fixtures/oracle_inputs/${suite}/`, import.meta.url);
  const manifest = JSON.parse(readFileSync(new URL('MANIFEST.json', root)));
  const cases = JSON.parse(readFileSync(new URL('cases.json', root)));
  test(`${suite}: manifest and case integrity`, () => {
    assert.equal(manifest.suite, suite);
    assert.equal(manifest.inputsCopiedFromOtherProjects, false);
    assert.equal(manifest.generator, 'scripts/generate_oracle_inputs.py');
    assert.equal(new Set(cases.map(c => c.id)).size, cases.length, 'unique ids');
    assert.deepEqual(manifest.cases.map(c => c.id), cases.map(c => c.id), 'the manifest lists every case');
    for (const c of cases) {
      assert.ok(c.oracle && c.tolerance.reason && c.expected !== undefined, c.id);
      assert.ok(Number.isFinite(c.tolerance.relative) && c.tolerance.relative >= 0, c.id);
      assert.ok(Number.isFinite(c.tolerance.absolute) && c.tolerance.absolute >= 0, c.id);
      if (c.ourCurrentOutput) assert.ok(c.analysis && Object.hasOwn(c, 'upstreamObserved') && c.exactReference, c.id);
      if (c.input.selectedDimensions) for (const field of ['expected', 'upstreamObserved', 'exactReference']) {
        if (Array.isArray(c[field])) c[field].forEach((rows, dim) => {
          assert.ok(!rows.length || c.input.selectedDimensions.includes(dim),
            `${c.id}: selectedDimensions hides nonempty ${field} H${dim}`);
        });
      }
    }
  });
  for (const c of cases) test(`${suite}: ${c.id}${c.ourCurrentOutput ? ' (known disagreement)' : ''}`, () => {
    checkObservation(c, evaluateObservation(c));
  });
}
