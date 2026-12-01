/**
 * Integration test of the prepared complex figure (PreparedComplexExample.tsx): its own queries (queryPrepared)
 * of a handle from @topolab/tda/experimental, checked against `persistence` on the plain complex, against the
 * homology of the projective plane (over GF(2): H1 and H2 of rank 1; over an odd prime: both 0), and against
 * `minPersistence` applied by hand to the full diagram.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import * as tda from "@topolab/tda";
import { prepareComplex } from "@topolab/tda/experimental";
import { COEFFS, queryPrepared, rp2Simplices } from "../../src/tda-docs/examples/prepared-complex-example.ts";

await tda.load();
const complex = tda.flatten(rp2Simplices());

test("the handle: 31 simplices on the 'value' scale; every query equals persistence of the plain complex", () => {
  const h = prepareComplex(complex);
  try {
    assert.equal(h.size, 31);
    assert.equal(h.scale, "value");
    for (const coeff of COEFFS)
      for (let mp = 0; mp <= 3; mp += 0.25) {
        const q = queryPrepared(tda, h, complex, coeff, mp);
        assert.equal(q.same, true, `coeff ${coeff} minPersistence ${mp}`);
        assert.ok(q.preparedMs >= 0 && q.plainMs >= 0);
      }
  } finally {
    h.dispose();
  }
  assert.equal(h.disposed, true);
});

test("over GF(2) one loop persists and the last triangle creates H2; over an odd prime it destroys the loop", () => {
  const h = prepareComplex(complex);
  try {
    const two = queryPrepared(tda, h, complex, 2, 0);
    assert.deepEqual(two.counts, [6, 10, 1]);
    assert.deepEqual(
      two.pairs.filter((p) => p.death === Infinity).map((p) => `${p.dim}:${p.birth}`),
      ["0:0", "1:2", "2:5.25"],
    );
    for (const p of [3, 5, 7]) {
      const odd = queryPrepared(tda, h, complex, p, 0);
      assert.deepEqual(odd.counts, [6, 10, 0]);
      assert.deepEqual(
        odd.pairs.filter((x) => x.dim === 1 && x.birth === 2).map((x) => x.death),
        [5.25],
      );
      assert.equal(odd.pairs.filter((x) => x.death === Infinity).length, 1);
    }
  } finally {
    h.dispose();
  }
});

test("minPersistence leaves out exactly the finite pairs with death − birth <= minPersistence", () => {
  const h = prepareComplex(complex);
  try {
    for (const coeff of [2, 3])
      for (const mp of [0.5, 1, 2, 3]) {
        const full = queryPrepared(tda, h, complex, coeff, 0).pairs;
        const want = full.filter((p) => p.death === Infinity || p.death - p.birth > mp);
        const got = queryPrepared(tda, h, complex, coeff, mp).pairs;
        assert.deepEqual(
          got.map((p) => `${p.dim}:${p.birth}:${p.death}`).sort(),
          want.map((p) => `${p.dim}:${p.birth}:${p.death}`).sort(),
          `coeff ${coeff} minPersistence ${mp}`,
        );
      }
    assert.deepEqual(queryPrepared(tda, h, complex, 2, 2).counts, [1, 6, 1]);
  } finally {
    h.dispose();
  }
});
