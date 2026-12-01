/**
 * Integration test of the bifiltration and FIRep figure (BifiltrationFirepExample.tsx): for every pair of grades
 * the sliders reach, the figure's own call in both forms against the module worked out on paper: H1 is 1 where the
 * boundary is present and neither filling is; ξ₀ at (0, 0), ξ₁ at the minimal fillings (ordered by y, then x),
 * ξ₂ at their join when they are incomparable.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import * as tda from "@topolab/tda";
import {
  GRADE_MAX,
  below,
  computeTriangleModule,
  expectedDimension,
  gradesText,
  sameModule,
  type Grade,
} from "../../src/tda-docs/examples/bifiltration-firep-example.ts";
import { dimensionAt } from "../../src/tda-docs/examples/two-parameter-example.ts";

await tda.load();

const grades: Grade[] = [];
for (let x = 0; x <= GRADE_MAX; x++) for (let y = 0; y <= GRADE_MAX; y++) grades.push([x, y]);

const key = (g: Grade) => `(${g[0]}, ${g[1]})`;

test("both forms give the module on paper, for all 256 pairs of grades", () => {
  for (const first of grades)
    for (const second of grades) {
      const b = computeTriangleModule(tda, "bifiltration", first, second);
      const f = computeTriangleModule(tda, "firep", first, second);
      const label = `${key(first)} ${key(second)}`;
      assert.ok(sameModule(b, f), label);
      for (let x = 0; x <= GRADE_MAX + 1; x++)
        for (let y = 0; y <= GRADE_MAX + 1; y++)
          assert.equal(
            dimensionAt(b.betti.xs, b.betti.ys, b.betti.hilbert, x, y),
            expectedDimension(first, second, x, y),
            `${label} at (${x}, ${y})`,
          );
      const zero = below(first, [0, 0]) || below(second, [0, 0]);
      const minimal = (
        below(first, second) ? [first] : below(second, first) ? [second] : [first, second]
      ).sort((a, b) => a[1] - b[1] || a[0] - b[0]);
      const join: Grade = [Math.max(first[0], second[0]), Math.max(first[1], second[1])];
      assert.equal(gradesText(b.betti.b0), zero ? "none" : "(0, 0)", label);
      assert.equal(gradesText(b.betti.b1), zero ? "none" : minimal.map(key).join(", "), label);
      assert.equal(gradesText(b.betti.b2), zero || minimal.length === 1 ? "none" : key(join), label);
    }
});

test("the default view: ξ₁ at (3, 1) and (1, 2), ξ₂ at (3, 2), and RIVET's example in the guide", () => {
  const d = computeTriangleModule(tda, "bifiltration", [3, 1], [1, 2]);
  assert.equal(gradesText(d.betti.b0), "(0, 0)");
  assert.equal(gradesText(d.betti.b1), "(3, 1), (1, 2)");
  assert.equal(gradesText(d.betti.b2), "(3, 2)");
  // The FIRep of the guide's RIVET example is this figure's with the fillings at (1, 0) and (0, 1).
  const text = `--datatype firep\n2 3 3\n1 0 ; 0 1 2\n0 1 ; 0 1 2\n0 0 ; 1 2\n0 0 ; 0 2\n0 0 ; 0 1`;
  const rivet = tda.bigradedBetti(tda.rivetPresentation(text, { degree: 1 }));
  const fig = computeTriangleModule(tda, "firep", [1, 0], [0, 1]).betti;
  assert.deepEqual(Array.from(fig.b1), Array.from(rivet.b1));
  assert.deepEqual(Array.from(fig.b2), Array.from(rivet.b2));
});
