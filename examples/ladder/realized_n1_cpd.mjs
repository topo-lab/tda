#!/usr/bin/env node
/**
 * A computed connected persistence diagram with a line segment with negative multiplicity.
 *
 * Point clouds rarely produce non-interval summands ([26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023) §6.1.1
 * measures 0.03–0.1 % on CL(4)), so this example builds a filtration on
 * purpose: `realizeModule` (test/fixtures/ladder_filtrations.mjs) turns the
 * Explorer record's representative of N1 — the non-interval indecomposable of
 * CL(4) with dimension vector top 0 1 2 1 / bottom 0 0 1 1 (Figure 15) — into a
 * 2-complex whose H_1 is N1: a loop per basis vector, a disc per relation.
 * The engine then computes, from the filtration alone, the exact
 * decomposition (N1, nothing else) and the connected persistence diagram,
 * whose line segment (2, 4) — (3, 5) has multiplicity −1: by Proposition 6.2 a
 * negative δ witnesses a non-interval summand, and its upper endpoint (2, 4)
 * is at no point of the upper diagram (Remark 4.8).
 *
 * Over GF(5): the record's N1 is a brick over GF(p) for p ≥ 5 but splits over
 * GF(2) (docs/LADDER.md).
 *
 *   npm run build && node examples/ladder/realized_n1_cpd.mjs
 */
import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, relative } from 'node:path';
import { fileURLToPath } from 'node:url';
import { load, intervalApproximation, connectedPersistenceDiagram, decomposeCL4 } from '@topolab/tda/ladder';
import { realizeModule, recordArrows } from '../../test/fixtures/ladder_filtrations.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const root = join(here, '../..');
const out = join(here, 'cpd_realized_N1.json');
const coeff = 5;

await load();
const record = JSON.parse(readFileSync(join(root, 'rust/tda-core/tests/fixtures/ladder/cl4_courses.json'), 'utf8'));
const n1 = record.nonIntervalModules.find((m) => m.name === 'N1');
const filtration = realizeModule(4, n1.dims, recordArrows(n1));

const decomposition = decomposeCL4(filtration, { dim: 1, coeff });
const approx = intervalApproximation(filtration, { dim: 1, coeff });
const cpd = connectedPersistenceDiagram(approx, {
  title: 'Connected persistence diagram of a filtration whose H_1 is the non-interval N1 of CL(4)',
  provenance:
    `Computed, not drawn: a ${filtration.simplices.length}-simplex 2-complex built so that its H_1 is N1 ` +
    '(the representative in cl4_courses.json; loops for basis vectors, discs for relations), H_1 over GF(5) by @topolab/tda/ladder. ' +
    'The filtration is constructed, not measured from data.',
  rows: { 1: 'the lower row of the constructed filtration', 2: 'the upper row of the constructed filtration' },
  generator: `examples/ladder/realized_n1_cpd.mjs (${relative(root, out)})`,
});
writeFileSync(out, `${JSON.stringify(cpd, null, 2)}\n`);

const show = (p) => `(${p.birth}, ${p.death})×${p.multiplicity}`;
console.log(`N1 realized: ${filtration.simplices.length} simplices; CL(4) decomposition over GF(${coeff}): ${decomposition.summands.map((s) => `${s.name}×${s.multiplicity}`).join(' + ')}`);
console.log(`  upper ${cpd.upper.map(show).join(' ')}; lower ${cpd.lower.map(show).join(' ')}`);
console.log(`  line segments ${cpd.lineSegments.map((c) => `${show({ ...c.upper, multiplicity: c.multiplicity })} — (${c.lower.birth}, ${c.lower.death})`).join('  ')}`);
console.log(`  wrote ${relative(process.cwd(), out)}`);
