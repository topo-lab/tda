import { spawnSync } from 'node:child_process';
import assert from 'node:assert/strict';
import { fileURLToPath } from 'node:url';
import { GudhiPersistentCohomology, materialize, flatComplexStats } from '../dist/index.js';
const engine = new GudhiPersistentCohomology();
await engine.initialize();
const cases = [];
let seed = 20261004;
const random = () => { seed = (Math.imul(seed,1664525)+1013904223) >>> 0; return seed / 2**32; };
try {
  for (const dimension of [2,3]) for (const alpha of [0,0.3,0.5,0.7,1]) for (let trial=0; trial<4; trial++) {
    const points = Array.from({length:6*dimension}, () => Math.round(random()*16)/8);
    if (trial===0) points.splice(5*dimension, dimension, ...points.slice(0,dimension));
    const box = engine.computeBoxFiltration(points,dimension,0.25,alpha,8,3,true);
    // The verifier reads the object form: the simplex list, the vertex count,
    // the dimension and the extras.
    const { vertices, offsets, filtrations, ...extras } = box;
    cases.push({result:{...extras, ...flatComplexStats(box), simplices:materialize(box)}, maxDimension:3});
  }
} finally { engine.dispose(); }
const verifier = fileURLToPath(new URL('./verify_box_nerve.py', import.meta.url));
function check(input) { return spawnSync(process.env.PYTHON ?? 'python3', [verifier], {input:JSON.stringify(input),encoding:'utf8',timeout:30000}); }
const result = check(cases);
assert.equal(result.status, 0, result.error?.message ?? result.stderr);
console.log(result.stdout.trim());
// Check that the oracle is capable of rejecting incomplete and corrupt output.
const missing = structuredClone(cases.slice(0,1));
missing[0].result.simplices.pop();
assert.notEqual(check(missing).status, 0, 'oracle accepted a missing simplex');
const wrongBirth = structuredClone(cases.slice(0,1));
wrongBirth[0].result.simplices[0].filtration += 0.25;
assert.notEqual(check(wrongBirth).status, 0, 'oracle accepted a wrong birth');
assert.notEqual(check([]).status, 0, 'oracle accepted zero cases');
console.log('negative controls: missing simplex, incorrect birth, empty audit rejected');
