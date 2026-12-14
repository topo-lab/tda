import {test} from 'node:test';
import assert from 'node:assert/strict';
import {load, module as raw} from '../dist/load.js';
test('a valid finite ratio can give a singular shape and an ordinary engine error',async()=>{
 await load();
 const x=Float64Array.of(0,0,2,0);
 const fit=ratio=>raw().computeEllipsoidGeometry(x,2,2,ratio);
 // The frame is aligned with the axes. Squaring the short semi-axis
 // rounds to zero. The second pivot of diag(1,0) fails Cholesky.
 const extreme=2**600;
 assert.equal((1/extreme)**2,0);
 assert.throws(()=>fit(extreme),e=>{
  assert.equal(e.constructor,Error);
  assert.equal(e.message,'ellipsoid_complex: a fitted ellipsoid is too thin for double precision (its shape matrix is not positive definite); use a smaller axes ratio');
  return true;
 });
 assert.deepEqual(Array.from(fit(4),x=>x===0?0:x),[0,0,1,0,0,1,1,0.25,2,0,1,0,0,1,1,0.25]);
});
