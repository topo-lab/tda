import {test} from 'node:test';
import assert from 'node:assert/strict';
import * as api from '../dist/index.js';
await api.load();
const records = Float64Array.of(0,0,0,0,0, 0,1,0,1,0, 0,2,1,2,2,0,1, 1,2,0,3,0);
test('packed zigzag input agrees with operations without constructing operation objects', () => {
  const ops = [api.insertOp(0,[],0,0), api.insertOp(1,[],0,1), api.insertOp(2,[0,1],1,2), api.removeOp(2,3)];
  assert.deepEqual(api.zigzagPersistence({records, withValues:true}),api.zigzagPersistence(ops));
  assert.deepEqual(api.zigzagPersistence({records}),api.zigzagPersistence(ops.map(({value,...op})=>op)));
});
test('packed zigzag validates truncated records and values through the engine',()=>{
  assert.throws(()=>api.zigzagPersistence({records:Float64Array.of(0),withValues:true}),RangeError);
});

import {module as engine} from '../dist/load.js';
test('packed zigzag rejects malformed counts and engine-invalid operations',()=>{
  for(const records of [Float64Array.of(0,0,0,0,-1),Float64Array.of(0,0,0,0,0.5),Float64Array.of(0,0,0,0,2),Float64Array.of(1,0,0,0,0)]) {
    assert.throws(()=>api.zigzagPersistence({records}),RangeError);
  }
  assert.throws(()=>api.zigzagPersistence({records,withValues:'yes'}),TypeError);
});
test('object zigzag refuses before a host-sized record conversion',()=>{
  // A sparse array exercises the preflight without allocating millions of objects.
  const ops = new Array(27_000_000);
  assert.throws(()=>api.zigzagPersistence(ops),e=>{
    assert.equal(e.code,'TOO_LARGE');
    assert.equal(e.details.function,'zigzagPersistence');
    assert.equal(e.details.phase,'input-conversion');
    assert.equal(e.details.input.operations,ops.length);
    assert.equal(e.details.requestedBytes,ops.length*5*8);
    assert.equal(e.details.limitBytes,1_073_741_824);
    return true;
  });
  assert.equal(api.ripsPersistence({coords:Float64Array.of(0,0),d:2}).pairs[0].length,2);
});
