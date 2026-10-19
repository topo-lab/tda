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
