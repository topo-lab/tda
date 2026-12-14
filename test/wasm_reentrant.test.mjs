import {test} from 'node:test';
import assert from 'node:assert/strict';
import {load,module as raw} from '../dist/load.js';
// A fresh process has no strings in the instance's result-key cache.
// The decoder can execute JS. Make the inner call populate the same keys
// before the outer call has finished inserting the first one.
test('nested result during key decoding has independent storage and the same single edge',async()=>{
 await load();
 const w=raw();
 const call=()=>w.ripsComplexFlat(Float64Array.of(0,0,2,0),2,2,1);
 const expected={vertices:Int32Array.of(0,1,0,1),offsets:Uint32Array.of(0,1,2,4),filtrations:Float64Array.of(0,0,2)};
 const orig=TextDecoder.prototype.decode;
 let nested,outer,calls=0,inside=false;
 try{
  TextDecoder.prototype.decode=function(...args){
   const value=Reflect.apply(orig,this,args);
   if(value==='vertices'&&!inside){
    inside=true;
    calls++;
    nested=call();
    inside=false;
   }
   return value;
  };
  outer=call();
  assert.equal(calls,1);
  assert.deepEqual(outer,expected);
  assert.deepEqual(nested,expected);
  nested.vertices[0]=99;
  assert.deepEqual(outer,expected);
  assert.deepEqual(call(),expected);
  assert.equal(calls,1);
 }finally{TextDecoder.prototype.decode=orig;}
});
