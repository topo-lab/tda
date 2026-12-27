// Supplemental probe run against both release and instrumented bits.
// Refuse precisely one host-side copy. Call through the real Rust/JS boundary.
import {test} from 'node:test';
import assert from 'node:assert/strict';
import {load, module as raw} from '../dist/load.js';
await load();
const w=raw();
const v=Int32Array.of(0,1,0,1), o=Uint32Array.of(0,1,2,4), f=Float64Array.of(0,0,2);
const dims=Uint32Array.of(1), values=Float64Array.of(3);
const pairs=()=>w.getPersistentPairs(v,o,f,3);
const cube=()=>w.cubicalComplexFlat(dims,values);
// Two vertices joined at time two, and one closed interval at time three.
const diagram={pairs:Float64Array.of(0,0,2,0,0,Infinity),simplexOffsets:Uint32Array.of(0,1,3,4,4),vertices:Int32Array.of(1,0,1,0)};
const interval={cells:Uint32Array.of(0,2,1),dimensions:Uint8Array.of(0,0,1),filtrations:Float64Array.of(3,3,3)};
for(const [run,expected] of [[pairs,diagram],[cube,interval]]) {
 for (const [key,value] of Object.entries(expected)) {
  const type=value.constructor;
  for (const failure of [RangeError,TypeError]) {
   test(key+' after '+failure.name,()=>{
    assert.deepEqual(run(),expected);
    const cause = new failure('refused');
    let caught, triggered=0;
    const orig=RangeError, errors=[];
    try {
     globalThis.RangeError=new Proxy(orig,{construct(target,args){
      const error=Reflect.construct(target,args);
      errors.push(error);
      return error;
     }});
     globalThis[type.name]=new Proxy(type,{construct(target,args) {
      if(args.length===1 && args[0] instanceof type) {
       triggered++;
       throw cause;
      }
      return Reflect.construct(target,args);
     }});
     run();
    } catch (error) {caught=error;}
    finally {globalThis[type.name]=type;globalThis.RangeError=orig;}
    assert.equal(triggered,1);
    if(failure===RangeError){
     assert.ok(caught instanceof RangeError);
     const internal=errors.find(e=>e.message==='allocation failed');
     assert.equal(internal.message,'allocation failed');
     assert.equal(internal.code,'TOO_LARGE');
     assert.deepEqual(internal.details,{phase:'output-copy',requestedBytes:value.byteLength});
     const name=run===cube?'cubicalComplex':'getPersistentPairs';
     assert.ok(caught.message.startsWith(name+': input too large for WebAssembly memory while building output-copy; '+value.byteLength.toFixed(2)+' bytes requested;'));
     assert.equal(caught.code,'TOO_LARGE');
     assert.equal(caught.details.function,name);
     assert.equal(caught.details.phase,'output-copy');
     assert.equal(caught.details.requestedBytes,value.byteLength);
     assert.deepEqual(caught.details.input,run===cube?{shape:[1],cells:1}:{vertices:4,offsets:4,filtrations:3});
     assert.equal(caught.details.limitBytes,2**32);
    } else assert.equal(caught,cause);
    assert.deepEqual(run(),expected);
   });
  }
 }
}

// Two points at distance two: two vertices and an edge, two intervals in H0.
const alphaPoints = Float64Array.of(0,0,0,0, 2,0,0,0);
const pipeline = complex => w.weightedAlphaPipeline(alphaPoints, 0, 2, complex, NaN, 0);
const rows = [[Int32Array,4,'vertices'], [Uint32Array,4,'offsets'], [Float64Array,3,'filtrations']];
const grouped = [Float64Array,4,'groupedPairs'];
assert.deepEqual(pipeline(false).groupedPairs[0], Float64Array.of(-0,1,-0,Infinity));
for (const [call, run, arrays] of [
  ['the alpha diagram', () => pipeline(false), [grouped]],
  ['the alpha diagram with its complex', () => pipeline(true), [...rows, grouped]],
  ['the alpha complex', () => w.weightedAlphaComplexFlat(alphaPoints, 0, NaN), rows],
  ['the Delaunay–Čech complex', () => w.delaunayCechComplexFlat(Float64Array.of(0,2), 1, 2, 1, NaN), rows],
]) for (const [type, length, name] of arrays) {
  for (const failure of [RangeError,TypeError]) {
    test(call+' recovers after '+failure.name+' for '+name, () => {
      const expected = run();
      const cause = new failure('refused');
      let caught, count = 0;
      try {
        // An array is made by its length and filled, or copied from a view.
        globalThis[type.name] = new Proxy(type, {construct(target,args) {
          if (args.length === 1 && (args[0] instanceof type ? args[0].length : args[0]) === length) {
            count++;
            throw cause;
          }
          return Reflect.construct(target,args);
        }});
        run();
      } catch (error) { caught = error; }
      finally { globalThis[type.name] = type; }
      assert.equal(count,1);
      if (failure === TypeError) assert.equal(caught,cause);
      else {
        assert.equal(caught.code,'TOO_LARGE');
        assert.equal(caught.details.phase,'output-copy');
        assert.equal(caught.details.requestedBytes,length * type.BYTES_PER_ELEMENT);
      }
      assert.deepEqual(run(),expected);
    });
  }
}
