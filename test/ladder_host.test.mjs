// Host contracts of the actual generated loader, including advice shared
// with the main engine. A supplied failure record is not an observed OOM.
import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import * as ladder from '../dist/ladder/tda_ladder.js';
const bytes = readFileSync(new URL('../dist/ladder/tda_ladder_bg.wasm',import.meta.url));
const compiled = new WebAssembly.Module(bytes);
const u=(...x)=>Uint32Array.of(...x);
const single = [4,u(0,1),u(0),u(1),u(1),0,2];
const thin = () => ladder.ripsThinningModel(Float64Array.of(0,2),1,Uint8Array.of(1,0),Float64Array.of(1,2),1);

test('legacy calls warn, a default URL loads and a bad response cannot be retried as bytes', async t=>{
  const warn=t.mock.method(console,'warn',()=>{});
  assert.throws(()=>ladder.initSync(),TypeError);
  ladder.initSync(compiled);
  const version=ladder.version();
  ladder.__ladder_unload();
  await ladder.default(bytes);
  assert.equal(ladder.version(),version);
  assert.equal(warn.mock.callCount(),2);
  ladder.__ladder_unload();
  const bad=new Response(bytes,{headers:{'Content-Type':'text/plain'}});
  Object.defineProperty(bad,'type',{value:'opaque'});
  await assert.rejects(ladder.default({module_or_path:bad}),TypeError);
  assert.equal(warn.mock.callCount(),2);
  const fetch=t.mock.method(globalThis,'fetch',async url=>{
    assert.ok(url.pathname.endsWith('/dist/ladder/tda_ladder_bg.wasm'));
    return new Response(bytes,{headers:{'Content-Type':'application/wasm'}});
  });
  await ladder.default();
  assert.equal(fetch.mock.callCount(),1);
  assert.equal(ladder.version(),version);
  ladder.__ladder_unload();
});

test('a handle without advisory metadata still owns its output and releases it',()=>{
  ladder.initSync({module:compiled});
  const handles=[ladder.cl4Catalogue(),ladder.clnCatalogue(4),ladder.intervalApproximation(...single),ladder.decomposeCL4(...single),thin()];
  for(const handle of handles){
    const keys=Object.entries(Object.getOwnPropertyDescriptors(Object.getPrototypeOf(handle))).filter(([,d])=>d.get).map(([k])=>k);
    assert.ok(keys.length>0);
    const values=keys.map(k=>handle[k]);
    delete handle.__oomContext;
    assert.deepEqual(keys.map(k=>handle[k]),values);
    handle.free();
  }
  assert.throws(()=>ladder.ripsThinningModel(Float64Array.of(1),0,Uint8Array.of(0),Float64Array.of(1),1),/dim/i);
  const catalogue=ladder.clnCatalogue(1);
  assert.deepEqual(catalogue.names.split('\n'),['[1,1]_1','[1,1]_2','[1,1]_2 ⊔ [1,1]_1']);
  catalogue.free();
  ladder.__ladder_unload();
});

// A refusal can arrive while a property of the JS handle is read. Its
// function identifies a model, and its details supply the problem size.
// Exercise this shared protocol on the unmodified generated module.
function refuse(handle,fn,input,parameters,extra={}) {
  const fault=Object.assign(new Error('host capacity refusal'),{code:'TOO_LARGE',details:{
    phase:'result',requestedBytes:8192,input,parameters,...extra
  }});
  const denied=new Proxy(handle,{get(target,key,receiver){
    if(key==='__oomContext')return {function:fn,input};
    if(key==='__wbg_ptr')throw fault;
    return Reflect.get(target,key,receiver);
  }});
  let error;
  try { void denied.n; } catch(e){error=e;}
  assert.ok(error instanceof RangeError);
  assert.equal(error.code,'TOO_LARGE');
  assert.equal(error.details.function,fn);
  return error.details;
}

test('size estimates respect structural bounds, units and fixed parameters',()=>{
  ladder.initSync({module:compiled});
  const h=thin(), n=1000000, limit=ladder.__oom_status().limitBytes;
  const budget=(limit-ladder.__oom_status().memory.buffer.byteLength)/2;
  const skeleton={maxSimplexDim:1,maxEdgeLength:Infinity};
  const rips={maxDim:1,maxEdgeLength:Infinity,coeff:2};
  for(const [fn,i,p,unit,work] of [
    ['ripsPersistence',{points:n,dimension:3},rips,'points',x=>48*x*x+24*x],
    ['ripsPersistence',{rows:n},rips,'points',x=>56*x*x],
    ['ripsPersistence',{points:n},{maxEdgeLength:Infinity,coeff:2},'points',x=>48*x*x],
    ['cubicalComplex',{cells:n,shape:[1000,1000]}, {},'grid cells',x=>32*9*x],
    ['cubicalPersistence',{cells:n,shape:[1000,1000]}, {coeff:2},'grid cells',x=>32*9*x],
    ['cubicalPersistence',{cells:n,shape:[100,100,100]}, {coeff:2},'grid cells',x=>32*27*x],
    ['ripsComplex',{points:n,dimension:2},skeleton,'points',x=>64*x*(x+1)/2+16*x],
    ['ripsComplex',{points:n},skeleton,'points',x=>64*x*(x+1)/2+8*x],
    ['ripsComplex',{rows:n},skeleton,'points',x=>64*x*(x+1)/2+8*x*x],
    ['diagramWasserstein',{n,m:n},{order:2,internal_p:Infinity},'pairs per source diagram',x=>64*(x+1)**2+1024*x],
    ['persistenceLandscape',{gridPoints:n,pairElements:20},{first:1,last:3},'grid points',x=>8*x*17+1280],
    ['persistenceImage',{cells:n,shape:[500,2000],pairElements:10},{},'pixels',x=>32*x+640],
  ]){
    const d=refuse(h,fn,i,p);
    assert.equal(d.estimateUnit,unit,fn);
    const size=d.estimatedMaxInput;
    assert.ok(Number.isInteger(size)&&size>0&&size<=n,fn);
    assert.ok(work(size)<=budget,fn);
    if(i.shape)assert.equal(d.estimatedInputShape.reduce((a,b)=>a*b),size);
    if(d.capacityReference)assert.ok(size<=d.capacityReference.size*Math.max(1,limit/d.capacityReference.limitBytes));
  }
  assert.equal(refuse(h,'persistenceImage',{shape:[2,3],cells:6,pairElements:1e12},{}).estimatedMaxInput,undefined);
  assert.equal(refuse(h,'diagramWasserstein',{n,m:1},{}).estimatedMaxInput,undefined);
  for(const requestedBytes of [0,Infinity])assert.equal(refuse(h,'ripsPersistence',{points:n},rips,{requestedBytes}).estimatedMaxInput,undefined);
  assert.equal(refuse(h,'ripsPersistence',{points:0},rips).estimatedMaxInput,undefined);
  assert.equal(h.n,2);
  h.free();
  ladder.__ladder_unload();
});

test('input refusals release copies already made and leave the module usable',()=>{
  const exports=ladder.initSync({module:compiled});
  const calls=[ladder.decomposeCL4,ladder.intervalApproximation,ladder.courseRank];
  const failed=Object.assign(new Error('out of memory allocating 4 elements'),{});
  const bad={length:2,get 0(){throw failed;}};
  for(const run of calls) {
    assert.throws(()=>run(4,u(0,1),bad,u(1),u(1),u(1,1),0,2),e=>e===failed);
  }
  assert.throws(()=>ladder.ripsThinningModel(Float64Array.of(1),1,bad,Float64Array.of(1),1),e=>e===failed);
  const huge={length:2**31};
  assert.throws(()=>ladder.ripsThinningModel(huge,Infinity,u(0),Float64Array.of(1),1),
    e=>e.code==='TOO_LARGE' && e.details.phase==='input-copy' && e.details.requestedBytes===8*huge.length);
  const bytes=exports.memory.buffer.byteLength;
  const record=new Uint32Array(exports.memory.buffer,exports.__oom_record(),5);
  const refused={length:2,get 0(){record.set([16,4,0,999,bytes/65536]);throw failed;}};
  assert.throws(()=>ladder.decomposeCL4(4,u(0,1),refused,u(1),u(1),0,2), e=>
    e.code==='TOO_LARGE' && e.details.phase==='allocator' && e.details.requestedBytes===16);
  const ok=ladder.intervalApproximation(...single);
  assert.deepEqual([...ok.compressed],Array(55).fill(1));
  ok.free();
  ladder.__ladder_unload();
});

test('a trap at the host boundary preserves the first failure and renews the instance',()=>{
  let recovered=0;
  ladder.__oom_on_recover(()=>recovered++);
  const api=ladder.initSync({module:compiled});
  const version=ladder.version();
  for(const kind of ['internal','overflow','allocation']){
    const h=thin(), memory=ladder.__oom_status().memory;
    const current=ladder.initSync({module:compiled});
    const trap=new WebAssembly.RuntimeError('injected host trap');
    const denied=new Proxy(h,{get(target,key,receiver){
      if(key==='__wbg_ptr'){
        if(kind!=='internal'){
          const addr=kind==='overflow'?current.__capacity_record():current.__oom_record();
          new Uint32Array(memory.buffer,addr,5).set([128,0,0,999,memory.buffer.byteLength/65536]);
        }
        throw trap;
      }
      return Reflect.get(target,key,receiver);
    }});
    assert.throws(()=>denied.n,e=>kind==='internal'?e.cause===trap:
      e.code==='TOO_LARGE'&&e.details.phase==='allocator'&&e.details.requestedBytes===128);
    assert.notEqual(ladder.__oom_status().memory,memory);
    assert.throws(()=>h.n,/invalid after/);
    assert.equal(ladder.version(),version);
  }
  assert.equal(recovered,3);
  assert.notEqual(api.memory,ladder.__oom_status().memory);
  ladder.__ladder_unload();
});

test('a nested raw trap poisons the current instance until the outer call unwinds',t=>{
  // Intercept two exports at instantiation. The outer callback swallows
  // a simulated inner trap, so the guard must still discard the instance.
  const Real=WebAssembly.Instance;
  let entered=false;
  const ctor=new Proxy(Real,{construct(Target,args){
    const {exports:e}=new Target(...args);
    return {exports:{...e,cl4Catalogue(){
      entered=true;
      try { ladder.version(); } catch(error){assert.ok(error instanceof WebAssembly.RuntimeError);}
      return 0;
    },version(){throw new WebAssembly.RuntimeError('nested');}}};
  }});
  const desc=Object.getOwnPropertyDescriptor(WebAssembly,'Instance');
  const restore=()=>Object.defineProperty(WebAssembly,'Instance',desc);
  t.after(restore);
  WebAssembly.Instance=ctor;
  const api=ladder.initSync({module:compiled});
  restore();
  assert.throws(()=>ladder.cl4Catalogue(),e=>/nested engine call trapped/.test(e.message));
  assert.ok(entered);
  assert.notEqual(ladder.__oom_status().memory,api.memory);
  assert.ok(ladder.version().length>0);
  ladder.__ladder_unload();
});

test('failed recovery preserves its cause and refuses further operations',()=>{
  const real=WebAssembly.Instance, cause=new Error('host denied instantiation');
  const api=ladder.initSync({module:compiled});
  const handle=thin();
  try {
    WebAssembly.Instance=new Proxy(real,{construct(){throw cause;}});
    const proxy=new Proxy(handle,{get(target,key,receiver){
      if(key==='__wbg_ptr')throw new WebAssembly.RuntimeError('fault');
      return Reflect.get(target,key,receiver);
    }});
    assert.throws(()=>proxy.n, e=>e.cause===cause && /recovery failed/.test(e.message));
    assert.throws(()=>ladder.version(),/already trapped/);
    assert.throws(()=>api.version(),/already trapped/);
  } finally {
    WebAssembly.Instance=real;
    ladder.__ladder_unload();
  }
});
