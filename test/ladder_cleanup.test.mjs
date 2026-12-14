import {test} from 'node:test';
import {readFileSync} from 'node:fs';
import assert from 'node:assert/strict';
// Use a deterministic scheduler for callbacks, preserving the actual
// generated callback bodies. No dependence on GC timing or double free.
test('late ladder cleanup cannot clear current data, and non-capacity host errors preserve identity',async()=>{
 const active=new Map(), Registry=globalThis.FinalizationRegistry;
 void globalThis.Request; void globalThis.Response;
 globalThis.FinalizationRegistry=class {
  constructor(fn){this.fn=fn;}
  register(target,held,token){active.set(token,()=>this.fn(held));}
  unregister(token){return active.delete(token);}
 };
 let m;
 try{m=await import('../dist/ladder/tda_ladder.js');}
 finally{globalThis.FinalizationRegistry=Registry;}
 const bytes=readFileSync('dist/ladder/tda_ladder_bg.wasm');
 const u=(...a)=>Uint32Array.from(a);
 const single=[4,u(0,1),u(0),u(1),u(1),0,2];
 const objects=()=>[m.cl4Catalogue(),m.clnCatalogue(4),m.intervalApproximation(...single),m.decomposeCL4(...single),m.ripsThinningLadder(Float64Array.of(0,2),1,Uint8Array.of(1,0),Float64Array.of(1,2),1)];
 const schedule=()=>{
   const x=objects();
   assert.deepEqual([...x[2].compressed],Array(55).fill(1));
   assert.deepEqual([...x[3].courseRanks],Array(76).fill(1));
   const callbacks=x.map(handle=>active.get(handle));
   assert.equal(active.size,5);
   active.clear();
   return ()=>callbacks.forEach(fn=>fn());
 };
 m.initSync({module:bytes});
 let recovered=0;
 m.__oom_on_recover(()=>{recovered++;});
 const cleanup=schedule();
 cleanup();
 const late=schedule();
 m.__ladder_unload();
 m.initSync({module:bytes});
 const current=objects();
 late();
 assert.equal(active.size,5);
 assert.deepEqual([...current[2].compressed],Array(55).fill(1));
 assert.deepEqual([...current[3].courseRanks],Array(76).fill(1));
 let probes=0;
 for(const obj of current){
  for(const [name,desc] of Object.entries(Object.getOwnPropertyDescriptors(Object.getPrototypeOf(obj)))){
   if(!desc.get)continue;
   const value=obj[name];
   if(!ArrayBuffer.isView(value))continue;
   const type=value.constructor, cause=new TypeError('test host refused copy');
   try{
    globalThis[type.name]=new Proxy(type,{construct(target,args){
     if(args.length===1 && args[0] instanceof type)throw cause;
     return Reflect.construct(target,args);
    }});
    assert.throws(()=>obj[name],e=>e===cause);
   }finally{globalThis[type.name]=type;}
   assert.deepEqual(obj[name],value);
   probes++;
  }
  obj.free();
 }
 assert.equal(active.size,0);
 assert.equal(recovered,0);
 assert.ok(probes>=10);
 console.log(probes,'identity checks');
 m.__ladder_unload();
});
