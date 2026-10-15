// prepareComplex (@topolab/tda-wasm/experimental). Failure cases written
// before the prototype: wrong diagrams/order/fields, stale reads after input
// mutation, result aliasing, invalid inputs accepted, reuse after disposal or
// unload/reload, leaked handles on construction errors, and worker/CSP
// incompatibility. Added when it landed: refusals other than persistence's.
import {test} from 'node:test';
import assert from 'node:assert/strict';
import {execFileSync} from 'node:child_process';
import {Worker} from 'node:worker_threads';
import {load, unload, flatten, persistence} from '../dist/index.js';
import {prepareComplex} from '@topolab/tda-wasm/experimental';
import {module} from '../dist/load.js';
await load();

const complex = () => flatten([
  {vertices:[-7],filtration:0},{vertices:[3],filtration:0},{vertices:[2147483647],filtration:0},
  {vertices:[3,-7],filtration:1},{vertices:[2147483647,3],filtration:2},
  {vertices:[2147483647,-7],filtration:3},{vertices:[3,-7,2147483647],filtration:5}
]);

test('prepared persistence exactly matches ordinary queries and owns a snapshot', () => {
  const input=complex(), saved=structuredClone(input), h=prepareComplex(input);
  assert.equal(h.size,input.filtrations.length); assert.equal(h.scale,input.scale);
  input.vertices.fill(99);input.offsets.fill(0);input.filtrations.fill(NaN);
  for(const coeff of [2,3,11,65537,2147483647]) for(const minPersistence of [0,1,3]) {
    assert.deepEqual(h.persistence({coeff,minPersistence}),persistence(saved,{coeff,minPersistence}));
  }
  const a=h.persistence(), b=h.persistence();a.pairs[0].fill(777);
  assert.deepEqual(b,persistence(saved));assert.deepEqual(h.persistence(),b);
  h.dispose();assert.equal(h.disposed,true);h.dispose();
  assert.throws(()=>h.persistence(),/disposed/);
});

test('empty snapshots and an independent live handle work', () => {
  const empty=prepareComplex({vertices:[],offsets:[0],filtrations:[],scale:'radius'});
  assert.deepEqual(empty.persistence(),{pairs:[],scale:'radius',coeff:2});
  const other=prepareComplex(complex());empty.dispose();
  assert.deepEqual(other.persistence(),persistence(complex()));other.dispose();
});

test('construction and query refusals do not poison existing handles', () => {
  const h=prepareComplex(complex());
  const live=module().PreparedComplex.liveCount();
  assert.throws(()=>prepareComplex({vertices:[0,1],offsets:[0,2],filtrations:[1]}),/not closed/);
  assert.throws(()=>prepareComplex({vertices:[0],offsets:[0],filtrations:[0]}),/offsets/);
  assert.throws(()=>prepareComplex({vertices:[0],offsets:[0,1],filtrations:[NaN]}),/NaN/);
  assert.throws(()=>h.persistence({coeff:4}),RangeError);
  assert.throws(()=>h.persistence({minPersistence:-1}),RangeError);
  assert.equal(module().PreparedComplex.liveCount(),live);
  assert.deepEqual(h.persistence(),persistence(complex()));h.dispose();
});

test('prepareComplex refuses exactly what persistence refuses, with the same error', () => {
  const bad=[
    {vertices:[0,1],offsets:[0,2],filtrations:[1]},
    {vertices:[0],offsets:[0],filtrations:[0]},
    {vertices:[0],offsets:[0,1],filtrations:[NaN]},
    {vertices:[0,1,0,1],offsets:[0,1,2,4],filtrations:[0,0,-1]},
    {vertices:[0,0],offsets:[0,2],filtrations:[0]},
    {vertices:[0,0],offsets:[0,1,2],filtrations:[0,0]},
    {vertices:[0.5],offsets:[0,1],filtrations:[0]},
    null,
    {vertices:[0],offsets:[0,1]}
  ];
  const live=module().PreparedComplex.liveCount();
  for(const c of bad){
    let want;try{persistence(c);}catch(e){want=e;}
    assert.ok(want,`persistence accepted ${JSON.stringify(c)}`);
    assert.throws(()=>prepareComplex(c),e=>e.constructor===want.constructor&&e.message===want.message,JSON.stringify(c));
  }
  assert.equal(module().PreparedComplex.liveCount(),live);
});

test('repeated explicit disposal releases every native owner', () => {
  const c=complex();
  const before=module().PreparedComplex.liveCount();
  const run=()=>{for(let i=0;i<100;i++){const h=prepareComplex(c);h.persistence();h.dispose();}};
  run();run();run();assert.equal(module().PreparedComplex.liveCount(),before);
});

test('prototype works in a real Node worker and returns cloneable diagrams', async () => {
  const result=await new Promise((resolve,reject)=>{
    const w=new Worker(new URL('./fixtures/prepared-worker.mjs',import.meta.url));
    w.on('message',resolve);w.on('error',reject);w.on('exit',code=>{if(code)reject(Error(`worker exit ${code}`));});
  });
  assert.equal(result.disposed,true);assert.equal(result.diagram.pairs[0].length,4);
});

test('prepared Embind class works without JavaScript string code generation', () => {
  const root=import.meta.resolve('@topolab/tda-wasm'), prepared=import.meta.resolve('@topolab/tda-wasm/experimental');
  const source=`import{load,unload}from${JSON.stringify(root)};import{prepareComplex}from${JSON.stringify(prepared)};
    await load();const h=prepareComplex({vertices:[0,1,0,1],offsets:[0,1,2,4],filtrations:[0,0,1]});
    if(h.persistence().pairs[0].length!==4)throw Error('diagram');unload();if(!h.disposed)throw Error('lifecycle');console.log('PREPARED CSP PASS');`;
  assert.match(execFileSync(process.execPath,['--disallow-code-generation-from-strings','--input-type=module','-e',source],{encoding:'utf8'}),/PREPARED CSP PASS/);
});

test('unload invalidates every handle; a new load never revives stale handles', async () => {
  const a=prepareComplex(complex()), b=prepareComplex(complex()), result=a.persistence();
  const old=module();assert.equal(old.PreparedComplex.liveCount(),2);
  unload();assert.equal(a.disposed,true);assert.equal(b.disposed,true);
  assert.equal(old.PreparedComplex.liveCount(),0);
  assert.throws(()=>a.persistence(),/disposed/);a.dispose();b.dispose();
  assert.throws(()=>prepareComplex(complex()),/not loaded/);
  await load();assert.throws(()=>a.persistence(),/disposed/);
  const fresh=prepareComplex(complex());assert.deepEqual(fresh.persistence(),result);fresh.dispose();
});
