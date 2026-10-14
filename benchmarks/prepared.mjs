// prepareComplex (@topolab/tda-wasm/experimental) against ordinary persistence.
// Run only on a quiet machine (one-minute load average below 6); see
// docs/PREPARED-COMPLEX-INVESTIGATION.md. Args: spec-directory result.json. Preparation/disposal are timed separately
// from reused queries; every ordinary/prepared output must agree exactly.
import {readFileSync,writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {loadavg,cpus} from 'node:os';
import assert from 'node:assert/strict';
import {load,persistence,unload} from '../dist/index.js';
import {prepareComplex} from '../dist/experimental.js';
const [specs,out]=process.argv.slice(2);await load();
const read=(p,T)=>{const b=readFileSync(p);return new T(b.buffer.slice(b.byteOffset,b.byteOffset+b.length));};
let consumed;
const timed=(f,k)=>{const t=performance.now();for(let i=0;i<k;i++)consumed=f();return(performance.now()-t)/k;};
const rows=[];
for(const n of [10,200]){
  const s=JSON.parse(readFileSync(`${specs}/tda_persistence_${n}.json`));
  const c={vertices:read(s.vertices,Int32Array),offsets:read(s.offsets,Uint32Array),filtrations:read(s.filtrations,Float64Array),scale:'value'};
  const h=prepareComplex(c),want=persistence(c);assert.deepEqual(h.persistence(),want);
  const cases=[
    ['ordinary',()=>persistence(c)],
    ['prepare+query+dispose',()=>{const p=prepareComplex(c);try{return p.persistence();}finally{p.dispose();}}],
    ['reused query',()=>h.persistence()],
    ['prepare+dispose',()=>{const p=prepareComplex(c);p.dispose();return p.size;}]
  ];
  for(const queries of [2,5]) {
    cases.push([`ordinary x${queries}`,()=>{let r;for(let i=0;i<queries;i++)r=persistence(c);return r;}]);
    cases.push([`prepare+${queries} queries+dispose`,()=>{const p=prepareComplex(c);try{let r;for(let i=0;i<queries;i++)r=p.persistence();return r;}finally{p.dispose();}}]);
  }
  for(const [name,f] of cases)if(name!=='prepare+dispose')assert.deepEqual(f(),want);
  const start=loadavg();
  const batches=cases.map(([,f])=>{const t=performance.now();let ms=timed(f,1);while(performance.now()-t<250)ms=timed(f,Math.max(1,Math.ceil(25/ms)));return Math.max(1,Math.ceil(40/ms));});
  const samples=cases.map(()=>[]);
  const order=cases.map((_,i)=>i);
  for(let r=0;r<11;r++)for(const i of r%2?order.toReversed():order)samples[i].push(timed(cases[i][1],batches[i]));
  assert.deepEqual(h.persistence(),want);assert.ok(consumed!==undefined);h.dispose();
  const med=samples.map(x=>x.toSorted((a,b)=>a-b)[5]);
  const row={n,cells:c.filtrations.length,inputSha256:[s.vertices,s.offsets,s.filtrations].map(p=>createHash('sha256').update(readFileSync(p)).digest('hex')),equalOutputs:true,cases:cases.map(([name],i)=>({name,medianMs:med[i],samples:samples[i],batch:batches[i]})),reusedSpeedup:med[0]/med[2],estimatedBreakEvenQueries:Math.ceil(med[3]/(med[0]-med[2])),loadBefore:start,loadAfter:loadavg()};rows.push(row);console.log(JSON.stringify(row));
}
unload();writeFileSync(out,JSON.stringify({node:process.version,cpu:cpus()[0].model,rounds:11,rows},null,2)+'\n');
