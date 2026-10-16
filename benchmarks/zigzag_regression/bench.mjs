import {readFileSync} from 'node:fs';
import assert from 'node:assert/strict';
import {pathToFileURL} from 'node:url';
import {execFileSync} from 'node:child_process';
const [input,...dirs]=process.argv.slice(2);
if (!input || dirs.length < 2) throw new Error('usage: node bench.mjs records.bin before/dist after/dist [em/dist]');
const load=()=>{const line=execFileSync('uptime',{encoding:'utf8'}).trim();const match=line.match(/load averages?:\s*([\d.]+)/);if(!match)throw new Error(line);return Number(match[1]);};
const gate=[load(),load(),load()];
console.log(JSON.stringify({node:process.version,gate}));
if(gate.some(x=>x>=6))throw new Error('not measured: load >= 6');
const b=readFileSync(input);
const records=new Float64Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));
let step=0,previous=0;const ops=[]; for(let i=0;i<records.length;){const [type,cell,dim,,n]=records.subarray(i,i+5); if(type!==previous){step++;previous=type;} records[i+3]=step;ops.push(type===0?{type:'insert',cell,dim,boundary:Array.from(records.subarray(i+5,i+5+n)),value:step}:{type:'remove',cell,value:step});i+=5+n;}
// The retained 100-point workload has 80 nonempty removal/insertion
// phases. Reconstruct its window values (not operation-index values).
assert.equal(ops.length,2235);assert.equal(step,160);
const builds=[];
for(const dir of dirs){const pub=await import(pathToFileURL(dir+'/index.js'));await pub.load();const loader=await import(pathToFileURL(dir+'/load.js'));builds.push({pub,flat:loader.module().zigzagPersistenceFlat});}
console.log(JSON.stringify({valueBars:builds[0].pub.zigzagPersistence(ops).pairs.map(x=>x.length/2)}));
const median=a=>a.toSorted((a,b)=>a-b)[a.length>>1];
for(const valued of [false,true])for(const scope of ['flat','public']){
 const o=valued?ops:ops.map(({value,...op})=>op);
 const calls=builds.map(x=>scope==='flat'?()=>x.flat(records,valued):()=>x.pub.zigzagPersistence(o));
 for(let j=1;j<calls.length;j++)assert.deepEqual(calls[0](),calls[j]());
 for(let n=0;n<Number(process.env.WARM ?? 300);n++)for(const f of calls)f();
 const samples=calls.map(()=>[]); const loads=[];
 for(let r=0;r<15;r++){loads.push(load());for(let k=0;k<calls.length;k++){const j=(r%2)?calls.length-1-k:k;if(process.env.GC)globalThis.gc();const t=performance.now();for(let n=0;n<200;n++)calls[j]();samples[j].push((performance.now()-t)*1000/200);}}
 loads.push(load());if(loads.some(x=>x>=6))throw new Error("not measured: load rose >= 6; discard this scope");
 console.log(JSON.stringify({valued,scope,operations:ops.length,loads,us:samples.map(x=>({median:median(x),min:Math.min(...x),max:Math.max(...x)}))}));
}
