import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFile} from 'node:fs/promises';
import {smallMemory} from './small-memory.mjs';
import {__tda_create} from '../dist/pkg/tda_wasm.js';
import * as ladder from '../dist/ladder/tda_ladder.js';
const main=await WebAssembly.compile(smallMemory(await readFile(new URL('../dist/tda.wasm',import.meta.url))));
const cl=await WebAssembly.compile(smallMemory(await readFile(new URL('../dist/ladder/tda_ladder_bg.wasm',import.meta.url))));
// Exhaust actual linear memory, including free-list holes. No fault hook or
// production allocator test feature is linked into the shipped module.
function saturate(engine){for(const size of [1048576,65536,1024,16,1])while(engine.oom_reserve(size,8)){} }
function refusal(invoke){assert.throws(invoke,e=>{assert.equal(e.code,'TOO_LARGE',e.message);assert.ok(e.details.requestedBytes>0);assert.ok(e.details.alignment>0);assert.equal(e.details.limitBytes,67108864);return true;});}
function mainEngine(){const glue=__tda_create();const instance=new WebAssembly.Instance(main,glue.imports());glue.finalize(instance,main);return {raw:glue.exports,engine:instance.exports};}
test('main version allocation recovers; allocation-free metadata remains usable at the limit',()=>{
 const {raw,engine}=mainEngine();
 saturate(engine);
 assert.equal(raw.PreparedComplex.liveCount(),0);
 refusal(()=>raw.version());
 assert.notEqual(raw.__oom_status().memory,engine.memory);
 assert.ok(raw.version());
});
for(const name of ['version','cl4Catalogue','clnCatalogue'])test('ladder scalar export '+name+' recovers under real allocator pressure',()=>{
 ladder.__ladder_unload();
 const engine=ladder.initSync({module:cl});
 saturate(engine);
 refusal(()=>ladder[name](4));
 assert.notEqual(ladder.__oom_status().memory,engine.memory);
 assert.ok(ladder.version());
 ladder.__ladder_unload();
});
const tiny=[1,Uint32Array.of(0,1),Uint32Array.of(0),Uint32Array.of(1),Uint32Array.of(1),0,2];
const objects=[
 [()=>ladder.cl4Catalogue(),['names','dimensionVectors','courseOffsets','courseLabels','courseIds','courseRemarks']],
 [()=>ladder.clnCatalogue(4),['cl4Indices','names','dimensionVectors']],
 [()=>ladder.intervalApproximation(...tiny),['intervals','compressed','delta','deltaTilde']],
 [()=>ladder.decomposeCL4(...tiny),['courseRanks','multiplicities']],
 [()=>ladder.ripsThinningLadder(Float64Array.of(0,0),2,Uint8Array.of(1),Float64Array.of(1),0),['offsets','vertices','lower','upper']]
];
for(const [create,fields] of objects)for(const field of fields)test('ladder '+field+' getter recovers and rejects its old handle',()=>{
 ladder.__ladder_unload();
 const engine=ladder.initSync({module:cl});const obj=create();
 // Confirm a real nonempty copy before adding pressure.
 assert.ok(obj[field].length>0);
 saturate(engine);
 refusal(()=>obj[field]);
 assert.throws(()=>obj[field],/invalid after instance recovery/);
 obj.__destroy_into_raw();
 assert.ok(ladder.version());
 ladder.__ladder_unload();
});
