// The whole homotopy through the WebAssembly build: `vineyard(complex, [f1])` of
// dist/index.js on an input directory written by `native gen-strict` (complex.txt,
// f0.bin, f1.bin). One warm-up call, then seven timed; prints one JSON line.
//   node benchmarks/vineyards/wasm.mjs <package root> <input dir>
import {readFileSync} from 'node:fs';
const root=process.argv[2],dir=process.argv[3];
const tda=await import(root+'/dist/index.js');await tda.load();
const lines=readFileSync(dir+'/complex.txt','utf8').trim().split('\n').slice(1).map(l=>l.split(' ').map(Number));
const vertices=[],offsets=[0];for(const l of lines){vertices.push(...l.slice(1));offsets.push(vertices.length);}
const f=n=>{const b=readFileSync(dir+n);return new Float64Array(b.buffer,b.byteOffset,b.length/8).slice();};
const complex={vertices:Int32Array.from(vertices),offsets:Uint32Array.from(offsets),filtrations:f('/f0.bin')},f1=f('/f1.bin');
const times=[];let V;for(let r=0;r<8;r++){const t=process.hrtime.bigint();V=tda.vineyard(complex,[f1],{minPersistence:0});times.push(Number(process.hrtime.bigint()-t)/1e6);}
times.shift();times.sort((a,b)=>a-b);
console.log(JSON.stringify({dir:dir.split('/').pop(),cells:lines.length,transpositions:V.transpositions,switches:V.switches,median_ms:times[3],min_ms:times[0],max_ms:times[6],node:process.version}));
