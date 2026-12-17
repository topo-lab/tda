// Diagnostic of the TypeScript conversion boundary, without running the solver.
// Zero-filled typed buffers have report-50 stop shapes; they are not its seeds.
export const stopCases=[
 ['rips-points',16384],['rips-matrix',16384],['alpha-2d',8388608],['alpha-2d-w',33554432],
 ['alpha-3d',2097152],['alpha-3d-w',16777216],['cech-2d',8388608],['cech-3d',2097152],
 ['kfold',131072],['cubical-2d',16384],['cubical-3d',512],['witness',2097152],['zigzag',8388608],['voc',2097152]
];
export async function checkStopEntry(id,n) {
 const api=await import('../dist/index.js');const {module}=await import('../dist/load.js');
 const {zigzagRecords}=await import('./oom-edges-checks.mjs');
 await api.load();const raw=module();let binding,invoke,setup=false;
 const points=d=>({coords:new Float64Array(n*d),d});
 if(id==='rips-points') {binding='ripsPersistenceFlat';const p=points(3);invoke=()=>api.ripsPersistence(p);}
 else if(id==='rips-matrix') {binding='ripsPersistenceFromDistanceMatrixFlat';const p={distances:new Float64Array(n*n)};invoke=()=>api.ripsPersistence(p);}
 else if(id.startsWith('alpha')||id==='voc') {
  binding='weightedAlphaPipeline';const p=points(3),o=id.endsWith('-w')?{weights:new Float64Array(n)}:{};
  if(id==='voc'){o.complex=true;setup=true;}
  invoke=()=>api.alphaPersistence(p,o);
 } else if(id.startsWith('cech')) {
  binding='cechPipeline';const d=id.endsWith('2d')?2:3,p=points(d);invoke=()=>api.cechPersistence(p,{maxRadius:Infinity,maxSimplexDim:d===2?1:3});
 } else if(id==='kfold') {binding='orderKDelaunayMosaicPipeline';const p=points(3);invoke=()=>api.orderKDelaunayMosaicPersistence(p,{k:2,maxSimplexDim:2});}
 else if(id.startsWith('cubical')) {
  binding='cubicalPersistenceFlat';const d=id.endsWith('2d')?2:3,shape=new Array(d).fill(n),values=new Float64Array(n**d);invoke=()=>api.cubicalPersistence({shape,values});
 } else if(id==='witness') {binding='euclideanWitnessComplexFlat';const p=points(3);invoke=()=>api.witnessComplex(p,{numLandmarks:Math.max(4,Math.min(n,Math.round(Math.sqrt(n)))),maxAlphaSquare:0.05,maxSimplexDim:1});}
 else {binding='zigzagPersistenceFlat';const records=zigzagRecords(n);invoke=()=>api.zigzagPersistence({records,withValues:true});}
 const original=raw[binding],sentinel={};let buffers;
 raw[binding]=(...args)=>{buffers=args.filter(x=>ArrayBuffer.isView(x)).map(x=>({type:x.constructor.name,elements:x.length,bytes:x.byteLength}));throw sentinel;};
 try {try{invoke();throw Error('binding not reached');}catch(e){if(e!==sentinel)throw e;}}
 finally{raw[binding]=original;api.unload();}
 return {id,n,binding,setup,buffers,kind:'TS conversion reached binding; solver and result conversion not executed'};
}
