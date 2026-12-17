import {load,module as raw} from '../dist/load.js';
await load();
const w=raw();
const F=Float64Array.of.bind(Float64Array),U=Uint32Array.of.bind(Uint32Array),I=Infinity;
const p=F(0,0,2,0), cloud=F(0,0,0,2,0,0,0,2,0,0,0,2);
const bi='--datatype bifiltration\n0 ; 0 0\n1 ; 0 0\n0 1 ; 0 1 1 0\n';
const fn='--datatype points_fn\n0 1\n0 0\n2 0\n';
const records=F(0,0,0,0,0, 0,1,0,1,0, 0,2,1,2,2,0,1, 1,2,0,3,0);
const m=w.functionRipsPresentationFlat(p,2,F(0,0),I,0);
const pres=[m.xs,m.ys,m.generators,m.relations,m.offsets,m.rows];
export const cases=[
 ['ripsRepresentativesFlat',p,2,1,I,2,0,7,0],
 ['cubicalVineyardFlat',U(1),F(0,1),2,0,2,F(0),true,U(),false],
 ['ripsVineyardFlat',F(...p,...p),2,2,I,1,0,2,F(0),true,U(),false],
 ['zigzagPersistenceFlat',records,true],
 ['functionRipsPresentationFlat',p,2,F(0,0),I,0],
 ['presentationInvariantsFlat',...pres],
 ['presentationSliceFlat',...pres,F(0,0,1,1),Uint8Array.of(0)],
 ['rivetPresentationFlat',new TextEncoder().encode(fn),0],
 ...['--datatype points\n0 0\n2 0\n',fn,'--datatype metric\n0 2\n2 0\n','--datatype metric_fn\n0 1\n2\n',bi,'--datatype firep\n1 1 0\n1 1 ; 0\n0 0 ;\n'].map(t=>['rivetInputFlat',new TextEncoder().encode(t)]),
 ['boxFiltrationFlat',p,2,1,0.5,2,1,true],
 ['boxFiltrationPipeline',p,2,1,0.5,2,1,true,2,true],
 ['orderKDelaunayMosaicFlat',cloud,1,I,2],
 ['orderKDelaunayMosaicPipeline',cloud,1,I,2,2,true],
];
export {w};
import {test} from 'node:test';
import assert from 'node:assert/strict';
// These include the two-point cloud {0,2}, a segment with a time-varying
// filtration, two equal frames, one zigzag edge and a unit tetrahedral grid
// scaled by two. The Hilbert function drops from 2 to 1 at separation 2.
const known=[
 {pairs:[0,0,2,0,0,I],vertices:[0,1],coefficients:[1,1]},
 {dims:[0],births:[0,1],deaths:[I,I]},
 {dims:[0,0],births:[0,0,0,0],deaths:[2,2,I,I]},
 {values:[0,1,2,0,0,I,0,3,I]},
 {xs:[0],ys:[0,2],rows:[0,1]},
 {syzygies:[],hilbert:[2,1]},
 {pairs:[0,2*Math.SQRT2,0,I]},
 {xs:[0,1],ys:[0,2],rows:[0,1]},
 {coords:[...p]},{coords:[...p],values:[0,1]},
 {distances:[0,2,2,0]},{distances:[0,2,2,0],values:[0,1]},
 {dims:[0,0,1],grades:[0,0,0,0,0,1,1,0],gradeOffsets:[0,1,2,4]},
 {highGrades:[1,1],highRows:[0],lowGrades:[0,0],lowRows:[]},
 {vertices:[0,1]}, {pairs:[0,0,I,0,0,I]},
 {mosaicVertices:[0,1,2,3]}, {mosaicVertices:[0,1,2,3]}
];
function copies(run,refuse){
 const types=[Uint8Array,Int32Array,Uint32Array,Float64Array];
 const sizes=[];
 let error,result;
 try{
  for(const type of types){
   globalThis[type.name]=new Proxy(type,{construct(target,args){
    if(args.length===1 && args[0] instanceof type){
     sizes.push([target.name,args[0].byteLength]);
     if(sizes.length===refuse)throw new RangeError('copy refused');
    }
    return Reflect.construct(target,args);
   }});
  }
  result=run();
 }catch(e){error=e;}
 finally{for(const type of types) globalThis[type.name]=type;}
 return {result,error,sizes};
}
for(const [i,[name,...args]] of cases.entries()){
 test(name+' '+i+' refuses each output copy independently',()=>{
  const run=()=>w[name](...args);
  const expected=run();
  for(const [field,want] of Object.entries(known[i])){
   const got=[...expected[field]];
   if(field==='mosaicVertices')got.sort((a,b)=>a-b);
   assert.deepEqual(got,want,field);
  }
  const {result,sizes,error}=copies(run,-1);
  assert.ifError(error);
  assert.deepEqual(result,expected);
  assert.ok(sizes.length>0);
  for(let j=1;j<=sizes.length;j++){
   const failed=copies(run,j);
   assert.deepEqual(failed.sizes,sizes.slice(0,j));
   assert.ok(failed.error instanceof RangeError,String(failed.error));
   assert.equal(failed.error.code,'TOO_LARGE');
   assert.equal(failed.error.details.phase,'output-copy');
   assert.equal(failed.error.details.requestedBytes,sizes[j-1][1]);
   assert.deepEqual(run(),expected);
  }
  console.log(i,name,sizes.length,'copies verified');
 });
}
test('bad vineyard shapes report the engine error and allow a valid call',()=>{
 for(const [i,message] of [[1,'invalid input: extent 0 is 0'],[2,'clouds must hold 2 clouds of one size, got 1 coordinates']]){
  const [name,first,...args]=cases[i];
  const expected=w[name](first,...args);
  assert.throws(()=>w[name](new first.constructor(1),...args),{name:'RangeError',message});
  assert.deepEqual(w[name](first,...args),expected);
 }
});
