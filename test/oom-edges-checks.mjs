// Report-50 inputs, generated directly into typed arrays. No operation objects.
export function zigzagRecords(n) {
  const records = new Float64Array(22*n-12);
  let at=0, value=0;
  const put=(kind,cell,dim,boundaryLength,a=0,b=0)=>{
    records[at++]=kind; records[at++]=cell; records[at++]=dim;
    records[at++]=value++; records[at++]=boundaryLength;
    if(boundaryLength) { records[at++]=a; records[at++]=b; }
  };
  for(let i=0;i<n;i++) put(0,i,0,0);
  for(let i=0;i<n-1;i++) put(0,n+i,1,2,i,i+1);
  for(let i=n-2;i>=0;i--) put(1,n+i,0,0);
  for(let i=n-1;i>=0;i--) put(1,i,0,0);
  return records;
}
const mask=(1n<<64n)-1n;
function rng(stream) {
  let x=0x42C0A9AC17n^BigInt(6*16+stream);
  return ()=>{
    x=(x+0x9E3779B97F4A7C15n)&mask;
    let z=x;z=((z^(z>>30n))*0xBF58476D1CE4E5B9n)&mask;
    z=((z^(z>>27n))*0x94D049BB133111EBn)&mask;
    return Number((z^(z>>31n))>>11n)/9007199254740992;
  };
}
export function weighted3d(n) {
  const coords=new Float64Array(n*3),weights=new Float64Array(n);
  const p=rng(0),w=rng(1);
  for(let i=0;i<coords.length;i++) coords[i]=p();
  for(let i=0;i<n;i++) weights[i]=w()*0.01;
  return {points:{coords,d:3},opts:{weights}};
}
// Bytewise BigInt FNV-1a, with two uint32 limbs.
export function hashF64s(array) {
  let lo=0x84222325,hi=0xcbf29ce4;
  const bytes=new Uint8Array(array.buffer,array.byteOffset,array.byteLength);
  for(let i=0;i<bytes.length;i++) {
    const x=(lo^bytes[i])>>>0;
    const product=x*435;
    hi=(Math.imul(hi,435)+Math.imul(x,256)+Math.floor(product/4294967296))>>>0;
    lo=product>>>0;
  }
  return hi.toString(16).padStart(8,'0')+lo.toString(16).padStart(8,'0');
}
export async function checkLargeEdge(api,which) {
  let inputHash,invoke;
  if(which==='alpha') {
    const {points}=weighted3d(16_777_216);
    inputHash=hashF64s(points.coords);
    if(inputHash!=='823a3fadb991a986') throw Error('alpha input changed');
    invoke=()=>api.alphaPersistence(points);
  } else {
    const records=zigzagRecords(8_388_608);
    inputHash=hashF64s(records);
    if(inputHash!=='5b0c9d14d686119e') throw Error('zigzag input changed');
    invoke=()=>api.zigzagPersistence({records,withValues:true});
  }
  let refusal;
  try {invoke();throw Error('large call unexpectedly succeeded');}
  catch(e) {
    if(e.code!=='TOO_LARGE') throw e;
    refusal={name:e.name,message:e.message,code:e.code,details:e.details};
  }
  const d=refusal.details;
  if(!(d.requestedBytes>0 && d.phase && d.input && d.limitBytes>0)) throw Error('missing refusal metadata');
  if(which==='alpha' && !(d.requestedBytes===3_758_096_384 && d.limitBytes===2_147_483_647 && d.capacityOverflow && d.phase==='Delaunay triangulation' && d.input.points===16_777_216)) throw Error('wrong Layout refusal: '+JSON.stringify(d));
  const next=api.ripsPersistence({coords:Float64Array.of(0,0,1,0),d:2});
  if(next.pairs[0].length!==4) throw Error('next small call failed');
  return {which,inputHash,refusal,nextSmallPairs:next.pairs.map(x=>x.length)};
}
// The same points with weights that hide most of them: the others' cells fit.
export function hiddenPointsDiagram(api) {
  const {points,opts}=weighted3d(16_777_216);
  if(hashF64s(points.coords)!=='823a3fadb991a986'||hashF64s(opts.weights)!=='1ba917a77c63f3b6') throw Error('alpha input changed');
  return api.alphaPersistence(points,opts).pairs.map(x=>[x.length/2,hashF64s(x)]);
}
