import * as tda from '@topolab/tda-wasm';
export {tda};
export const revive = x => Array.isArray(x) ? x.map(revive) : x && typeof x === 'object' ? Object.fromEntries(Object.entries(x).map(([k,v])=>[k,revive(v)])) : x === 'inf' ? Infinity : x === '-inf' ? -Infinity : x === 'nan' ? NaN : x;
const simplices = c => tda.materialize(c).map(s=>[s.vertices.sort((a,b)=>a-b),s.filtration]).sort((a,b)=>JSON.stringify(a[0]).localeCompare(JSON.stringify(b[0])));
export const sortComplex = c => c.map(([s,v])=>[[...s].sort((a,b)=>a-b),v]).sort((a,b)=>JSON.stringify(a[0]).localeCompare(JSON.stringify(b[0])));
export const pairs = rows => rows.flatMap((flat,k)=>Array.from({length:flat.length/2},(_,j)=>[k,[flat[2*j],flat[2*j+1]]])).sort((a,b)=>a[0]-b[0]||a[1][0]-b[1][0]||a[1][1]-b[1][1]);
export const sortPairs = rows => [...rows].sort((a,b)=>a[0]-b[0]||a[1][0]-b[1][0]||a[1][1]-b[1][1]);
export function run(c) {
 const i=revive(c.input),f=a=>Float64Array.from(a.flat());
 switch(c.kind) {
 case 'rips': { const p=i.points ? tda.pointCloud(i.points) : {distances:Float64Array.from(i.matrix.flatMap((row,k)=>Array.from({length:i.matrix.length},(_,j)=>row[j]??0)))};return simplices(tda.ripsComplex(p,i)); }
 case 'alpha':return simplices(tda.alphaComplex(tda.pointCloud(i.points),i));
 case 'delaunayCech':return simplices(tda.delaunayCechComplex(tda.pointCloud(i.points),{...i,maxSimplexDim:3}));
 case 'cech':return simplices(tda.cechComplex(tda.pointCloud(i.points),i));
 case 'witness':return simplices(tda.witnessComplex(tda.pointCloud(i.points),i));
 case 'persistence':return pairs(tda.persistence(tda.flatten(i.simplices.map(([vertices,filtration])=>({vertices,filtration}))),i).pairs);
 case 'cubical':return pairs(tda.cubicalPersistence({values:f(i.values),shape:i.shape},{coeff:2}).pairs);
 case 'bottleneck':return tda.diagramBottleneck(f(i.a),f(i.b)).distance;
 case 'wasserstein':return tda.diagramWasserstein(f(i.a),f(i.b),i).distance;
 case 'landscape':return tda.persistenceLandscape(f(i.pairs),i).map(a=>Array.from(a));
 case 'betti': {const d={pairs:[f(i.pairs)],coeff:2,scale:'value'};const curve=Array.from(tda.bettiCurve(d,i.grid)[0]);for(let j=0;j<i.grid.length;j++)if(tda.bettiNumbers(d,i.grid[j])[0]!==curve[j])throw Error('Betti number/curve mismatch');return curve;}
 case 'image':return Array.from(tda.persistenceImage(f(i.pairs),i).values);
 case 'zigzag':return pairs(tda.zigzagPersistence(i.ops).indexPairs);
 default:throw Error(c.kind);
 }
}
export function expected(c) {
 const e=revive(c.expected);
 if(['alpha','rips','cech','delaunayCech','witness'].includes(c.kind))return sortComplex(e);
 if(['persistence','cubical','zigzag'].includes(c.kind))return sortPairs(e);
 return e;
}
export function compare(a,b,relative,path='') {
 if(Array.isArray(b)) {
  if(!Array.isArray(a)||a.length!==b.length)throw Error(`${path} length ${a?.length} != ${b.length}`);
  b.forEach((v,j)=>compare(a[j],v,relative,`${path}/${j}`));return;
 }
 if(a===b)return;
 if(typeof a==='number'&&typeof b==='number'&&Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=relative*Math.abs(b))return;
 throw Error(`${path}: ${a} != ${b}`);
}
