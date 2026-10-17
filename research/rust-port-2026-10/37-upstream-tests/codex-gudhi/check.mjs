import {readFileSync,writeFileSync} from 'node:fs';
import {tda,run,expected,compare} from './adapter.mjs';
await tda.load();
const fixture=new URL('../../../../test/fixtures/upstream/gudhi/',import.meta.url);
const cases=JSON.parse(readFileSync(new URL('cases.json',fixture)));
const manifest=JSON.parse(readFileSync(new URL('MANIFEST.json',fixture)));
const fails=[];
for(const c of cases){let got;try{got=run(c);compare(got,expected(c),manifest.cases.find(e=>e.id===c.id).tolerance.relative);}catch(e){fails.push({id:c.id,kind:c.kind,error:e.message,got});}}
writeFileSync(new URL('comparison.json',import.meta.url),JSON.stringify(fails,(_,v)=>typeof v==='number'&&!Number.isFinite(v)?String(v):v,2)+'\n');
console.log(cases.length,'cases;',fails.length,'differences',fails.map(f=>[f.id,f.error]));
