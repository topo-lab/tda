// Keep each distinct linear memory alive until process/worker exit, then
// dump only the instrumented data range. No function wrappers or call counts.
const fs=require('node:fs'), {threadId}=require('node:worker_threads');
const dir=process.env.PROFILE_DIR, out=process.env.PROFILE_OUT;
const shapes=new Map(), memories=new Map();
for (const [tag,file] of [['main','tda.wasm'],['ladder','ladder/tda_ladder_bg.wasm']]) {
 const mod=new WebAssembly.Module(fs.readFileSync(dir+'/dist/'+file));
 const shape=JSON.stringify(WebAssembly.Module.exports(mod).map(e=>e.name));
 const sect={};
 for(const row of fs.readFileSync(dir+'/'+tag+'.map','utf8').split('\n')){
  const m=/^\s*([a-f0-9]+)\s+\w+\s+([a-f0-9]+)\s+__llvm_prf_(cnts|data|names)$/.exec(row);
  if(m)sect[m[3]]=[parseInt(m[1],16),parseInt(m[2],16)];
 }
 if(!sect.data||!sect.names||!sect.cnts)throw Error('missing map '+tag);
 shapes.set(shape,{tag,lo:Math.min(...Object.values(sect).map(([x])=>x)),hi:Math.max(...Object.values(sect).map(([x,n])=>x+n))});
}
const proto=WebAssembly.Instance.prototype, desc=Object.getOwnPropertyDescriptor(proto,'exports');
Object.defineProperty(proto,'exports',{...desc,get(){
 const exp=desc.get.call(this), info=shapes.get(JSON.stringify(Object.keys(exp)));
 if(info)memories.set(exp.memory,info);
 return exp;
}});
process.on('exit',code=>{
 let i=0;
 for (const [mem,{tag,lo,hi}] of memories) {
  const path=out+'/'+tag+'-'+process.pid+'-'+threadId+'-'+i++;
  if(mem.buffer.byteLength<hi)throw Error('short profile');
  fs.writeFileSync(path+'.bin',Buffer.from(mem.buffer,lo,hi-lo));
  fs.writeFileSync(path+'.json',JSON.stringify({file:process.argv[1],code,lo,hi,threadId,tag}));
 }
});
