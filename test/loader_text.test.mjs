// Exercise the generated string ABI without depending on catalogue size.
// Each host call lends the same one MiB allocation until the matching free.
import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {__tda_create} from '../dist/pkg/tda_wasm.js';
import * as ladder from '../dist/ladder/tda_ladder.js';

test('both decoders renew after 2047 MiB, free bad UTF-8 and remain usable',()=>{
  const size=1<<20, ptr=65536;
  for(const main of [false,true]){
    const file=main?'dist/tda.wasm':'dist/ladder/tda_ladder_bg.wasm';
    const module=new WebAssembly.Module(readFileSync(file));
    const memory=new WebAssembly.Memory({initial:17});
    const buffer=new Uint8Array(memory.buffer,ptr,size);
    buffer.fill(65);
    let busy=false, freed=0, resets=0;
    const exports={
      memory,
      __oom_record:()=>0, __capacity_record:()=>32, __wbindgen_start(){},
      version(){ assert.equal(busy,false); busy=true; return [ptr,size]; },
      __wbindgen_free(p,n,align){
        assert.deepEqual([p,n,align,busy],[ptr,size,1,true]);
        busy=false; freed++;
      }
    };
    const ctor=WebAssembly.Instance, Decoder=globalThis.TextDecoder;
    let api;
    try{
      if(main){
        const f=__tda_create();
        f.finalize({exports},module);
        api=f.exports;
      }else{
        WebAssembly.Instance=class {constructor(){this.exports=exports;}};
        ladder.initSync({module});
        api=ladder;
      }
      globalThis.TextDecoder=class extends Decoder {
        constructor(...args){super(...args); resets++;}
      };
      for(let i=1;i<=2048;i++){
        buffer[size-1]=65+i%26;
        const value=api.version();
        assert.equal(value.length,size);
        assert.equal(value.charCodeAt(size-1),buffer[size-1]);
        assert.equal(resets,i>=2047?1:0);
      }
      buffer[0]=255;
      assert.throws(()=>api.version(),TypeError);
      buffer[0]=66;
      assert.equal(api.version()[0],'B');
      assert.equal(freed,2050);
    }finally{
      globalThis.TextDecoder=Decoder;
      WebAssembly.Instance=ctor;
      if(!main)ladder.__ladder_unload();
    }
  }
});

test('a host decoding failure propagates from every catalogue string',()=>{
  const module=new WebAssembly.Module(readFileSync('dist/ladder/tda_ladder_bg.wasm'));
  ladder.initSync({module});
  const handles=[ladder.cl4Catalogue(),ladder.clnCatalogue(4)];
  const decode=TextDecoder.prototype.decode, error=new TypeError('denied');
  try{
    for(const h of handles){
      for(const k of ['names','courseIds','courseRemarks']){
        if(!(k in h))continue;
        const before=h[k];
        TextDecoder.prototype.decode=()=>{throw error;};
        assert.throws(()=>h[k],e=>e===error);
        TextDecoder.prototype.decode=decode;
        assert.equal(h[k],before);
      }
    }
  }finally{
    TextDecoder.prototype.decode=decode;
    handles.forEach(h=>h.free());
    ladder.__ladder_unload();
  }
});
