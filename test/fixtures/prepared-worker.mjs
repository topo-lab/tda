import {parentPort} from 'node:worker_threads';
import {load,unload} from '@topolab/tda-wasm';
import {prepareComplex} from '@topolab/tda-wasm/experimental';
await load();
const h=prepareComplex({vertices:[0,1,0,1],offsets:[0,1,2,4],filtrations:[0,0,1]});
const diagram=h.persistence();unload();parentPort.postMessage({diagram,disposed:h.disposed});
