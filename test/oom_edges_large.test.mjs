import {test} from 'node:test';
import * as api from '../dist/index.js';
import {checkLargeEdge} from './oom-edges-checks.mjs';
for(const which of ['alpha','zigzag']) test('report-50 large '+which+' refuses with metadata and a working next call',{skip:process.env.TDA_TEST_OOM_EDGES!=='1'},async()=>{
  await api.load();
  try {console.log(JSON.stringify(await checkLargeEdge(api,which)));} finally {api.unload();}
});
