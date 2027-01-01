import {test} from 'node:test';
import assert from 'node:assert/strict';
import * as api from '../dist/index.js';
import {checkLargeEdge,hiddenPointsDiagram} from './oom-edges-checks.mjs';
const opt={skip:process.env.TDA_TEST_OOM_EDGES!=='1'};
for(const which of ['alpha','zigzag']) test('report-50 large '+which+' refuses with metadata and a working next call',opt,async()=>{
  await api.load();
  try {console.log(JSON.stringify(await checkLargeEdge(api,which)));} finally {api.unload();}
});
// The digests are those of the Rust crate's diagram.
test('16,777,216 points of which most are hidden have a diagram',opt,async()=>{
  await api.load();
  try {assert.deepEqual(hiddenPointsDiagram(api),[[249405,'1e4b1aad9aa63ece'],[846918,'f916401241adfcc8'],[574856,'3a127ecfdf7eac31'],[0,'cbf29ce484222325']]);} finally {api.unload();}
});
