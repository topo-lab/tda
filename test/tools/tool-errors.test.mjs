// Run only on the disposable work copy created by the coverage job.
import {test} from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {spawnSync} from 'node:child_process';
assert.equal(import.meta.dirname, process.cwd(), 'requires an isolated fixture directory');
assert.ok(!fs.existsSync('.git') && !fs.existsSync('package.json'));
const node=(status,...args)=>{
 const r=spawnSync(process.execPath,args,{encoding:'utf8'});
 assert.ifError(r.error);
 assert.equal(r.status,status,r.stderr);
 return r.stdout+r.stderr;
};
test('the runner explicitly distinguishes a child exit and a signal with no summary',()=>{
 fs.writeFileSync('exit.mjs','process.exit(17);');
 fs.writeFileSync('term.mjs',"process.kill(process.pid,'SIGTERM');");
 const str=node(1,'scripts/run_test_files.mjs','--concurrency','2','exit.mjs','term.mjs');
 assert.match(str,/exit.mjs: FAILED \(exit 17\)/);
 assert.match(str,/term.mjs: FAILED \(signal SIGTERM\)/);
 assert.ok(str.indexOf('exit.mjs')<str.indexOf('term.mjs'));
 assert.match(str,/files 2, failed 2; tests 0, suites 0, pass 0, fail 0, cancelled 0, skipped 0, todo 0/);
});
test('missing or absent entrypoint never runs a rewrite',()=>{
 for(const arg of ["process.argv[1]='./missing-entry.mjs'","process.argv.length=1"]){
  const s=node(0,'--input-type=module','-e',arg+";const m=await import('./scripts/f64_lane_reads.mjs');console.log(m.countLaneReads(Uint8Array.of(0,97,115,109,1,0,0,0)).functions);");
  assert.equal(s.trim(),'0');
 }
});
test('manual stale check is read-only and regeneration idempotent',()=>{
 const path='MANUAL.md',script='scripts/gen-api-reference.mjs';
 const original=fs.readFileSync(path,'utf8');
 assert.match(node(0,script,'--check'),/Reference is up to date/);
 const stale=original.replace('<!-- BEGIN GENERATED API REFERENCE -->','$&\nstale');
 assert.notEqual(original,stale);
 fs.writeFileSync(path,stale);
 assert.match(node(1,script,'--check'),/Reference is stale/);
 assert.equal(fs.readFileSync(path,'utf8'),stale);
 assert.match(node(0,script),/Reference regenerated/);
 assert.equal(fs.readFileSync(path,'utf8'),original);
 assert.match(node(0,script),/Reference already up to date/);
 assert.equal(fs.readFileSync(path,'utf8'),original);
 fs.appendFileSync('src/persistence.ts','\nexport interface RipsPersistenceOptions { extraOption?: boolean }\n');
 fs.appendFileSync('src/index.ts','\nexport const fixtureNumber = 42;\n');
 fs.appendFileSync('src/index.ts','\nexport class UnclassifiedSymbol {}\n');
 assert.match(node(0,script),/Reference regenerated/);
 assert.ok(fs.readFileSync(path,'utf8').includes('| `fixtureNumber` | constant |'));
 assert.match(fs.readFileSync(path,'utf8'),/^- `extraOption\?: boolean`$/m);
 assert.ok(fs.readFileSync(path,'utf8').includes('| `UnclassifiedSymbol` | other |'));
});
