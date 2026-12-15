// Local contract tests of the approval-archive builder. The tiny OT module
// implements just the uniform 2x2 assignment problem used by its smoke test.
import {test} from 'node:test';
import assert from 'node:assert/strict';
import {execFileSync,spawnSync} from 'node:child_process';
import {mkdirSync,mkdtempSync,readFileSync,rmSync,writeFileSync} from 'node:fs';
import {tmpdir} from 'node:os';
import {join} from 'node:path';
import {fileURLToPath} from 'node:url';
import {createHash} from 'node:crypto';

const pack=fileURLToPath(new URL('../scripts/prepare-publication.mjs',import.meta.url));
const moduleText=`
export async function load(bytes){await WebAssembly.instantiate(bytes);}
export function unload(){}
export function version(){return '0.0.1';}
export function emd(a,b,c){return {cost:Math.min(c[0]+c[3],c[1]+c[2])/2};}
export function emdVerify(a,b,c,r){
 return {ok:a.concat(b).every(x=>x===0.5) && r.cost===0 && c.every(x=>x>=0) && c[0]===0 && c[3]===0};
}
`;
test('the archive builder checks included files, installed content and printed values',t=>{
  const temp=mkdtempSync(join(tmpdir(),'archive-contracts-'));
  t.after(()=>rmSync(temp,{recursive:true,force:true}));
  const cwd=join(temp,'project');
  mkdirSync(join(cwd,'pkg'),{recursive:true});
  const write=(p,body)=>writeFileSync(join(cwd,p),body);
  const git=(...args)=>execFileSync('git',args,{cwd,stdio:'pipe',env:{...process.env,GIT_CONFIG_NOSYSTEM:'1',GIT_CONFIG_GLOBAL:'/dev/null'}});
  git('init','--quiet');
  git('-c','user.name=Fixture','-c','user.email=fixture@example.invalid','commit','--quiet','--allow-empty','-m','Fixture');
  write('package.json',JSON.stringify({name:'@topolab/ot',private:true,version:'0.0.1',type:'module',
    overrides:{minimatch:'11.0.13'},
    exports:{'.':'./index.js','./ot.wasm':'./pkg/ot_wasm_bg.wasm','./experimental':'./index.js'},
    files:['pkg','index.js','docs','THIRD_PARTY_LICENSES.md','README.npm.md']}));
  write('pkg/ot_wasm_bg.wasm',Uint8Array.of(0,97,115,109,1,0,0,0));
  write('LICENSE','local fixture');
  write('README.md','repository');
  write('index.js',moduleText);
  function build(error){
    const r=spawnSync(process.execPath,[pack],{cwd,encoding:'utf8',
      env:{...process.env,TMPDIR:temp,npm_config_offline:'true',npm_config_update_notifier:'false'}});
    assert.ifError(r.error);
    assert.equal(r.status,error?1:0,r.stderr);
    if(error){assert.match(r.stderr,error);return;}
    const info=JSON.parse(r.stdout);
    const manifest=execFileSync('tar',['-xOf',join(cwd,'release',info.archive),'package/package.json']);
    assert.equal(Object.hasOwn(JSON.parse(manifest),'overrides'),false);
    assert.equal(info.uploaded,false);
    assert.equal(info.commit,git('rev-parse','HEAD').toString().trim());
    assert.equal(info.sha256,createHash('sha256').update(readFileSync(join(cwd,'release',info.archive))).digest('hex'));
    assert.equal(info.installedNode && info.installedWorker,true);
    assert.equal(info.readme,undefined);
  }
  build(/Package omits THIRD_PARTY_LICENSES.md/);
  write('THIRD_PARTY_LICENSES.md','local fixture');
  build();
  const readme=text=>write('README.npm.md',text);
  const example=line=>readme('```js\n'+line+'\n```\n');
  readme('[manual](../manual)');
  build(/has relative links/);
  readme('README.npm.md');
  build(/README.md names README.npm.md/);
  readme('no example');
  mkdirSync(join(cwd,'docs'));
  write('docs/left.txt','unexpected');
  build(/archive still carries docs\/left.txt/);
  rmSync(join(cwd,'docs/left.txt'));
  build(/exactly one js example, found 0/);
  example('console.log(7)');
  build(/without the value it prints/);
  example('console.log(7) // 9');
  build(/printed\s+7\s+expected\s+9/);
  // Simulate a damaged installed copy in the disposable consumer only.
  write('index.js',moduleText+`
    import {writeFileSync} from 'node:fs';
    if(import.meta.url.includes('/node_modules/@topolab/ot/'))
      writeFileSync(new URL('README.md',import.meta.url),'corrupt');
  `);
  build(/installed README.md is not README.npm.md/);
  assert.equal(readFileSync(join(cwd,'README.md'),'utf8'),'repository');
});
