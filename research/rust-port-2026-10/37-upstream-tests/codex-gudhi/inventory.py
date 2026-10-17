"""Index upstream source locations without retaining source text."""
import pathlib,ast,json,re,subprocess
root=pathlib.Path(__file__).resolve().parent
rows=[]
for name,url in [('upstream','https://github.com/GUDHI/gudhi-devel'),('tutorials','https://github.com/GUDHI/TDA-tutorial')]:
    repo=root/name
    sha=subprocess.check_output(['git','-C',str(repo),'rev-parse','HEAD'],text=True).strip()
    for p in sorted(repo.rglob('*')):
        if not p.is_file() or '.git' in p.parts: continue
        path=p.relative_to(repo).as_posix()
        if not (name=='tutorials' or any(s in p.parts for s in ['test','example','doc','data']) or p.suffix=='.ipynb'): continue
        if p.suffix in ['.png','.jpg','.svg','.pdf','.gif','.ico']: continue
        tests=[]
        if p.suffix=='.py':
            try: tests=[n.name for n in ast.walk(ast.parse(p.read_text())) if isinstance(n,(ast.FunctionDef,ast.AsyncFunctionDef)) and n.name.startswith('test_')]
            except (SyntaxError,UnicodeError): pass
        elif p.suffix in ['.cpp','.h']:
            tests=re.findall(r'BOOST_AUTO_TEST_CASE\s*\(\s*([^\s,)]+)',p.read_text(errors='replace'))
        rows.append(dict(repository=url,commit=sha,path=path,tests=tests,url=f'{url}/blob/{sha}/{path}',status='inventoried; individual conversion coverage is in MANIFEST.json'))
(root/'source-inventory.json').write_text(json.dumps(rows,indent=2)+'\n')
print(len(rows),'source files',sum(len(x['tests']) for x in rows),'named tests')
