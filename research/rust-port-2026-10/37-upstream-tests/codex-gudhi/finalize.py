"""Attach source coverage, licence notes and explicit disagreement evidence."""
import pathlib,json,collections
R=pathlib.Path(__file__).resolve().parent;O=R.parents[3]/'test/fixtures/upstream/gudhi'
m=json.loads((O/'MANIFEST.json').read_text());cases=json.loads((O/'cases.json').read_text());fail=json.loads((R/'comparison.json').read_text())
for e in m['cases']:
 e['sources']=list({(s['url'],s['test']):s for s in e['sources']}.values())
 e['licence']='MIT'
 kind=e['id'].rsplit('-',1)[0]
 if kind in ['persistence','cubical','betti','zigzag','bottleneck']:
  e['tolerance']=dict(relative=0,absolute=0,reason='Exact combinatorics, interval endpoints selected from the input filtration, or exact bottleneck critical value; no approximation.')
 if kind=='zigzag':e['expectedObtained']='Exact integer interval assertions in the pinned C++ unit test; no Python zigzag binding claimed.'
 if kind=='cech':e['expectedObtained']='Compiled original stream adapter against the pinned GUDHI 3.13.0 C++ headers; complete filtration recorded beyond upstream property assertions.'
 e['sourceLicences']={s['path']:('GPL-3.0 (example declares __license__; only numeric data recorded)' if s['path'].endswith('diagram_vectorizations_distances_kernels.py') else 'MIT') for s in e['sources']}
 if any('derived-common-cloud' in s['test'] for s in e['sources']):e['normalization']+=['Derived adaptation, not the original independent-set witness test: common cloud is landmarks followed by witnesses; deterministic farthest-point selection starts at input index zero, smallest index breaks ties. Explicit selected indices are recorded. Expected filtration was computed by GUDHI using these selected landmarks and the common cloud as witnesses.']
 if any(s['path'].startswith('data/') for s in e['sources']):e['datasetLicence']='Repository MIT; only small synthetic bitmap/complex datasets, no third-party collection.'
for f in fail:
 if f['id']!='delaunayCech-001':raise RuntimeError('Unanalyzed disagreement '+f['id'])
 e=next(e for e in m['cases'] if e['id']==f['id']);e['status']='known disagreement';e['analysis']='DISAGREEMENTS.md#delaunaycech-001'
 c=next(c for c in cases if c['id']==f['id']);c['ourCurrentOutput']=f['got']
source_cases=collections.defaultdict(list)
for e in m['cases']:
 for s in e['sources']:source_cases[(s['repository'],s['path'])].append(e['id'])
unsupported={
 'test_cover_complex.py':'Cover complexes / Mapper estimator are not the core complex API.',
 'test_dtm.py':'Distance-to-measure estimator is not exposed.',
 'test_dtm_rips_complex.py':'DTM-weighted Rips is not exposed.',
 'test_weighted_rips_complex.py':'Vertex-weighted Rips is not exposed (weighted alpha is a different construction).',
 'test_knn.py':'Nearest-neighbour estimator is not exposed.',
 'test_perslay.py':'Trainable PersLay is not exposed.',
 'test_remote_datasets.py':'Remote dataset download APIs are not exposed; third-party data not redistributed.',
 'test_subsampling.py':'Standalone subsampling API is not exposed; witness selection tested through witnessComplex.',
 'test_tangential_complex.py':'Tangential complexes are not exposed.',
 'test_time_delay.py':'Time-delay embeddings are not exposed.',
 'test_tomato.py':'ToMATo clustering is not exposed.',
 'test_wasserstein_barycenter.py':'Diagram barycentres are not exposed.',
 'test_wasserstein_with_tensors.py':'Tensor autodiff API is not exposed.',
 'test_off.py':'OFF reader API is not exposed.',
 'test_reader_utils.py':'Upstream file reader API is not exposed.',
 'test_persistence_graphical_tools.py':'Plotting API is not exposed.',
 'test_representations_preprocessing.py':'Scikit-learn preprocessing API is not exposed.',
}
coverage=[]
for row in json.loads((R/'source-inventory.json').read_text()):
 ids=source_cases.get((row['repository'],row['path']),[]);reason=unsupported.get(pathlib.Path(row['path']).name)
 coverage.append(dict(repository=row['repository'],commit=row['commit'],path=row['path'],url=row['url'],namedTests=row['tests'],caseIds=ids,status='partially converted' if ids else 'out of scope' if reason else 'inventoried; not yet converted',reason=reason))
m['sourceCoverage']=coverage
m['coverageLimit']='This is a broad recorded batch, not exhaustive conversion of every inventoried source. Remaining C++ tests, documentation examples, tutorial datasets and papers require further review; inventory-only is never counted as converted or out of scope.'
m['paperSources']=[dict(url='https://inria.hal.science/hal-01005601v2/file/RR-8548.pdf',title='The GUDHI Library: Simplicial Complexes and Persistent Homology',status='not converted',reason='HAL full text returned an access-denied challenge. No published numerical values inferred from search snippets. Other module papers remain unreviewed.')]
m['datasetPolicy']='No upstream code/comments retained. Checkouts and venv ignored. Unreviewed external/COIL/tutorial datasets referenced in sourceCoverage and not redistributed.'
(O/'MANIFEST.json').write_text(json.dumps(m,indent=2)+'\n');(O/'cases.json').write_text(json.dumps(cases,separators=(',',':'))+'\n')
c=next(c for c in cases if c['id']=='delaunayCech-001')
(O/'DISAGREEMENTS.md').write_text('''# GUDHI disagreements

## delaunayCech-001

Source: `src/python/test/test_delaunay_complex.py::test_infinite_threshold`,
GUDHI 3.13.0 release commit `5dbe510bed5d8d700ec7243fd915769fb67964a2`.
The values below have already been converted from squared radii to radii.

Input:
```json
'''+json.dumps(c['input'],indent=2)+'''
```
GUDHI output (simplex, radius):
```json
'''+json.dumps(c['expected'],indent=2)+'''
```
Our current output (simplex, radius):
```json
'''+json.dumps(c['ourCurrentOutput'],indent=2)+'''
```
Exact analysis: the four integer points lie on the circle with centre
(1/2, 1/2), squared radius 1/2. Both diagonals have squared length 2.
Every boundary edge has minimum enclosing radius 1/2; either diagonal and
its two right triangles have minimum enclosing radius sqrt(1/2).
GUDHI selects diagonal {1,2}; our symbolic tie policy selects {0,3}.
Both satisfy the mathematical definition of a Delaunay triangulation and
its Delaunay–Čech filtration. Neither is mathematically wrong. Their
persistence diagrams agree exactly. The regression test pins our entire
current complex and separately checks this diagram equivalence. It does
not silently discard the simplex discrepancy or widen a tolerance.
''')
print(collections.Counter(e['status'] for e in m['cases']))
