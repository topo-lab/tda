"""Normalize recorded data, retaining provenance and original outputs."""
import pathlib,json,math,hashlib,subprocess
import numpy as np
import gudhi as g
from gudhi.wasserstein import wasserstein_distance
R=pathlib.Path(__file__).resolve().parent
O=R.parents[3]/'test/fixtures/upstream/gudhi'
SHA=subprocess.check_output(['git','-C',str(R/'upstream'),'rev-parse','HEAD'],text=True).strip()
TSHA=subprocess.check_output(['git','-C',str(R/'tutorials'),'rev-parse','HEAD'],text=True).strip()
def decode(x):
 if isinstance(x,list):return [decode(v) for v in x]
 if isinstance(x,dict):return {k:decode(v) for k,v in x.items()}
 return {'inf':math.inf,'-inf':-math.inf,'nan':math.nan}.get(x,x) if isinstance(x,str) else x
def encode(x):
 if isinstance(x,np.ndarray):return encode(x.tolist())
 if isinstance(x,np.generic):return encode(x.item())
 if isinstance(x,(list,tuple)):return [encode(v) for v in x]
 if isinstance(x,dict):return {k:encode(v) for k,v in x.items()}
 if isinstance(x,float) and not math.isfinite(x):return str(x)
 return x
cases=[];entries=[];seen={}
for rec in json.loads((O/'observed.json').read_text())+json.loads((O/'supplement.json').read_text()):
 k=rec['kind']; i=decode(rec['input']); exp=decode(rec['expected']); reason=None; note=[]
 if k=='rips':
  if i.get('sparse') is not None: reason='Sparse Rips approximation parameter is not exposed by our API.'
  inp=dict(points=i.get('points'),matrix=i.get('distance_matrix'),maxEdgeLength=i.get('max_edge_length',math.inf),maxSimplexDim=i.get('build',{}).get('max_dimension',1))
 elif k in ['alpha','delaunayCech','delaunay']:
  b=i.get('build',{});pts=i.get('points',[]); weights=i.get('weights'); dim=len(pts[0]) if len(pts) else 0
  if not len(pts):reason='Our point-cloud API requires a nonempty point cloud.'
  elif dim>3:reason='Our alpha and Delaunay–Čech builders support ambient dimension at most three.'
  elif weights is not None and any(w<0 for w in weights):reason='Our weighted alpha API accepts only nonnegative finite weights.'
  if k=='delaunay' and b.get('filtration') not in ['alpha','cech']:reason='An unfiltered Delaunay triangulation with NaN values is not a public API operation.'
  if b.get('default_filtration_value'):reason='NaN-valued triangulations are not public filtered complexes.'
  target='alpha' if k=='alpha' or b.get('filtration')=='alpha' else 'delaunayCech'
  inp=dict(points=[p+[0]*(3-dim) for p in pts] if target=='alpha' else pts)
  if weights is not None:inp['weights']=weights
  cutoff=b.get('max_alpha_square',math.inf)
  inp['maxSquaredRadius' if target=='alpha' else 'maxRadius']=cutoff if target=='alpha' else math.sqrt(cutoff)
  if not reason:
   opts=dict(points=pts,precision='exact')
   if weights is not None:opts['weights']=weights
   st=(g.AlphaComplex if target=='alpha' else g.DelaunayCechComplex)(**opts).create_simplex_tree(max_alpha_square=cutoff)
   exp=list(st.get_filtration())
   if target=='delaunayCech':exp=[(s,math.sqrt(v)) for s,v in exp]
   note+=['Recomputed with precision=exact; lower-dimensional alpha points embedded isometrically in R3.']
   if target=='delaunayCech':note+=['Converted squared radius to radius with sqrt.']
  k=target
 elif k=='cubical':
  inp=i
  if any(not math.isfinite(v) for v in i['values']):reason='Our cubical API requires finite top-cell values.'
 elif k=='persistence':
  inp=dict(simplices=i['simplices'],coeff=i['coeff'],minPersistence=max(0,i['min']))
  if i['min']<0:reason='Keeping zero-persistence intervals is not supported by our minPersistence contract.'
  # Our API computes top homology; request it upstream as well.
  st=g.SimplexTree()
  for s,v in inp['simplices']:st.insert(s,filtration=v)
  exp=st.persistence(homology_coeff_field=inp['coeff'],persistence_dim_max=True,min_persistence=inp['minPersistence'])
  note+=['Recomputed with persistence_dim_max=True to match our all-dimensions API.']
 elif k=='bottleneck':
  inp=dict(a=i['a'],b=i['b']);exp=g.bottleneck_distance(np.array(i['a']).reshape(-1,2),np.array(i['b']).reshape(-1,2),e=0)
  note+=['Recomputed with e=0: exact bottleneck, rather than upstream approximation e.']
 elif k=='wasserstein':
  opts=i.get('options',{});inp=dict(a=i['a'],b=i['b'],order=opts.get('order',1),internalP=opts.get('internal_p',math.inf))
  if opts.get('keep_essential_parts') is False:reason='Dropping essential parts is not an option in our distance API.'
  exp=exp[0] if opts.get('matching') else exp
 elif k in ['landscape','betti']:
  inp=i
  if any(not math.isfinite(v) for v in i['grid']):reason='Our representation grids require finite values; upstream inferred NaN endpoints from an empty diagram.'
  if k=='landscape':exp=(np.array(exp)/math.sqrt(2)).reshape(i['layers'],-1).tolist();note+=['Divided GUDHI landscape values by sqrt(2) to obtain unscaled tents.']
 elif k=='image':
  nx,ny=i['resolution'];a,b,c,d=i['range'];weights=i['weights'];pairs=i['pairs']
  powers=[p for p in [0,1,2] if all(abs(w-(y-x)**p)<1e-14 for w,(x,y) in zip(weights,pairs))]
  if nx<2 or ny<2 or not b>a or not d>c:reason='Degenerate image ranges cannot be expressed by our positive-area bounds.'
  if not powers:reason='Upstream image uses a weight callback not expressible as persistence^weightPower.'
  inp=dict(pairs=pairs,resolution=[ny,nx],sigma=i['sigma'],weightPower=powers[0] if powers else 1,bounds=dict(birthMin=a-(b-a)/(2*(nx-1)),birthMax=b+(b-a)/(2*(nx-1)),persMin=c-(d-c)/(2*(ny-1)),persMax=d+(d-c)/(2*(ny-1))))
  exp=(np.array(exp)*(2*math.pi*i['sigma']**2)).tolist()
  note+=['Multiplied normalized GUDHI Gaussian densities by 2*pi*sigma^2 to match our unnormalized Gaussian kernel.', 'Expanded bounds by half an endpoint-grid step so our pixel centres coincide with GUDHI samples.']
 elif k=='unsupportedWitness':
  inp=i;reason='Our witness API selects landmarks from one common cloud; independent landmark/witness sets, nearest-neighbour tables and strong witness constructions are not exposed.'
 elif k in ['cech','zigzag','witness']:inp=i
 else:raise ValueError(k)
 source=rec['source'];path,_,test=source.partition('::');tutorial=path.startswith('tutorials/')
 repo='https://github.com/GUDHI/TDA-tutorial' if tutorial else 'https://github.com/GUDHI/gudhi-devel';sha=TSHA if tutorial else SHA
 payload=encode(dict(kind=k,input=inp,expected=exp))
 key=json.dumps(payload,sort_keys=True,allow_nan=False)
 if key in seen:
  seen[key]['sources'].append(dict(url=f'{repo}/blob/{sha}/{path}',repository=repo,commit=sha,path=path,test=test));continue
 id=k+'-'+str(sum(e['id'].startswith(k+'-') for e in entries)+1).zfill(3)
 entry=dict(id=id,status='out of scope' if reason else 'converted',reason=reason,sources=[dict(url=f'{repo}/blob/{sha}/{path}',repository=repo,commit=sha,path=path,test=test)],version='3.13.0',licence='MIT (repository); file-specific licences recorded separately where present',expectedObtained='Executed installed GUDHI 3.13.0 on recorded runtime inputs; original upstream output retained.',normalization=note,tolerance=dict(relative=2**-44 if k in ['alpha','cech','delaunayCech'] else 1e-12,absolute=0,reason='Geometry accuracy contract 2^-44 relative; zero must agree exactly.' if k in ['alpha','cech','delaunayCech'] else 'Floating-point backend arithmetic; integer combinatorics and Betti/zigzag indices compared exactly.'))
 payload['id']=id;payload['upstreamObserved']=rec['expected'];payload['observedInput']=rec['input']
 if not reason:cases.append(payload)
 else:entry['input']=encode(inp);entry['upstreamObserved']=rec['expected']
 entries.append(entry);seen[key]=entry
(O/'cases.json').write_text(json.dumps(cases,separators=(',',':'),allow_nan=False)+'\n')
(O/'MANIFEST.json').write_text(json.dumps(dict(package='GUDHI',repository='https://github.com/GUDHI/gudhi-devel',release='tags/gudhi-release-3.13.0',commit=SHA,installedVersion=g.__version__,inventory='research/rust-port-2026-10/37-upstream-tests/codex-gudhi/source-inventory.json',cases=entries),indent=2)+'\n')
print(len(cases),'converted;',len(entries)-len(cases),'out of scope')
