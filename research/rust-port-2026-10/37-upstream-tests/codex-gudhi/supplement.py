"""Record additional examples, tutorial states and C++ case data."""
import harvest as h
import runpy,json,os,numpy as np,subprocess,pathlib,re
np.random.seed(1729)
for name in ['rips_complex_from_points_example','alpha_complex_from_points_example','simplex_tree_example','bottleneck_basic_example','diagram_vectorizations_distances_kernels']:
    p=h.UP/'src/python/example'/f'{name}.py'
    os.environ['PYTEST_CURRENT_TEST']=p.relative_to(h.UP).as_posix()+'::module'
    runpy.run_path(str(p),run_name='__main__')
# Tutorial has no persistence call; record the complete valid complexes after each cell.
p=h.ROOT/'tutorials/tutorials/Tuto-GUDHI-simplex-Trees.ipynb'
ns=dict(np=np,gd=h.g)
for i,c in enumerate(json.loads(p.read_text())['cells']):
    if c['cell_type']!='code' or i==3: continue
    os.environ['PYTEST_CURRENT_TEST']=f'tutorials/Tuto-GUDHI-simplex-Trees.ipynb::cell-{i}'
    exec(''.join(c['source']),ns)
    if 'st' in ns:
        st=h.baseST(ns['st'])
        # Invalid intermediate filtration remains indexed but is not a persistence input.
        if not st.make_filtration_non_decreasing():
            h.save('persistence',dict(simplices=list(st.get_filtration()),coeff=2,top=True,min=0),st.persistence(homology_coeff_field=2,persistence_dim_max=True))
# C++ documentation case: full output, not merely its asserted simplex counts.
pts=[[1,0],[0,1],[2,1],[3,2],[0,3],[3+np.sqrt(3),3],[1,4],[3,4],[2,4+np.sqrt(3)],[0,4],[-.5,2]]
for cap,r in [(1,1),(2,1),(5,1e50)]:
    text=f'{len(pts)} 2 {cap} {r}\n'+'\n'.join(' '.join(map(str,p)) for p in pts)+'\n'
    out=json.loads(subprocess.check_output([str(h.ROOT/'cech_oracle')],input=text,text=True))
    os.environ['PYTEST_CURRENT_TEST']='src/Cech_complex/test/test_cech_complex.cpp::Cech_complex_for_documentation'
    h.save('cech',dict(points=pts,maxRadius=r,maxSimplexDim=cap),out)
# Published exact zigzag index outputs (all pairs are asserted in this upstream test).
p=h.UP/'src/Zigzag_persistence/test/test_zigzag_persistence.cpp'
s=p.read_text(); body=s.split('get_boundaries()')[1].split('BOOST_AUTO_TEST_CASE')[0]
bounds=[list(map(int,re.findall(r'\d+',x))) for x in re.findall(r'\{([^{}]*)\}',body)]
ops=[]
for i,b in enumerate(bounds):
    ops.append(dict(type='remove',cell=b[0]) if i in [14,15,24,25,26,28] else dict(type='insert',cell=i,boundary=b,dim=max(0,len(b)-1)))
block=s.split('BOOST_AUTO_TEST_CASE(zigzag_persistence_single)')[1].split('BOOST_AUTO_TEST_CASE')[0]
pairs=[[int(d),[int(b),'inf' if int(e)==-1 else int(e)]] for d,b,e in re.findall(r'realIndices.emplace_back\((\d+), (\d+), (-?\d+)\)',block)]
os.environ['PYTEST_CURRENT_TEST']='src/Zigzag_persistence/test/test_zigzag_persistence.cpp::zigzag_persistence_single'
h.save('zigzag',dict(ops=ops),pairs)
# Bundled small synthetic data under the repository MIT licence. No COIL or external datasets.
for p in sorted((h.UP/'data/bitmap').glob('*.txt')):
    if 'periodic' in p.name or 'torus' in p.name: continue
    print('Loading',p.name,flush=True)
    cub=h.base(perseus_file=str(p))
    values=np.array(cub.top_dimensional_cells())
    os.environ['PYTEST_CURRENT_TEST']=p.relative_to(h.UP).as_posix()+'::data'
    h.save('cubical',dict(values=values.ravel().tolist(),shape=list(values.shape)),cub.persistence(homology_coeff_field=2))
p=h.UP/'data/filtered_simplicial_complex/Klein_bottle_complex.fsc'
for coeff in [2,3,11]:
    st=h.baseST()
    for line in p.read_text().splitlines():
        a=line.split()
        if a:st.insert(list(map(int,a[1:-1])),filtration=float(a[-1]))
    os.environ['PYTEST_CURRENT_TEST']=p.relative_to(h.UP).as_posix()+f'::data-coeff-{coeff}'
    h.save('persistence',dict(simplices=list(st.get_filtration()),coeff=coeff,top=True,min=0),st.persistence(homology_coeff_field=coeff,persistence_dim_max=True))
# Witness adaptation: use the C++ test's grid coordinates as a common cloud;
# explicitly record the API-compatible landmark selection and the changed witnesses.
landmarks=[[-2,-2],[-2,0],[-2,2],[0,-2],[0,2],[2,-2],[2,0],[2,2]]
witnesses=[[-2,-1],[-2,1],[-1,-2],[-1,-1],[-1,1],[-1,2],[1,-2],[1,-1],[1,1],[1,2],[2,-1],[2,1]]
cloud=landmarks+witnesses
for count in [4,8,20]:
    selected=[0]
    while len(selected)<count:
        selected.append(max((j for j in range(len(cloud)) if j not in selected),key=lambda j:(min(sum((a-b)**2 for a,b in zip(cloud[j],cloud[q])) for q in selected),-j)))
    for relaxation in [0,1,8.01]:
        st=h.g.EuclideanWitnessComplex(landmarks=[cloud[j] for j in selected],witnesses=cloud).create_simplex_tree(max_alpha_square=relaxation,limit_dimension=3)
        os.environ['PYTEST_CURRENT_TEST']='src/Witness_complex/test/test_euclidean_simple_witness_complex.cpp::simple_witness_complex-derived-common-cloud'
        h.save('witness',dict(points=cloud,landmarks=count,maxSquaredRelaxation=relaxation,maxSimplexDim=3,selectedInputIndices=selected),list(st.get_filtration()))
(h.OUT/'supplement.json').write_text(json.dumps(h.records,indent=2)+'\n')
