"""Original runtime observer: records data crossing GUDHI's Python API."""
import os, json, math, pathlib, subprocess, ast
import numpy as np
import gudhi as g
import pytest
ROOT=pathlib.Path(__file__).resolve().parent
UP=ROOT/'upstream'
OUT=ROOT.parents[3]/'test/fixtures/upstream/gudhi'
OUT.mkdir(parents=True,exist_ok=True)
records=[]
trees=[]
def clean(x):
    if isinstance(x,np.ndarray): return clean(x.tolist())
    if isinstance(x,np.generic): return clean(x.item())
    if isinstance(x,float) and not math.isfinite(x): return str(x)
    if isinstance(x,(list,tuple)): return [clean(v) for v in x]
    if isinstance(x,dict): return {str(k):clean(v) for k,v in x.items()}
    return x

def save(kind,inp,out):
    try:
        source=os.environ.get('PYTEST_CURRENT_TEST','').split(' (')[0]
        if not source: return
        source=source[source.find('src/'):] if 'src/' in source else source
        item=dict(kind=kind,input=clean(inp),expected=clean(out),source=source)
        json.dumps(item,allow_nan=False)
        if len(json.dumps(item))<2000000: records.append(item)
    except (TypeError,ValueError): pass

for name,kind in [('RipsComplex','rips'),('AlphaComplex','alpha'),('DelaunayComplex','delaunay'),('DelaunayCechComplex','delaunayCech')]:
    base=getattr(g,name)
    def build(base,name,kind):
        class Observer(base):
            def __init__(self,*a,**kw):
                super().__init__(*a,**kw)
                self._inputs=kw.copy()
                if a: self._inputs['points']=a[0]
            def create_simplex_tree(self,*a,**kw):
                st=super().create_simplex_tree(*a,**kw)
                if st.num_simplices()<=2000 and st.num_vertices()<=64:
                    inp=dict(self._inputs); inp['build']=kw.copy()
                    if a: inp['build']['max_dimension']=a[0]
                    if kind!='alpha' or inp.get('precision','safe')!='fast':
                        save(kind,inp,list(st.get_filtration()))
                return st
        return Observer
    setattr(g,name,build(base,name,kind))
base=g.CubicalComplex
class Cubical(base):
    def __init__(self,*a,**kw):
        super().__init__(*a,**kw)
        if self.num_simplices()<=4000:
            values=np.array(self.top_dimensional_cells())
            # A fresh object avoids altering the tested object's persistence state.
            c=base(top_dimensional_cells=values)
            save('cubical',dict(values=values.ravel().tolist(),shape=list(values.shape)),c.persistence(homology_coeff_field=2))
g.CubicalComplex=Cubical
baseST=g.SimplexTree
class Tree(baseST):
    def __init__(self,*a,**kw):
        super().__init__(*a,**kw)
        trees.append(self)
    def compute_persistence(self,*a,**kw):
        out=super().compute_persistence(*a,**kw)
        if self.num_simplices()<=2000:
            # Recompute on a separate plain tree to obtain full pairs.
            st=baseST(self)
            pairs=st.persistence(*a,**kw)
            save('persistence',dict(simplices=list(self.get_filtration()),coeff=kw.get('homology_coeff_field',a[0] if a else 11),top=kw.get('persistence_dim_max',False),min=kw.get('min_persistence',0)),pairs)
        return out
    def persistence(self,*a,**kw):
        out=super().persistence(*a,**kw)
        if self.num_simplices()<=2000:
            save('persistence',dict(simplices=list(self.get_filtration()),coeff=kw.get('homology_coeff_field',a[0] if a else 11),top=kw.get('persistence_dim_max',False),min=kw.get('min_persistence',0)),out)
        return out
g.SimplexTree=Tree
orig=g.bottleneck_distance
def bottleneck(a,b,*args,**kw):
    out=orig(a,b,*args,**kw)
    save('bottleneck',dict(a=a,b=b,e=kw.get('e',args[0] if args else None)),out)
    return out
g.bottleneck_distance=bottleneck
import gudhi.wasserstein as w
origw=w.wasserstein_distance
def wasserstein(a,b,*args,**kw):
    out=origw(a,b,*args,**kw)
    save('wasserstein',dict(a=a,b=b,options=kw),out)
    return out
w.wasserstein_distance=wasserstein
for name in ['EuclideanWitnessComplex','EuclideanStrongWitnessComplex','WitnessComplex','StrongWitnessComplex']:
    baseW=getattr(g,name)
    def observe_witness(baseW,name):
        class Witness(baseW):
            def __init__(self,*a,**kw):
                super().__init__(*a,**kw);self._inputs=kw.copy()
            def create_simplex_tree(self,*a,**kw):
                st=super().create_simplex_tree(*a,**kw)
                save('unsupportedWitness',dict(constructor=name,arguments=self._inputs,build=kw),list(st.get_filtration()))
                return st
        return Witness
    setattr(g,name,observe_witness(baseW,name))
class Snapshots:
    def pytest_runtest_teardown(self,item,nextitem):
        for tree in trees:
            if tree.num_simplices()>2000:continue
            st=baseST(tree)
            if st.make_filtration_non_decreasing():continue
            save('persistence',dict(simplices=list(st.get_filtration()),coeff=2,top=True,min=0),st.persistence(homology_coeff_field=2,persistence_dim_max=True))
        trees.clear()
from gudhi.representations import Landscape,BettiCurve,PersistenceImage
for cls,kind in [(Landscape,'landscape'),(BettiCurve,'betti'),(PersistenceImage,'image')]:
    old=cls.transform
    def wrap(old,kind):
        def transform(self,X):
            result=old(self,X)
            for dgm,values in zip(X,result):
                if len(dgm)>64: continue
                if kind=='landscape':
                    grid=self.grid_
                    inp=dict(pairs=dgm,grid=grid,layers=self.num_landscapes)
                elif kind=='betti': inp=dict(pairs=dgm,grid=self.grid_)
                else:
                    inp=dict(pairs=dgm,resolution=self.resolution,range=self.im_range_fixed_,sigma=self.bandwidth,weights=[self.weight(p) for p in np.column_stack([np.array(dgm)[:,0],np.diff(dgm,axis=1).ravel()])] if len(dgm) else [])
                save(kind,inp,values)
            return result
        return transform
    cls.transform=wrap(old,kind)
if __name__=='__main__':
    np.random.seed(1729)
    files=['rips_complex','alpha_complex','delaunay_complex','cubical_complex','cubical_persistence_low_dim','simplex_tree','bottleneck_distance','wasserstein_distance','representations','representations_interface','betti_curve_representations','sklearn_cech_persistence','sklearn_cubical_persistence','sklearn_rips_persistence','simplex_generators','witness_complex','euclidean_witness_complex','collapse_edges','simplex_tree_serialization']
    os.chdir(UP)
    rc=pytest.main(['-q','--disable-warnings']+[f'src/python/test/test_{n}.py' for n in files],plugins=[Snapshots()])
    (OUT/'observed.json').write_text(json.dumps(records,indent=2)+'\n')
    (ROOT/'execution.json').write_text(json.dumps(dict(pytest_exit=rc,recordings=len(records),gudhi=g.__version__),indent=2)+'\n')
