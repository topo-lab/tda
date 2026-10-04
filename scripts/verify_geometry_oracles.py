#!/usr/bin/env python3
"""Verify live WASM geometry with independent NumPy/SciPy/ellphi/GEOS paths.

Ellipsoid fitting compares covariance-derived shape matrices, never frame signs.
Every nerve simplex is solved as a primal convex minimax problem in SciPy;
feasible dual weights also certify a lower bound. Wing births are bracketed by
GEOS polygon intersections, followed by exhaustive flag expansion. No shipped
optimizer or birth routine is used by this verifier.
"""
import itertools
import json
import math
import sys
from importlib.metadata import version
import numpy as np
from scipy.optimize import minimize
from shapely.geometry import Polygon
import ellphi


def shape(g):
    frame=np.asarray(g['frame']); axes=np.asarray(g['semiAxes'])
    return frame.T@np.diag(axes**2)@frame


def minimax(centers,matrices):
    n,dim=centers.shape
    def quadratics(x):
        delta=x-centers
        return np.einsum('ni,nij,nj->n',delta,matrices,delta)
    start=centers.mean(axis=0)
    def constraints(z): return z[-1]-quadratics(z[:-1])
    def jac(z): return np.c_[-2*np.einsum('nij,nj->ni',matrices,z[:-1]-centers),np.ones(n)]
    result=minimize(lambda z:z[-1],np.r_[start,max(quadratics(start))],jac=lambda z:np.r_[np.zeros(dim),1],
                    constraints={'type':'ineq','fun':constraints,'jac':jac},bounds=[(None,None)]*dim+[(0,None)],
                    method='SLSQP',options={'ftol':1e-12,'maxiter':1000})
    # SLSQP can report a linesearch failure at an accurate optimum. Accept
    # only a finite primal point with the independent narrow dual enclosure
    # below; optimizer status by itself is not a correctness certificate.
    assert np.all(np.isfinite(result.x)), result.message
    x=result.x[:-1]; upper=float(max(quadratics(x)))
    # KKT weights are found independently from the primal gradient. Any
    # nonnegative normalized weights give a valid lower bound, even if the
    # auxiliary optimizer does not converge.
    gradient=2*np.einsum('nij,nj->ni',matrices,x-centers)
    active=np.where(quadratics(x)>=upper-1e-7*max(1,upper))[0]
    if len(active)==1: weights=np.ones(1)
    else:
        fit=minimize(lambda w:float(np.sum((w@gradient[active])**2)),np.full(len(active),1/len(active)),
                     bounds=[(0,1)]*len(active),constraints={'type':'eq','fun':lambda w:w.sum()-1},
                     method='SLSQP',options={'ftol':1e-20,'maxiter':1000})
        weights=np.maximum(fit.x,0); weights/=weights.sum()
    a=np.einsum('n,nij->ij',weights,matrices[active]); b=np.einsum('n,nij,nj->i',weights,matrices[active],centers[active])
    constant=float(np.einsum('n,ni,nij,nj->',weights,centers[active],matrices[active],centers[active]))
    lower=max(0.,constant-float(b@np.linalg.solve(a,b)))
    assert lower<=upper+1e-9 and upper-lower<=1e-7*max(1,upper), (lower,upper)
    return lower,upper,result.success


def verify(payload):
    assert payload['cases'], 'empty oracle input'
    counts={'ellipsoid_simplices':0,'ellipsoid_flag_simplices':0,'ellphi_pairs':0,'wing_pairs':0,'wing_simplices':0,'certified_despite_slsqp_status':0}
    for case in payload['cases']:
        data={tuple(sorted(s['vertices'])):s['filtration'] for s in case['simplices']}
        assert len(data)==len(case['simplices']), 'duplicate simplex'
        n=len(case['geometry'])
        expected=set(s for size in range(1,5) for s in itertools.combinations(range(n),size))
        assert set(data)==expected, 'full enumeration missing or extra simplices'
        if case['kind']=='ellipsoid':
            centers=np.array([g['center'] for g in case['geometry']]); shapes=np.array([shape(g) for g in case['geometry']])
            for i,g in enumerate(case['geometry']):
                neighbors=np.argsort(np.sum((centers-centers[i])**2,axis=1),kind='stable')[:case['k']]
                cloud=centers[neighbors]; centered=cloud-cloud.mean(axis=0)
                values,frame=np.linalg.eigh(centered.T@centered)
                values=values[::-1]; frame=frame[:,::-1]
                axes=np.maximum(np.sqrt(np.maximum(values,0)/values[0]),1e-4) if case['mode']=='pca' else np.r_[np.ones(centers.shape[1]-1),1/case['mode']]
                reference=frame@np.diag(axes**2)@frame.T
                assert np.max(abs(reference-shapes[i]))<1e-8, 'PCA shape matrix'
            matrices=np.linalg.inv(shapes)
            pair_births={}
            for subset,filtration in data.items():
                assert math.isfinite(filtration) and filtration>=0
                if len(subset)==1: assert filtration==0
                else:
                    ids=list(subset); lower,upper,success=minimax(centers[ids],matrices[ids])
                    counts['certified_despite_slsqp_status']+=int(not success)
                    value=(filtration/2)**2
                    # The shipped radius solver advertises a 1e-6 relative
                    # enclosure. Squaring doubles the relative uncertainty;
                    # permit both sides of that numerical enclosure.
                    assert lower*(1-6e-6)-1e-9<=value<=upper*(1+6e-6)+1e-9, (subset,filtration,lower,upper)
                    assert abs(filtration-2*math.sqrt(upper))<=3e-6*max(1,filtration), (subset,filtration,upper)
                    if len(subset)==2:
                        coefs=[]
                        for i in ids:
                            m=matrices[i];c=centers[i];dim=len(c)
                            coefs.append(np.r_[[m[j,k] for j in range(dim) for k in range(j,dim)],-m@c,c@m@c])
                        radius=ellphi.tangency(*coefs).t
                        pair_births[subset]=2*radius
                        assert abs(filtration-2*radius)<=3e-6*max(1,filtration), 'fresh ellphi tangency'
                        counts['ellphi_pairs']+=1
                counts['ellipsoid_simplices']+=1
            flag={tuple(sorted(s['vertices'])):s['filtration'] for s in case['rips_simplices']}
            assert len(flag)==len(case['rips_simplices']) and set(flag)==expected, 'flag enumeration'
            for subset,value in flag.items():
                birth=max((pair_births[e] for e in itertools.combinations(subset,2)),default=0)
                assert abs(value-birth)<=3e-6*max(1,birth), ('ellipsoid flag',subset,value,birth)
                counts['ellipsoid_flag_simplices']+=1
        elif case['kind']=='wing':
            births={}
            for i,j in itertools.combinations(range(n),2):
                def overlap(eps):
                    a,b=case['geometry'][i],case['geometry'][j]
                    return Polygon(np.asarray(a['point'])+eps*np.asarray(a['outline'])).intersects(Polygon(np.asarray(b['point'])+eps*np.asarray(b['outline'])))
                lo,hi=0.,1.
                while not overlap(hi): hi*=2; assert hi<1e8
                for _ in range(60):
                    mid=(lo+hi)/2
                    if overlap(mid): hi=mid
                    else: lo=mid
                births[i,j]=hi; counts['wing_pairs']+=1
            for subset,value in data.items():
                expected=max((births[e] for e in itertools.combinations(subset,2)),default=0)
                assert abs(value-expected)<=1e-8*max(1,expected), (subset,value,expected)
                counts['wing_simplices']+=1
        else: raise AssertionError('unknown geometry kind')
    assert all(counts[p] for p in ['ellipsoid_simplices','ellipsoid_flag_simplices','ellphi_pairs','wing_pairs','wing_simplices']), 'all oracle families must execute'
    return dict(counts,versions={p:version(p) for p in ['numpy','scipy','shapely','ellphi']})


if __name__=='__main__': print(json.dumps(verify(json.load(sys.stdin))))
