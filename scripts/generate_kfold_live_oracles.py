#!/usr/bin/env python3
"""Fresh small-case rhomboidtiling comparisons, with full mosaic cell values.

The external CLI is never linked into the package. The recorded cell keys are
intersection/union of order-k mosaic vertex labels, so tests can also recognize
simplices introduced by triangulating a non-simplicial mosaic cell.
"""
import argparse
import importlib.util
import json
import math
from pathlib import Path
import random

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--oracle',type=Path,required=True)
parser.add_argument('--output',type=Path,default=Path(__file__).resolve().parents[1]/'test/fixtures/python_kfold_live.json')
args=parser.parse_args()
root=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('kfold_generator',root/'rust/tda-core/tests/fixtures/kfold/gen_kfold_fixture.py')
module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
cases=[]
for trial in range(4):
    rng=random.Random(20261004+trial);points=[[rng.uniform(-1,1) for _ in range(3)] for _ in range(7+trial%2)]
    cutoff=sum((max(p[d] for p in points)-min(p[d] for p in points))**2 for d in range(3))
    slices=module.run_oracle(str(args.oracle),points,3)
    for k in [1,2,3]:
        cells=[]
        for vertices,radius in slices[k]:
            assert math.isfinite(radius) and radius>=0
            if radius<=cutoff: cells.append(dict(vertices=[list(v) for v in vertices],filtration=radius))
        assert cells
        cases.append(dict(points=points,k=k,cutoff=cutoff,cells=cells))
out=dict(oracle='geoo89/rhomboidtiling',commit='87d13fd2523be67d96d4da1ac708014fb84a446d',
         build_notes='CGAL >=4.10 type aliases documented by upstream; output precision 17; no computation changes',seed=20261004,cases=cases)
args.output.parent.mkdir(parents=True,exist_ok=True)
args.output.write_text(json.dumps(out,separators=(',',':'),allow_nan=False)+'\n')
print(args.output)
