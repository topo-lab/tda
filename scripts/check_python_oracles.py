#!/usr/bin/env python3
"""Regenerate references into a temporary directory and test the live WASM.

Requires built dist/, Node on PATH, and requirements-oracles.txt. --extended
also requires requirements-oracles-extended.txt and a CBC executable on PATH.
--rhomboid enables the separately built C++ reference. No fixture is overwritten.
"""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--extended',action='store_true')
parser.add_argument('--rhomboid',type=Path)
args=parser.parse_args()
root=Path(__file__).resolve().parents[1]
def run(command,env=None): subprocess.run(command,cwd=root,env=env,check=True)
with tempfile.TemporaryDirectory(prefix='tda-live-oracles-') as temporary:
    temp=Path(temporary); env=dict(os.environ,ORACLE_PYTHON=sys.executable)
    run([sys.executable,'scripts/generate_python_oracles.py',str(temp/'base.json')])
    run([sys.executable,'scripts/generate_pair_oracles.py','--output',str(temp/'pairs.json')])
    run([sys.executable,'scripts/generate_zigzag_oracles.py','--output',str(temp/'zigzag.json')])
    run([sys.executable,'scripts/generate_delaunay_cech_oracle.py',str(temp/'delaunay_cech.json')])
    run([sys.executable,'scripts/generate_vineyard_oracles.py','--output',str(temp/'vineyard.json')])
    env.update(TDA_PYTHON_ORACLE_FILE=str(temp/'base.json'),TDA_PAIR_ORACLE_FILE=str(temp/'pairs.json'),TDA_ZIGZAG_ORACLE_FILE=str(temp/'zigzag.json'),TDA_DCECH_ORACLE_FILE=str(temp/'delaunay_cech.json'),TDA_VINEYARD_ORACLE_FILE=str(temp/'vineyard.json'))
    run(['node','scripts/run_test_files.mjs','test/python_oracles.test.mjs','test/exact_simplex_pairs.test.mjs','test/python_zigzag.test.mjs','test/delaunay_cech.test.mjs','test/vineyard_gudhi.test.mjs'],env)
    if args.extended:
        run(['node','scripts/check_geometry_oracles.mjs'],env)
        run([sys.executable,'scripts/generate_homcloud_volume_fixtures.py','--out-dir',str(temp/'homcloud')])
        env.update(TDA_HOMCLOUD_ORACLE_DIR=str(temp/'homcloud'),HOMCLOUD_PYTHON=sys.executable)
        run(['node','scripts/run_test_files.mjs','test/volume_optimal.test.mjs','test/volume_optimal_regression.test.mjs','test/volume_optimal_exhaustive.test.mjs'],env)
    if args.rhomboid:
        run([sys.executable,'scripts/generate_kfold_live_oracles.py','--oracle',str(args.rhomboid),'--output',str(temp/'kfold.json')])
        env['TDA_KFOLD_ORACLE_FILE']=str(temp/'kfold.json')
        run(['node','scripts/run_test_files.mjs','test/live_kfold_oracles.test.mjs'],env)
    run(['node','scripts/check_box_oracle.mjs'],env)
print('Fresh Python/C++ oracle checks passed; committed fixtures unchanged.')
