#!/usr/bin/env python3
"""Build a pinned external test oracle, never a runtime dependency.

Needs a C++17 compiler, CGAL >=4.10 headers, Boost, GMP and MPFR. Uses the
CGAL type aliases documented by upstream, and 17-digit output precision.
No rhomboid computation is edited. The work directory must be new.
"""
import argparse
import json
import os
from pathlib import Path
import subprocess
import re

COMMIT='87d13fd2523be67d96d4da1ac708014fb84a446d'
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--work-dir',type=Path,required=True)
parser.add_argument('--prefix',type=Path,default=Path('/usr'))
args=parser.parse_args()
root=args.work_dir.resolve()
if root.exists(): raise FileExistsError(f'Choose a new oracle directory: {root}')
subprocess.run(['git','clone','--quiet','https://github.com/geoo89/rhomboidtiling.git',str(root)],check=True)
subprocess.run(['git','checkout','--quiet',COMMIT],cwd=root,check=True)
for dim in [2,3]:
    path=root/f'src/dimensional_traits_{dim}.h';source=path.read_text()
    source=source.replace(f'#include <CGAL/Regular_triangulation_euclidean_traits_{dim}.h>','')
    start=source.index('    // If using CGAL <4.10:');end=source.index('    static Regular_triangulation_finite_cells_iterator',start)
    cell='face' if dim==2 else 'cell';tag='Fb' if dim==2 else 'Cb';iterator='faces' if dim==2 else 'cells'
    aliases=f'''    // Author-documented CGAL >=4.10 types; computation code unchanged.
    typedef K Traits;
    typedef CGAL::Regular_triangulation_vertex_base_{dim}<K> Vbase;
    typedef CGAL::Triangulation_vertex_base_with_info_{dim}<PIndex,K,Vbase> Vb;
    typedef CGAL::Regular_triangulation_{cell}_base_{dim}<K> {tag};
    typedef CGAL::Triangulation_data_structure_{dim}<Vb,{tag}> Tds;
    typedef CGAL::Regular_triangulation_{dim}<K,Tds> Regular_triangulation;
    typedef typename K::Weighted_point_{dim} Weighted_point;
    typedef typename Regular_triangulation::Finite_{iterator}_iterator Regular_triangulation_finite_cells_iterator;

'''
    path.write_text(source[:start]+aliases+source[end:])
path=root/'src/main.cpp';source=path.read_text()
needle='std::ofstream ofile(outfile.c_str());'
assert source.count(needle)==1
path.write_text('#include <iomanip>\n'+source.replace(needle,needle+'\n    ofile << std::setprecision(17);'))
subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O2',f'-I{args.prefix}/include','src/main.cpp','src/rhomboid.cpp','src/utils.cpp',f'-L{args.prefix}/lib','-lgmp','-lmpfr','-o','oracle'],cwd=root,check=True)
version_text=(args.prefix/'include/CGAL/version.h').read_text()
cgal_version=re.search(r'^#define CGAL_VERSION (.+)$',version_text,re.M).group(1)
compiler=subprocess.check_output([os.environ.get('CXX','c++'),'--version'],text=True).splitlines()[0]
(root/'provenance.json').write_text(json.dumps(dict(commit=COMMIT,cgal=cgal_version,compiler=compiler,patches=['upstream documented CGAL type aliases','output precision 17'],prefix=str(args.prefix)),indent=2)+'\n')
print(root/'oracle')
