#!/usr/bin/env python3
"""Records cases.txt for rust/tda-core/tests/persistence_gudhi.rs: GUDHI's
persistence diagrams of the inputs of archive/cpp:test/native/test_tree_persistence.cpp,
the native test that compared the C++ reducer (now the Rust reducer's oracle,
on the archive/cpp branch) with GUDHI's Persistent_cohomology. That test needed
GUDHI's C++ headers and was skipped where they were missing (CI); this
recording takes GUDHI's side out of it for good, through GUDHI's Python
module, so the Rust reducer is checked against GUDHI in every gate run.

    python3 rust/tda-core/tests/fixtures/persistence_gudhi/record.py \
        > rust/tda-core/tests/fixtures/persistence_gudhi/cases.txt

GUDHI 3.12.0 (pip), 2026-10-16, tda-wasm 9bbbef70. Deterministic: integer
splitmix64 and exact dyadic values only; no floating-point function.

Cases (the C++ test's, case for case in kind):
  * random_<t>: 400 random simplex lists read as insert_simplex_and_subfaces
    reads them (faces implied at the smallest listed value containing them,
    repeated vertices and simplices merged): 4 to 12 vertex ids, dense,
    negative or near 2^31 - 1; 6 to 35 simplices of up to 5 vertices; values
    from a tie set with both zeros or uniform dyadic; 2 % +inf, 1 % -inf;
    fields 2, 3, 5, 7, 11, and 46337 on every 40th list;
  * rp2_<graded|at_once>: RP^2 (torsion: Z/2 differs from the odd fields),
    with two more components, an open loop and a lone vertex; fields 2, 3,
    46337;
  * flag_30: a Rips-like 2-skeleton (complete graph on 30 vertices, tied edge
    lengths on a 1/10 grid, GUDHI's expansion(2)), where the top dimension
    outnumbers the one below; fields 2, 5;
  * sparse: a complex where it does not; field 2;
  * vertices_only, empty.

Stored per case: the complex GUDHI built (every simplex with its increasing
vertex ids and the bits of its filtration value, in GUDHI's filtration order),
and per field GUDHI's diagram with persistence_dim_max=True (every pair
(dimension, birth, death), values as IEEE-754 bits in hex).
"""
import struct
import sys

import gudhi

MASK = (1 << 64) - 1


class Rng:
    def __init__(self, seed):
        self.s = seed & MASK

    def next(self):
        self.s = (self.s + 0x9E3779B97F4A7C15) & MASK
        z = self.s
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK
        return z ^ (z >> 31)

    def unit(self):
        return (self.next() >> 11) / 9007199254740992.0

    def below(self, n):
        return self.next() % n


def hexbits(x):
    return '%016x' % struct.unpack('<Q', struct.pack('<d', x))[0]


INF = float('inf')
LEVELS = [-0.0, 0.0, 0.25, 0.5, 0.5, 1.0, 2.0]


def random_list(rng, labels, count, max_size, ties):
    out = []
    for _ in range(count):
        m = 1 + rng.below(max_size)
        vs = [labels[rng.below(len(labels))] for _ in range(m)]
        if rng.below(10) == 0:
            vs.append(vs[0])  # a repeated vertex
        value = LEVELS[rng.below(7)] if ties else rng.unit()
        r = rng.below(100)
        if r < 2:
            value = INF
        elif r < 3:
            value = -INF
        out.append((vs, value))
    return out


def tree_of(listed):
    st = gudhi.SimplexTree()
    for vs, value in listed:
        st.insert(vs, filtration=value)
    return st


def emit(name, st, fields):
    simplices = list(st.get_filtration())
    print('case %s' % name)
    print('simplices %d' % len(simplices))
    for vs, value in simplices:
        print('s %s %s' % (hexbits(value), ' '.join(str(v) for v in vs)))
    for p in fields:
        st.compute_persistence(homology_coeff_field=p, min_persistence=0, persistence_dim_max=True)
        pairs = []
        for d in range(max(st.dimension(), 0) + 1):
            for b, e in st.persistence_intervals_in_dimension(d):
                pairs.append((d, float(b), float(e)))
        print('field %d pairs %d' % (p, len(pairs)))
        for d, b, e in pairs:
            print('p %d %s %s' % (d, hexbits(b), hexbits(e)))


def main():
    print('tda-wasm GUDHI persistence fixture, format 1')
    print('# Recorded by rust/tda-core/tests/fixtures/persistence_gudhi/record.py with GUDHI %s' % gudhi.__version__)
    print('# (Python), 2026-10-16, tda-wasm 9bbbef70; the inputs of test/native/test_tree_persistence.cpp.')
    rng = Rng(20261005)
    for trial in range(400):
        n = 4 + trial % 9
        kind = trial % 3
        labels = []
        for v in range(n):
            if kind == 0:
                labels.append(v)
            elif kind == 1:
                labels.append(v if v % 2 == 0 else -(v + 2))
            else:
                labels.append(2147483647 - 3 * v)
        listed = random_list(rng, labels, 6 + trial % 30, 2 + trial % 4, trial % 2 == 0)
        fields = [2, 3, 5, 7, 11] + ([46337] if trial % 40 == 0 else [])
        emit('random_%d' % trial, tree_of(listed), fields)
    tris = [(0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 4, 5), (0, 5, 1),
            (1, 2, 4), (2, 3, 5), (3, 4, 1), (4, 5, 2), (5, 1, 3)]
    for at_once in (False, True):
        listed = [(list(t), 0.0 if at_once else 1.0 + i / 10.0) for i, t in enumerate(tris)]
        listed += [([20, 21], 3.0), ([21, 22], 3.0), ([20, 22], 4.0), ([30], 5.0)]
        emit('rp2_%s' % ('at_once' if at_once else 'graded'), tree_of(listed), [2, 3, 46337])
    rng = Rng(30)
    flag = gudhi.SimplexTree()
    n = 30
    for i in range(n):
        flag.insert([i], filtration=0.0)
    lengths = {}
    for i in range(n):
        for j in range(i + 1, n):
            lengths[(i, j)] = rng.below(50) / 10.0
    for i in range(n):
        for j in range(i + 1, n):
            flag.insert([i, j], filtration=lengths[(i, j)])
    flag.expansion(2)
    emit('flag_30', flag, [2, 5])
    emit('sparse', tree_of([([0, 1, 2], 1.0), ([2, 3], 2.0), ([3, 4], 3.0), ([4, 5], 4.0), ([5, 0], 5.0)]), [2])
    emit('vertices_only', tree_of([([3], 0.5), ([1], 0.25), ([7], 0.25)]), [2])
    emit('empty', gudhi.SimplexTree(), [2])


if __name__ == '__main__':
    sys.exit(main())
