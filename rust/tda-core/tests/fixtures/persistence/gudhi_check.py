#!/usr/bin/env python3
"""Checks cases.txt against GUDHI, an independent oracle (development time only).

    python3 rust/tda-core/tests/fixtures/persistence/gudhi_check.py [cases.txt]

For every case and field, the recorded diagram and GUDHI's are compared as
multisets of (dimension, birth, death), every bit of the values included
(-0 is not +0). Simplicial cases: a gudhi.SimplexTree holding the recorded
simplices at their recorded values, persistence(homology_coeff_field=p,
persistence_dim_max=True). Cubical cases: gudhi.CubicalComplex of the
recorded image, its shape (NumPy order, the last axis fastest) reversed into
GUDHI's dimensions (the first axis fastest), persistence(
homology_coeff_field=p). GUDHI drops pairs of length zero (min_persistence=0
keeps death - birth > 0), as the reducer does.

GUDHI's fields stop at 46337 (Field_Zp's limit), so the diagrams over larger
primes (2147483647) are checked against the standard column reduction over
Z/p written out below instead (exact integers, the cells in the documented
order, facet j with the sign (-1)^j), independently of the C++ and the Rust.

GUDHI is not a dependency of anything in this repository: install it
(pip install gudhi) outside the checkout to run this. Exits non-zero when a
diagram differs.
"""

GUDHI_MAX_FIELD = 46337

import os
import struct
import sys

import gudhi

FORMAT = "tda-wasm persistence fixtures, format 1"


def bits(x):
    return struct.pack(">d", x).hex()


def multiset(pairs):
    return sorted((int(k), bits(b), bits(x)) for k, b, x in pairs)


def read(path):
    """The cases of cases.txt: name, arrays and {field: [[birth, death, ...] per dimension]}."""
    with open(path) as f:
        lines = f.read().splitlines()
    assert lines[0] == FORMAT, lines[0]
    cases, fields, case = [], [], None
    for line in lines[1:]:
        if not line or line.startswith("#"):
            continue
        key, _, rest = line.partition(" ")
        if key == "fields":
            fields = [int(t) for t in rest.split()]
        elif key == "case":
            case = {"name": rest, "diagrams": {p: [] for p in fields}}
        elif key == "end":
            cases.append(case)
            case = None
        elif key == "how":
            case["how"] = rest
        elif key == "pairs":
            t = rest.split()
            p, d = int(t[0]), int(t[1])
            assert len(case["diagrams"][p]) == d
            case["diagrams"][p].append([float(x) for x in t[2:]])
        else:
            case[key] = rest.split()
    return fields, cases


def recorded(case, p):
    out = []
    for d, values in enumerate(case["diagrams"][p]):
        out += [(d, values[i], values[i + 1]) for i in range(0, len(values), 2)]
    return out


def cells_of(case):
    """(dimension, value, facets) per cell, in the documented order."""
    if "vertices" in case:
        vertices = [int(t) for t in case["vertices"]]
        offsets = [int(t) for t in case["offsets"]]
        values = [float(t) for t in case["filtrations"]]
        simplices = [(sorted(vertices[offsets[i] : offsets[i + 1]]), values[i]) for i in range(len(values))]
        # value (-0 equal to +0), dimension, then the increasing vertex lists
        simplices.sort(key=lambda t: (t[1], len(t[0]), t[0]))
        index = {tuple(s): k for k, (s, _) in enumerate(simplices)}
        cells = []
        for s, v in simplices:
            facets = [] if len(s) == 1 else [index[tuple(s[:j] + s[j + 1 :])] for j in range(len(s))]
            cells.append((len(s) - 1, v, facets))
        return cells
    extents = [int(t) for t in case["shape"]][::-1]  # the first axis fastest
    sizes = [2 * e + 1 for e in extents]
    mult = [1]
    for z in sizes[:-1]:
        mult.append(mult[-1] * z)
    positions = [int(t) for t in case["cells"]]
    rank = {c: k for k, c in enumerate(positions)}
    cells = []
    for k, c in enumerate(positions):
        coords = [(c // mult[a]) % sizes[a] for a in range(len(sizes))]
        facets = []
        for a in range(len(sizes)):
            if coords[a] % 2 == 1:
                upper, lower = rank[c + mult[a]], rank[c - mult[a]]
                facets += [upper, lower] if (len(facets) // 2) % 2 == 0 else [lower, upper]
        cells.append((int(case["dims"][k]), float(case["filtrations"][k]), facets))
    return cells


def reduce_pairs(cells, p):
    """The standard column reduction over Z/p: (dimension, birth, death) of
    every pair of positive length and every essential class."""
    low_owner, columns, pairs = {}, [], []
    paired = [False] * len(cells)
    for k, (d, value, facets) in enumerate(cells):
        col = {}
        for j, f in enumerate(facets):
            col[f] = (col.get(f, 0) + (1 if j % 2 == 0 else p - 1)) % p
            if col[f] == 0:
                del col[f]
        while col:
            low = max(col)
            if low not in low_owner:
                break
            other = columns[low_owner[low]]
            factor = (-col[low] * pow(other[low], p - 2, p)) % p
            for r, c in other.items():
                col[r] = (col.get(r, 0) + factor * c) % p
                if col[r] == 0:
                    del col[r]
        columns.append(col)
        if col:
            low = max(col)
            low_owner[low] = k
            paired[low] = paired[k] = True
            if value - cells[low][1] > 0:
                pairs.append((d - 1, cells[low][1], value))
    for k, (d, value, _) in enumerate(cells):
        if not paired[k] and not columns[k]:
            pairs.append((d, value, float("inf")))
    return pairs


def gudhi_pairs(case, p):
    if "vertices" in case:
        vertices = [int(t) for t in case["vertices"]]
        offsets = [int(t) for t in case["offsets"]]
        values = [float(t) for t in case["filtrations"]]
        simplices = [(sorted(vertices[offsets[i] : offsets[i + 1]]), values[i]) for i in range(len(values))]
        st = gudhi.SimplexTree()
        # Faces first, so that every simplex keeps its own recorded value.
        for s, v in sorted(simplices, key=lambda t: len(t[0])):
            assert st.insert(s, v), f"{case['name']}: {s} listed twice"
        pairs = st.persistence(homology_coeff_field=p, persistence_dim_max=True)
    else:
        shape = [int(t) for t in case["shape"]]
        data = [float(t) for t in case["data"]]
        cc = gudhi.CubicalComplex(dimensions=shape[::-1], top_dimensional_cells=data)
        pairs = cc.persistence(homology_coeff_field=p)
    return [(k, b, x) for k, (b, x) in pairs]


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "cases.txt")
    fields, cases = read(path)
    total = agree = 0
    by_reduction = 0
    for case in cases:
        for p in fields:
            if p <= GUDHI_MAX_FIELD:
                got = gudhi_pairs(case, p)
            else:
                got = reduce_pairs(cells_of(case), p)
                by_reduction += 1
            want, got = multiset(recorded(case, p)), multiset(got)
            total += 1
            if want == got:
                agree += 1
            else:
                only_fixture = sorted(set(want) - set(got))[:5]
                only_gudhi = sorted(set(got) - set(want))[:5]
                print(f"DIFFER {case['name']} Z/{p}: {len(want)} recorded pairs, {len(got)} from GUDHI")
                print(f"  only recorded: {only_fixture}\n  only GUDHI: {only_gudhi}")
    print(
        f"{agree} of {total} diagrams (case x field) agree, bit for bit as multisets: with GUDHI "
        f"{gudhi.__version__} up to Z/{GUDHI_MAX_FIELD}, with the column reduction above for the "
        f"{by_reduction} past it"
    )
    return 0 if agree == total else 1


if __name__ == "__main__":
    sys.exit(main())
