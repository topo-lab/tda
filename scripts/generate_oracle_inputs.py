#!/usr/bin/env python3
"""Generate the oracle-comparison fixtures of test/fixtures/oracle_inputs/.

Every input is produced here, from a seeded pseudo-random generator
(`random.Random`, so the bits do not depend on the NumPy version) or from a
construction written in this file. No input is copied from another project's
tests, examples or data. Expected outputs are numbers recorded from external
tools run on those inputs (development-time oracles, installed outside the
checkout, never linked or shipped) or from an independent reference written
here (a plain F2 column reduction, a brute-force search):

  suite          tools
  cripser        CubicalRipser (cripser), GUDHI CubicalComplex, Dionysus 2, plain F2 reduction
  gtda           giotto-tda
  homcloud       HomCloud, GUDHI AlphaComplex, plain F2 reduction
  phat_reference plain F2 column reduction (boundary-matrix reduction, as PHAT does)

Usage (one suite per interpreter; the interpreters are your own environments):
  ORACLE_PYTHON_CRIPSER=... python3 scripts/generate_oracle_inputs.py cripser
  python3 scripts/generate_oracle_inputs.py gtda       # needs giotto-tda 0.6.x
  python3 scripts/generate_oracle_inputs.py homcloud   # needs HomCloud 5.4 and GUDHI
  python3 scripts/generate_oracle_inputs.py phat_reference
  options: --out DIR (default test/fixtures/oracle_inputs)

Case format (read by test/oracle_cases_helpers.mjs): {id, kind, input,
expected, tolerance:{relative, absolute, reason}, oracle}; a case on which the
tool and the independent reference differ also has ourCurrentOutput (what this
package must produce), upstreamObserved (the tool's output), exactReference
and analysis.
"""
import argparse
import itertools
import json
import math
import random
import sys
from importlib.metadata import version
from pathlib import Path

INF = float('inf')
SEED = 20261021


def rng_for(*parts):
    return random.Random(f'{SEED}/' + '/'.join(str(p) for p in parts))


def jnum(x):
    """JSON form of a number: infinities as the strings the readers revive."""
    if x == INF:
        return 'inf'
    if x == -INF:
        return '-inf'
    return x


def jrows(obj):
    if isinstance(obj, (list, tuple)):
        return [jrows(o) for o in obj]
    if isinstance(obj, float):
        return jnum(obj)
    return obj


def values_for(rng, n, ties):
    if ties:
        levels = [round(k / 4, 2) for k in range(max(2, min(n, 5)))]
        return [rng.choice(levels) for _ in range(n)]
    return [rng.random() for _ in range(n)]


# ---------------------------------------------------------------------------
# An independent reference: F2 persistence of a filtered cell complex.
# ---------------------------------------------------------------------------

def f2_persistence(cells):
    """cells: list of (dim, value, [indices of facets in this list]) in an order
    where facets come first. Returns {dim: [(birth, death)]} with death INF for
    essential classes; zero-length pairs are left out."""
    pivot = {}
    cols = []
    used = set()
    out = {}
    for j, (dj, vj, bd) in enumerate(cells):
        col = 0
        for i in bd:
            col ^= 1 << i
        while col:
            low = col.bit_length() - 1
            if low in pivot:
                col ^= cols[pivot[low]]
            else:
                break
        cols.append(col)
        if col:
            low = col.bit_length() - 1
            pivot[low] = j
            used.add(low)
            di, vi, _ = cells[low]
            if vj > vi:
                out.setdefault(di, []).append((vi, vj))
        # a zero column is a birth; essential when never used as a pivot
    for j, (dj, vj, bd) in enumerate(cells):
        if cols[j] == 0 and j not in used:
            out.setdefault(dj, []).append((vj, INF))
    return out


def diagram_rows(pers, top):
    return [sorted(pers.get(d, [])) for d in range(top + 1)]


def sort_filtration(cells):
    """cells: dicts with 'dim', 'value', 'key'; returns the order by (value, dim, key)."""
    return sorted(cells, key=lambda c: (c['value'], c['dim'], c['key']))


# ---------------------------------------------------------------------------
# Cubical complexes on doubled coordinates.
# ---------------------------------------------------------------------------

def doubled_range(shape, construction):
    return [2 * (s - 1) if construction == 'V' else 2 * s for s in shape]


def cell_dim(u):
    return sum(c & 1 for c in u)


def facets(u):
    out = []
    for k, c in enumerate(u):
        if c & 1:
            out.append(u[:k] + (c - 1,) + u[k + 1:])
            out.append(u[:k] + (c + 1,) + u[k + 1:])
    return out


def all_cells(shape, construction):
    ranges = [range(D + 1) for D in doubled_range(shape, construction)]
    return [tuple(u) for u in itertools.product(*ranges)]


def faces_of_top(t):
    options = []
    for c in t:
        options.append([c - 1, c, c + 1] if c & 1 else [c])
    # an odd coordinate c of a top cell: itself or its two end points
    return [tuple(u) for u in itertools.product(*options)]


def grid_values(shape, values):
    """Index a flat C-order array by a coordinate tuple."""
    strides = []
    s = 1
    for n in reversed(shape):
        strides.append(s)
        s *= n
    strides.reverse()
    return lambda idx: values[sum(i * st for i, st in zip(idx, strides))]


def cubical_filtration(shape, construction, values):
    """Cells of the cubical complex of an array: list of dicts in filtration order."""
    at = grid_values(shape, values)
    cells = {}
    if construction == 'V':
        for u in all_cells(shape, 'V'):
            corners = [tuple(((c - 1) // 2, (c + 1) // 2) if c & 1 else (c // 2,) for c in u)]
            verts = list(itertools.product(*[(((c - 1) // 2, (c + 1) // 2) if c & 1 else (c // 2,)) for c in u]))
            cells[u] = max(at(v) for v in verts)
    else:
        tops = [t for t in all_cells(shape, 'T') if cell_dim(t) == len(shape)]
        for t in tops:
            v = at(tuple((c - 1) // 2 for c in t))
            for u in faces_of_top(t):
                if u not in cells or v < cells[u]:
                    cells[u] = v
    items = [{'u': u, 'dim': cell_dim(u), 'value': v, 'key': u} for u, v in cells.items()]
    return sort_filtration(items)


def cubical_pers(shape, construction, values, top):
    order = cubical_filtration(shape, construction, values)
    pos = {c['u']: i for i, c in enumerate(order)}
    cells = [(c['dim'], c['value'], [pos[f] for f in facets(c['u'])]) for c in order]
    return diagram_rows(f2_persistence(cells), top)


def cubical_ops(shape, construction, values):
    """Insert-only zigzag operations of the filtered cubical complex."""
    order = cubical_filtration(shape, construction, values)
    pos = {c['u']: i for i, c in enumerate(order)}
    ops = [{'type': 'insert', 'cell': i, 'dim': c['dim'],
            'boundary': [pos[f] for f in facets(c['u'])], 'value': c['value']}
           for i, c in enumerate(order)]
    return ops


def cripser_rows(cr, shape, construction, values, top):
    import numpy as np
    a = np.array(values, dtype=float).reshape(shape)
    r = cr.compute_ph(a, maxdim=top, filtration=construction)
    rows = [[] for _ in range(top + 1)]
    for row in r:
        d = int(row[0])
        if d > top or not row[2] > row[1]:
            continue
        rows[d].append((float(row[1]), INF if row[2] >= 1.7e308 else float(row[2])))
    return [sorted(x) for x in rows]


def gudhi_rows(gd, shape, construction, values, top):
    import numpy as np
    a = np.array(values, dtype=float).reshape(shape)
    c = gd.CubicalComplex(top_dimensional_cells=a) if construction == 'T' else gd.CubicalComplex(vertices=a)
    c.persistence()
    rows = []
    for d in range(top + 1):
        rows.append(sorted((float(b), INF if math.isinf(x) else float(x))
                           for b, x in c.persistence_intervals_in_dimension(d) if x > b))
    return rows


# ---------------------------------------------------------------------------
# cripser suite
# ---------------------------------------------------------------------------

# Structural classes of the cubical cases: (shape, construction, selectedDimensions, ties).
CUBICAL_CLASSES = [
    ((7,), 'T', (0,), True), ((9,), 'T', (0,), True), ((10,), 'T', (0,), False), ((10,), 'T', (0,), False),
    ((30,), 'T', (0,), False), ((50,), 'T', (0,), False), ((64,), 'T', (0,), False),
    ((1, 1), 'V', (0, 1), False), ((2, 2), 'V', (), False), ((3, 3), 'V', (), False), ((3, 3), 'V', (0, 1), True),
    ((4, 4), 'V', (), False), ((5, 5), 'V', (), False), ((7, 7), 'V', (), False), ((16, 16), 'V', (), False),
    ((32, 32), 'V', (), False), ((40, 40), 'V', (), False), ((20, 30), 'V', (0,), False),
    ((4, 5), 'T', (0, 1), True), ((4, 5), 'V', (0, 1), True), ((6, 5), 'T', (0, 1), True), ((6, 5), 'V', (0, 1), True),
    ((5, 6), 'T', (0, 1), False), ((5, 6), 'V', (0, 1), False), ((7, 6), 'T', (0, 1), True), ((7, 6), 'V', (0, 1), True),
    ((7, 7), 'V', (0, 1), True), ((10, 10), 'T', (0, 1), False), ((10, 10), 'V', (0, 1), False),
    ((12, 13), 'T', (0, 1), False), ((12, 13), 'V', (0, 1), False), ((13, 13), 'T', (0, 1), True), ((13, 13), 'V', (0, 1), True),
    ((9, 9), 'T', (0, 1), True), ((9, 9), 'T', (0, 1), True), ((9, 9), 'V', (0, 1), True), ((9, 9), 'V', (0, 1), True),
]
for shp in [(2, 6), (7, 1), (9, 10), (14, 11), (12, 10)]:
    for cons in 'TV':
        for sel in [(0, 1), (1,)]:
            for ties in (False, True):
                if shp == (14, 11) and ties:
                    continue
                if shp == (12, 10) and not ties:
                    continue
                CUBICAL_CLASSES.append((shp, cons, sel, ties))
for shp in [(4, 4, 3), (4, 5, 4), (4, 5, 6), (5, 6, 7), (6, 1, 7), (6, 5, 7), (7, 6, 5), (7, 8, 9), (9, 9, 9), (10, 10, 10), (16, 16, 8)]:
    for sel in [(0, 1, 2), (2,)]:
        for ties in ((False,) if shp in [(4, 5, 6), (6, 5, 7), (7, 8, 9), (10, 10, 10)] else (False, True)):
            if shp in [(4, 4, 3), (4, 5, 4), (9, 9, 9), (16, 16, 8)] and sel == (2,):
                continue
            if shp in [(7, 8, 9), (10, 10, 10), (16, 16, 8)]:
                # the largest grids stay within the reference's time budget
                shp2 = {(7, 8, 9): (5, 6, 7), (10, 10, 10): (8, 8, 8), (16, 16, 8): (12, 12, 6)}[shp]
            else:
                shp2 = shp
            CUBICAL_CLASSES.append((shp2, 'T', sel, ties))

# Classes of the insert-only cubical zigzag cases: (shape, construction, selectedDimensions, number of distinct values).
ZIGZAG_CLASSES = [
    ((1, 1, 1), 'V', (0, 1, 2), 1), ((1, 1, 1, 1), 'V', (0, 1, 2), 1),
    ((3, 3, 3, 3), 'V', (0, 1, 2, 3), 2), ((3, 3, 3, 3), 'T', (3,), 3), ((3, 3, 3, 3), 'V', (3,), 3),
    ((2, 3, 3, 3), 'T', (0, 1, 2), 3), ((3, 2, 3, 2), 'T', (), 12), ((3, 2, 3, 3), 'V', (0, 1, 2), 20),
    ((4, 4, 3), 'V', (0, 1, 2), 2), ((4, 5, 4), 'V', (0, 1, 2), 6), ((3, 4, 5), 'V', (0, 1, 2), 60),
    ((4, 4, 5), 'V', (0, 1, 2), 3), ((4, 4, 5), 'V', (2,), 3), ((4, 4, 5), 'V', (0, 1, 2), 60), ((4, 4, 5), 'V', (2,), 60),
    ((5, 1, 6), 'V', (0, 1, 2), 3), ((5, 1, 6), 'V', (2,), 20), ((4, 4, 5), 'V', (2,), 60),
    ((4, 5, 4), 'V', (0, 1, 2), 4), ((4, 5, 4), 'V', (2,), 60), ((4, 3, 4), 'V', (0, 1, 2), 48),
    ((3, 3, 3), 'T', (0, 1, 2), 5), ((4, 3, 4), 'T', (0, 1, 2), 7),
]
# the 5x5x5x5 sphere class is the hand-built case "shell_3sphere_3x3x3x3" below.


def cubical_cases(cr, gd):
    cases = []
    for n, (shape, cons, sel, ties) in enumerate(CUBICAL_CLASSES):
        rng = rng_for('cubical', n)
        size = 1
        for s in shape:
            size *= s
        values = values_for(rng, size, ties)
        top = len(shape)
        ours = cubical_pers(shape, cons, values, top)
        tool = cripser_rows(cr, shape, cons, values, top)
        gudhi = gudhi_rows(gd, shape, cons, values, top)
        assert ours == gudhi, f'reference and GUDHI differ on cubical {n} {shape} {cons}'
        inp = {'values': values, 'shape': list(shape), 'construction': cons}
        if sel:
            inp['selectedDimensions'] = list(sel)
        case = {'id': f'cubical-{n:03d}', 'kind': 'cubical', 'input': inp, 'oracle': 'cripser'}
        case['tolerance'] = {'relative': 0, 'absolute': 0, 'reason': 'Exact combinatorial values and endpoints.'}
        pick = lambda rows: [r if (not sel or d in sel) else [] for d, r in enumerate(rows)]
        if tool == ours:
            case['expected'] = jrows(pick(ours))
        else:
            case['expected'] = jrows(pick(ours))
            # this package lists the pairs of a dimension by increasing death (essential classes last)
            case['ourCurrentOutput'] = jrows([sorted(r, key=lambda p: (p[1], p[0])) for r in pick(ours)])
            case['upstreamObserved'] = jrows(pick(tool))
            case['exactReference'] = jrows(pick(ours))
            case['analysis'] = ('CubicalRipser and the independent F2 reduction (confirmed by GUDHI) disagree on this input; '
                                'the package is compared with the reduction.')
        cases.append(case)
    return cases


def named_cubical_cases(cr, gd):
    """Hand-built grids: a ring, a hollow cube, a 3-sphere shell."""
    out = []
    # a ring: 7x7 vertices, low on a circle, high inside and outside (V)
    shape = (7, 7)
    vals = []
    for i in range(7):
        for j in range(7):
            r = math.hypot(i - 3, j - 3)
            vals.append(0.1 if 2 <= r < 3.2 else (0.9 if r < 2 else 0.6))
    out.append(('ring_7x7_v', shape, 'V', vals, (0, 1)))
    # a hollow cube: 5x5x5 vertices, low on the surface of the inner 3x3x3 block, the centre and outside high (T)
    shape = (5, 5, 5)
    vals = []
    for i in range(5):
        for j in range(5):
            for k in range(5):
                inner = all(1 <= c <= 3 for c in (i, j, k))
                centre = (i, j, k) == (2, 2, 2)
                vals.append(0.9 if centre else (0.2 if inner else 0.7))
    out.append(('hollow_cube_5x5x5_t', shape, 'T', vals, (0, 1, 2)))
    cases = []
    for name, shape, cons, vals, sel in out:
        top = len(shape)
        ours = cubical_pers(shape, cons, vals, top)
        tool = cripser_rows(cr, shape, cons, vals, top)
        assert ours == gudhi_rows(gd, shape, cons, vals, top)
        case = {'id': name, 'kind': 'cubical', 'oracle': 'cripser',
                'input': {'values': vals, 'shape': list(shape), 'construction': cons, 'selectedDimensions': list(sel)},
                'tolerance': {'relative': 0, 'absolute': 0, 'reason': 'Exact combinatorial values and endpoints.'},
                'expected': jrows(ours)}
        if tool != ours:
            case.update({'ourCurrentOutput': jrows(ours), 'upstreamObserved': jrows(tool), 'exactReference': jrows(ours),
                         'analysis': 'CubicalRipser and the independent F2 reduction (confirmed by GUDHI) disagree on this input.'})
        cases.append(case)
    return cases


def shell_values():
    rng = rng_for('shell3')
    return [0.9 if idx == (1, 1, 1, 1) else round(0.1 + 0.4 * rng.random(), 6) for idx in itertools.product(range(3), repeat=4)]


def shell_pixels_case(cr):
    """The same values on the 81 top cells (T construction): the 80 shell cells surround the centre cell."""
    shape, vals = (3, 3, 3, 3), shell_values()
    ours = cubical_pers(shape, 'T', vals, 4)
    assert ours == cripser_rows(cr, shape, 'T', vals, 4)
    assert len(ours[3]) == 1 and ours[3][0][1] == 0.9
    return {'id': 'shell_3sphere_pixels_3x3x3x3', 'kind': 'cubical', 'oracle': 'cripser (independent F2 reduction agrees)',
            'input': {'values': vals, 'shape': list(shape), 'construction': 'T', 'selectedDimensions': [0, 1, 2, 3]},
            'tolerance': {'relative': 0, 'absolute': 0, 'reason': 'Exact combinatorial values and endpoints.'},
            'expected': jrows(ours)}


def shell_sphere_case():
    """The boundary 3-sphere of a 3x3x3x3 vertex block: H3 born when the last shell vertex enters, killed with the centre."""
    shape = (3, 3, 3, 3)
    vals = shell_values()
    shell_max = max(v for v in vals if v != 0.9)
    ops = cubical_ops(shape, 'V', vals)
    expected = cubical_pers(shape, 'V', vals, 4)
    assert expected[3] == [(shell_max, 0.9)], expected[3]
    return {'id': 'shell_3sphere_3x3x3x3', 'kind': 'zigzag', 'oracle': 'independent F2 reduction',
            'input': {'ops': ops, 'originalGrid': {'values': vals, 'shape': list(shape), 'construction': 'V'},
                      'selectedDimensions': [0, 1, 2, 3]},
            'tolerance': {'relative': 0, 'absolute': 0, 'reason': 'Exact combinatorial values and endpoints.'},
            'expected': jrows(expected)}


def zigzag_cases(cr):
    cases = []
    for n, (shape, cons, sel, levels) in enumerate(ZIGZAG_CLASSES):
        rng = rng_for('zigzag', n)
        size = 1
        for s in shape:
            size *= s
        pool = [round(k / (levels + 1), 6) for k in range(1, levels + 1)] if levels < 40 else None
        values = [rng.choice(pool) if pool else rng.random() for _ in range(size)]
        top = len(shape)
        expected = cubical_pers(shape, cons, values, top)
        ops = cubical_ops(shape, cons, values)
        if len(shape) <= 3:
            assert expected == cripser_rows(cr, shape, cons, values, top), (n, shape, cons)
        inp = {'ops': ops, 'originalGrid': {'values': values, 'shape': list(shape), 'construction': cons}}
        if sel:
            inp['selectedDimensions'] = list(sel)
        pick = [r if (not sel or d in sel) else [] for d, r in enumerate(expected)]
        cases.append({'id': f'zigzag-{n:03d}', 'kind': 'zigzag', 'oracle': 'independent F2 reduction (cripser agrees up to 3D)',
                      'input': inp, 'tolerance': {'relative': 0, 'absolute': 0, 'reason': 'Exact combinatorial values and endpoints.'},
                      'expected': jrows(pick)})
    cases.append(shell_sphere_case())
    cases.append(shell_pixels_case(cr))
    return cases


# ---- cubical zigzag over frames, reference: Dionysus on the barycentric subdivision ----

def frame_cells(mask_idx_on, shape, construction):
    """The set of doubled-coordinate cells of one frame (set of 'on' coordinates, vertex grid for V, pixel grid for T)."""
    if construction == 'V':
        on = set(mask_idx_on)
        cells = set()
        for u in all_cells(shape, 'V'):
            verts = itertools.product(*[(((c - 1) // 2, (c + 1) // 2) if c & 1 else (c // 2,)) for c in u])
            if all(v in on for v in verts):
                cells.add(u)
        return cells
    cells = set()
    for p in mask_idx_on:
        t = tuple(2 * c + 1 for c in p)
        cells.update(faces_of_top(t))
    return cells


def frames_to_ops(frames, connect):
    ids = {}

    def cid(u):
        return ids.setdefault(u, len(ids))
    ops, samples = [], []
    state = set()

    def insert(group):
        for u in sorted(group, key=lambda u: (cell_dim(u), u)):
            ops.append({'type': 'insert', 'cell': cid(u), 'dim': cell_dim(u), 'boundary': [cid(f) for f in facets(u)]})
            state.add(u)

    def remove(group):
        for u in sorted(group, key=lambda u: (-cell_dim(u), u)):
            ops.append({'type': 'remove', 'cell': cid(u)})
            state.discard(u)
    insert(frames[0])
    samples.append(len(ops) - 1)
    for a, b in zip(frames, frames[1:]):
        if connect == 'intersection':
            remove(state - b)
            samples.append(len(ops) - 1)
            insert(b - state)
        else:
            insert(b - state)
            samples.append(len(ops) - 1)
            remove(state - b)
        samples.append(len(ops) - 1)
    return ops, samples


def chains_ending_at(u, below):
    """All chains of faces ending at u (u included), as tuples of cells, by increasing size."""
    out = []

    def go(chain):
        out.append(tuple(chain))
        for f in below(chain[0]):
            go([f] + chain)
    go([u])
    return out


def all_faces(u, memo={}):
    if u in memo:
        return memo[u]
    res = set()
    for f in facets(u):
        res.add(f)
        res |= all_faces(f)
    memo[u] = res
    return res


def dionysus_bars(d, ops):
    """Barcodes in operation-index space of the cell zigzag, through the barycentric subdivision."""
    cell = {}
    for op in ops:
        cell.setdefault(op['cell'], op)
    # map cell ids back to coordinates: ops carry boundary ids only, so keep the face lattice by ids
    faces = {}
    for op in ops:
        if op['type'] == 'insert':
            faces[op['cell']] = op['boundary']

    def proper_faces(c, seen=None):
        res = set()
        for f in faces[c]:
            res.add(f)
            res |= proper_faces(f)
        return res
    pf = {}
    for c in faces:
        pf[c] = proper_faces(c)

    def chains(c):
        out = []

        def go(chain):
            out.append(tuple(chain))
            for f in pf[chain[0]]:
                go([f] + chain)
        go([c])
        return sorted(set(out), key=lambda ch: (len(ch), ch))
    simplices, times = [], {}
    for i, op in enumerate(ops):
        cs = chains(op['cell'])
        if op['type'] == 'remove':
            cs = cs[::-1]
        m = len(cs)
        for k, ch in enumerate(cs):
            if ch not in times:
                times[ch] = []
                simplices.append(ch)
            times[ch].append(i + (k + 1) / (m + 1))
    # order of the filtration: first insertion time
    simplices.sort(key=lambda ch: times[ch][0])
    f = d.Filtration([d.Simplex(list(ch)) for ch in simplices])
    # Dionysus orders the filtration itself: look the times up by simplex
    by = {tuple(sorted(s)): times[ch] for ch in simplices for s in [ch]}
    tl = [by[tuple(sorted(s))] for s in f]
    _, dgms, _ = d.zigzag_homology_persistence(f, tl, prime=2)
    bars = []
    for dim, dg in enumerate(dgms):
        for p in dg:
            b = int(math.floor(p.birth))
            e = None if math.isinf(p.death) else int(math.floor(p.death))
            if e is not None and e <= b:
                continue
            bars.append((dim, b, e))
    return bars


def cubical_zigzag_cases(d):
    cases = []
    classes = []
    for dimn in (1, 2, 3):
        for cons in 'VT':
            for connect in ('intersection', 'union'):
                for frames in ((1, 2, 3, 4, 5, 6) if dimn < 3 else (2, 3, 4)):
                    for sel in ([(0,), (0, 1)] if dimn < 3 else [(0, 1, 2)]):
                        if dimn == 1 and sel == (0, 1):
                            sel = (0, 1)
                        classes.append((dimn, cons, connect, frames, sel))
    shapes = {1: (7,), 2: (4, 4), 3: (3, 3, 3)}
    n = 0
    for dimn, cons, connect, nframes, sel in classes:
        # two seeds for the two-dimensional classes with at least three frames
        reps = 2 if (dimn == 2 and nframes >= 3) else 1
        for rep in range(reps):
            shape = shapes[dimn]
            rng = rng_for('czig', n)
            positions = list(itertools.product(*[range(s) for s in shape]))
            frames = []
            density = rng.choice([0.35, 0.5, 0.65, 0.8])
            for f in range(nframes):
                on = [p for p in positions if rng.random() < density]
                frames.append(frame_cells(on, shape, cons))
            masks = []
            for f in range(nframes):
                pass
            ops, samples = frames_to_ops(frames, connect)
            if not ops:
                n += 1
                continue
            bars = dionysus_bars(d, ops)
            top = max(sel) + 1
            rows = [[] for _ in range(top)]
            for dim, b, e in bars:
                if dim >= top or dim not in sel:
                    continue
                alive = [s / 2 for s, idx in enumerate(samples) if b <= idx and (e is None or idx < e)]
                if alive:
                    rows[dim].append([alive[0], alive[-1]])
            rows = [sorted(r) for r in rows]
            # the frame masks of the input: on/off per position, in the order of C-order positions
            maskgrid = []
            for fr in frames:
                if cons == 'V':
                    maskgrid.append([all(tuple(2 * c for c in p) in fr for p in [pos]) for pos in positions])
                else:
                    maskgrid.append([tuple(2 * c + 1 for c in pos) in fr for pos in positions])
            cases.append({'id': f'cubical-zigzag-{n:03d}', 'kind': 'cubicalZigzag', 'oracle': 'Dionysus zigzag on the barycentric subdivision',
                          'input': {'ops': ops, 'sampleIndices': samples, 'shape': list(shape), 'masks': maskgrid,
                                    'selectedDimensions': list(sel), 'construction': cons, 'connect': connect},
                          'tolerance': {'relative': 0, 'absolute': 0, 'reason': 'Exact combinatorial values and endpoints.'},
                          'expected': rows})
            n += 1
    return cases


def run_cripser(out):
    import cripser
    import gudhi
    import dionysus
    cases = cubical_cases(cripser, gudhi) + named_cubical_cases(cripser, gudhi) + zigzag_cases(cripser) + cubical_zigzag_cases(dionysus)
    manifest = {
        'suite': 'cripser',
        'tools': {'cripser': version('cripser'), 'gudhi': version('gudhi'), 'dionysus': version('dionysus')},
        'toolLicences': {'cripser': 'GPL-3.0 (run as an external oracle; not linked, vendored or shipped)',
                         'gudhi': 'MIT', 'dionysus': 'BSD-3-Clause'},
    }
    return manifest, cases


# ---------------------------------------------------------------------------
# phat_reference suite: boundary-matrix reduction on a generated torus
# ---------------------------------------------------------------------------

def torus_filtration(n, rng):
    """A triangulated n x n torus (vertices (i,j) mod n); returns simplices (sorted vertex tuples) in a random order
    that puts faces before cofaces."""
    v = lambda i, j: (i % n) * n + (j % n)
    tri = []
    for i in range(n):
        for j in range(n):
            tri.append(tuple(sorted((v(i, j), v(i + 1, j), v(i + 1, j + 1)))))
            tri.append(tuple(sorted((v(i, j), v(i, j + 1), v(i + 1, j + 1)))))
    edges = {tuple(sorted(e)) for t in tri for e in itertools.combinations(t, 2)}
    simp = [(x,) for x in range(n * n)] + sorted(edges) + tri
    # random order by (random key), then fixed up so faces come first: insert a simplex when all its facets are in
    key = {s: rng.random() for s in simp}
    ordered, present, pending = [], set(), sorted(simp, key=lambda s: key[s])
    while pending:
        rest = []
        for s in pending:
            if len(s) == 1 or all(tuple(x for x in s if x != y) in present for y in s):
                ordered.append(s)
                present.add(s)
            else:
                rest.append(s)
        pending = rest
    return ordered


def simplex_cells(ordered):
    pos = {s: i for i, s in enumerate(ordered)}
    return [(len(s) - 1, i, [pos[tuple(x for x in s if x != y)] for y in s] if len(s) > 1 else [])
            for i, s in enumerate(ordered)]


def run_phat_reference(out):
    cases = []

    def add(cid, ordered, note, values=None):
        cells = simplex_cells(ordered)
        if values:
            cells = [(c[0], values[i], c[2]) for i, c in enumerate(cells)]
        top = max(c[0] for c in cells)
        rows = diagram_rows(f2_persistence(cells), top)
        simplices = [[list(s), (values[i] if values else i)] for i, s in enumerate(ordered)]
        cases.append({'id': cid, 'kind': 'persistence', 'oracle': 'independent F2 column reduction',
                      'input': {'simplices': simplices, 'coeff': 2},
                      'tolerance': {'relative': 0, 'absolute': 0, 'reason': 'Integer column indices; exact F2 reduction.'},
                      'normalization': [note],
                      'expected': jrows(rows)})
    add('triangle', [(0,), (1,), (2,), (0, 1), (1, 2), (0, 2), (0, 1, 2)], 'One filled triangle, filtration value = column index.')
    add('square_diagonal', [(0,), (1,), (2,), (3,), (0, 1), (1, 2), (2, 3), (0, 3), (0, 2), (0, 1, 2), (0, 2, 3)],
        'A square with one diagonal; the cycle is born at (0,3) and killed by the second triangle.')
    add('tetrahedron_boundary', [(0,), (1,), (2,), (3,), (0, 1), (0, 2), (1, 2), (0, 3), (1, 3), (2, 3),
                                 (0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)], 'The boundary of a tetrahedron: one H2 class.')
    small = torus_filtration(6, rng_for('torus', 6))
    add('torus6-full', small, 'The whole generated 6x6 torus filtration: H0 = 1, H1 = 2, H2 = 1 essential classes.')
    big = torus_filtration(14, rng_for('torus', 14))
    for k in (8, 16, 32, 64, 128, 256, 512, 1024):
        # a prefix of a valid ordering is a valid filtration
        add(f'torus14-prefix-{k}', big[:k], f'The first {k} columns of a generated 14x14 torus filtration.')
    add('torus14-full', big, 'A generated 14x14 torus filtration (1,176 columns).')
    manifest = {'suite': 'phat_reference', 'tools': {}, 'toolLicences': {},
                'note': 'PHAT is not run; the expected values come from the F2 column reduction of this script, '
                        'the boundary-matrix algorithm PHAT implements.'}
    return manifest, cases


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('suite', choices=['cripser', 'gtda', 'homcloud', 'phat_reference'])
    ap.add_argument('--out', type=Path, default=Path(__file__).resolve().parents[1] / 'test/fixtures/oracle_inputs')
    args = ap.parse_args()
    if args.suite == 'cripser':
        manifest, cases = run_cripser(args.out)
    elif args.suite == 'phat_reference':
        manifest, cases = run_phat_reference(args.out)
    elif args.suite == 'gtda':
        from generate_oracle_inputs_gtda import run_gtda
        manifest, cases = run_gtda(sys.modules[__name__])
    else:
        from generate_oracle_inputs_homcloud import run_homcloud
        manifest, cases = run_homcloud(sys.modules[__name__])
    d = args.out / args.suite
    d.mkdir(parents=True, exist_ok=True)
    manifest.update({
        'generator': 'scripts/generate_oracle_inputs.py', 'seed': SEED,
        'inputsCopiedFromOtherProjects': False,
        'statement': 'Every input is generated by the script from the seed; no test, example or data file of another project is copied. '
                     'Expected values are numbers recorded from the tools named above, or from the independent reference named per case.',
        'cases': [{'id': c['id'], 'kind': c['kind'], 'oracle': c.get('oracle'), 'tolerance': c['tolerance'],
                   'knownDisagreement': 'ourCurrentOutput' in c} for c in cases],
    })
    (d / 'MANIFEST.json').write_text(json.dumps(manifest, indent=1) + '\n')
    (d / 'cases.json').write_text(json.dumps(cases, separators=(',', ':'), allow_nan=False) + '\n')
    print(args.suite, len(cases), 'cases', (d / 'cases.json').stat().st_size, 'bytes')


if __name__ == '__main__':
    main()
