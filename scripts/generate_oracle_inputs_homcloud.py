"""The homcloud suite of scripts/generate_oracle_inputs.py.

Run it with an interpreter that has HomCloud 5.4 and GUDHI:
  python3 scripts/generate_oracle_inputs.py homcloud
HomCloud is GPL-3.0-or-later; it is run here as an external tool and only the numbers
it returns on the inputs generated below are recorded. The alpha-complex values come
from GUDHI (MIT), the cubical-derived zigzag cases from the independent reduction of
scripts/generate_oracle_inputs.py, checked against HomCloud's bitmap persistence.
"""
import itertools
import math
from importlib.metadata import version

INF = float('inf')


def run_homcloud(g):
    import numpy as np
    import gudhi
    import homcloud.interface as hc
    import homcloud.interface.distance as hd

    cases = []

    def pd_rows(pl, top):
        rows = []
        for d in range(top + 1):
            pd = pl.dth_diagram(d)
            rows.append(sorted([(float(b), float(x)) for b, x in zip(pd.births, pd.deaths) if x > b]
                               + [(float(b), INF) for b in pd.essential_births]))
        return rows

    # ---- persistence of a simplicial level set ----
    def random_complex(rng, n, p_edge, p_tri, p_tet):
        verts = [(i,) for i in range(n)]
        edges = [e for e in itertools.combinations(range(n), 2) if rng.random() < p_edge]
        es = set(edges)
        tris = [t for t in itertools.combinations(range(n), 3) if all(e in es for e in itertools.combinations(t, 2)) and rng.random() < p_tri]
        ts = set(tris)
        tets = [t for t in itertools.combinations(range(n), 4) if all(f in ts for f in itertools.combinations(t, 3)) and rng.random() < p_tet]
        return verts + edges + tris + tets

    specs = [(1, 0, 0, 0, False), (3, 1.0, 1.0, 0, False), (4, 0.9, 0.5, 0.5, False), (4, 1.0, 1.0, 1.0, False),
             (5, 0.8, 0.7, 0.5, False), (5, 0.9, 0.6, 0.5, True), (6, 0.8, 0.6, 0.4, True), (7, 0.7, 0.6, 0.5, False),
             (6, 1.0, 0.7, 0.5, False), (8, 0.6, 0.6, 0.5, True)]
    for n, (nv, pe, pt, ptt, ties) in enumerate(specs):
        rng = g.rng_for('hcsimp', n)
        simp = random_complex(rng, nv, pe, pt, ptt)
        pool = [round(k / 4, 2) for k in range(1, 5)]
        val = {}
        for s in sorted(simp, key=lambda s: (len(s), s)):
            own = rng.choice(pool) if ties else round(rng.random(), 6)
            faces = [val[f] for k in range(1, len(s)) for f in itertools.combinations(s, k)] if len(s) > 1 else []
            val[s] = max([own] + faces)
        pl = hc.PDList.from_simplicial_levelset({s: val[s] for s in simp})
        top = max(len(s) for s in simp) - 1
        rows = pd_rows(pl, top)
        cases.append({'id': f'persistence-{n:02d}', 'kind': 'persistence', 'oracle': 'HomCloud PDList.from_simplicial_levelset',
                      'input': {'simplices': [[list(s), val[s]] for s in sorted(simp, key=lambda s: (val[s], len(s), s))], 'coeff': 2},
                      'tolerance': {'relative': 0, 'absolute': 0, 'reason': 'Recorded binary64 output; integer combinatorics exact.'},
                      'expected': g.jrows(rows)})

    # ---- bitmap persistence: HomCloud's bitmap filtration is the vertex (V) construction ----
    for n, shape in enumerate([(2, 3), (2, 3), (2, 4), (2, 2), (3, 3), (4, 5), (6, 6), (5, 8)]):
        rng = g.rng_for('hcbitmap', n)
        size = shape[0] * shape[1]
        vals = [round(rng.random(), 6) for _ in range(size)] if n != 3 else [0.0, 1.0, 1.0, 0.0]
        a = np.array(vals).reshape(shape)
        pl = hc.PDList.from_bitmap_levelset(a, mode='sublevel', type='bitmap')
        tool = pd_rows(pl, 2)
        ref = g.cubical_pers(shape, 'V', vals, 2)
        assert tool == [[tuple(p) for p in r] for r in ref], (shape, tool, ref)
        cases.append({'id': f'cubical-{n:02d}', 'kind': 'cubical', 'oracle': 'HomCloud PDList.from_bitmap_levelset',
                      'input': {'values': vals, 'shape': list(shape), 'construction': 'V'},
                      'tolerance': {'relative': 0, 'absolute': 0, 'reason': 'Recorded binary64 output; integer combinatorics exact.'},
                      'expected': g.jrows(tool)})

    # ---- cubical-derived insert-only zigzag, 3-D vertex grids ----
    for n, (shape, levels) in enumerate([((3, 3, 3), 3), ((3, 4, 3), 20), ((2, 3, 4), 2), ((4, 3, 3), 12), ((3, 3, 4), 36)]):
        rng = g.rng_for('hczig', n)
        size = shape[0] * shape[1] * shape[2]
        pool = [round(k / (levels + 1), 6) for k in range(1, levels + 1)]
        vals = [rng.choice(pool) for _ in range(size)]
        a = np.array(vals).reshape(shape)
        tool = pd_rows(hc.PDList.from_bitmap_levelset(a, mode='sublevel', type='bitmap'), 3)
        ref = g.cubical_pers(shape, 'V', vals, 3)
        assert tool == [[tuple(p) for p in r] for r in ref], shape
        cases.append({'id': f'zigzag-{n:02d}', 'kind': 'zigzag', 'oracle': 'HomCloud bitmap persistence (V, 3-D)',
                      'input': {'ops': g.cubical_ops(shape, 'V', vals), 'originalGrid': {'values': vals, 'shape': list(shape), 'construction': 'V'}},
                      'tolerance': {'relative': 0, 'absolute': 0, 'reason': 'Exact combinatorial values and endpoints.'},
                      'expected': g.jrows(tool)})

    # ---- diagram distances ----
    def diag(rng, k):
        out = []
        for _ in range(k):
            b = round(3 * rng.random(), 6)
            out.append([b, round(b + 0.05 + 2 * rng.random(), 6)])
        return out
    dist_specs = [(2, 2, 0.01, 2, 'inf'), (2, 2, 0.0, 2, 'inf'), (3, 5, 0.01, 2, 'inf'), (4, 4, 0.01, 2, 'inf'), (1, 3, 0.01, 2, 'inf'),
                  (5, 5, 0.01, 2, 'inf'), (6, 2, 0.01, 2, 'inf'), (3, 3, 0.0, 2, 2), (4, 6, 0.01, 2, 2)]
    for n, (na, nb, delta, order, ip) in enumerate(dist_specs):
        rng = g.rng_for('hcdist', n)
        a, b = diag(rng, na), diag(rng, nb)
        pa = hc.PD.from_birth_death(1, [p[0] for p in a], [p[1] for p in a])
        pb = hc.PD.from_birth_death(1, [p[0] for p in b], [p[1] for p in b])
        tol = {'relative': delta, 'absolute': 0, 'reason': 'The tool is approximate within delta; the delta is the relative comparison bound.'}
        if delta == 0.0:
            tol = {'relative': 1e-9, 'absolute': 0, 'reason': 'The tool runs with delta 0 (exact up to its own arithmetic).'}
        bd = hd.bottleneck(pa, pb, delta=max(delta, 1e-9))
        cases.append({'id': f'bottleneck-{n:02d}', 'kind': 'bottleneck', 'oracle': 'HomCloud distance.bottleneck (hera)',
                      'input': {'a': a, 'b': b}, 'tolerance': tol, 'expected': float(bd)})
        wd = hd.wasserstein(pa, pb, power=order, internal_p=INF if ip == 'inf' else ip, delta=max(delta, 1e-9))
        cases.append({'id': f'wasserstein-{n:02d}', 'kind': 'wasserstein', 'oracle': 'HomCloud distance.wasserstein (hera)',
                      'input': {'a': a, 'b': b, 'order': order, 'internalP': ip}, 'tolerance': tol, 'expected': float(wd)})

    # ---- alpha complex values (GUDHI AlphaComplex, squared radii) ----
    alpha_specs = [(4, False, 3), (4, False, 3), (4, False, 3), (5, False, 3), (4, True, 3), (5, True, 3), (8, False, 3), (6, True, 3)]
    for n, (m, weighted, dim) in enumerate(alpha_specs):
        rng = g.rng_for('hcalpha', n)
        pts = [[round(2 * rng.random(), 6) for _ in range(3)] for _ in range(m)]
        weights = [round(0.2 * rng.random(), 6) for _ in range(m)] if weighted else None
        ac = gudhi.AlphaComplex(points=np.array(pts), weights=weights) if weighted else gudhi.AlphaComplex(points=np.array(pts))
        st = ac.create_simplex_tree()
        rows = sorted((sorted(s), float(v)) for s, v in st.get_filtration() if len(s) <= dim + 1)
        inp = {'points': pts, 'maxSimplexDim': dim}
        if weighted:
            inp['weights'] = weights
        cases.append({'id': f'alpha-{n:02d}', 'kind': 'alpha', 'oracle': 'GUDHI AlphaComplex (squared values)',
                      'input': inp,
                      'tolerance': {'relative': 5.684341886080802e-14, 'absolute': 0, 'reason': 'Binary64 arithmetic.'},
                      'expected': g.jrows([[s, v] for s, v in rows])})

    # ---- volume-optimal cycles on meshes of our own ----
    cases.extend(volume_cases(g, hc))

    manifest = {'suite': 'homcloud', 'tools': {'homcloud': version('homcloud'), 'gudhi': version('gudhi')},
                'toolLicences': {'homcloud': 'GPL-3.0-or-later (run as an external oracle; not linked, vendored or shipped)', 'gudhi': 'MIT'}}
    return manifest, cases


def mesh_complex(triangles, edge_values, tri_values):
    """Vertices, edges and triangles of a triangle mesh with the given (distinct) values."""
    verts = sorted({v for t in triangles for v in t})
    edges = sorted({tuple(sorted(e)) for t in triangles for e in itertools.combinations(t, 2)})
    val = {}
    for i, v in enumerate(verts):
        val[(v,)] = round(0.001 * i, 6)
    for e in edges:
        val[e] = edge_values[e]
    for t in triangles:
        val[tuple(sorted(t))] = tri_values[tuple(sorted(t))]
    return val


def volume_cases(g, hc):
    cases = []
    meshes = {}
    # two triangulations of a quadrilateral with the diagonal at different times
    meshes['quad_diag13'] = ([(0, 1, 3), (1, 2, 3)], {(0, 1): .1, (1, 2): .2, (2, 3): .3, (0, 3): .4, (1, 3): 1.0}, {(0, 1, 3): 2.0, (1, 2, 3): 3.0})
    meshes['quad_diag02'] = ([(0, 1, 2), (0, 2, 3)], {(0, 1): .1, (1, 2): .2, (2, 3): .3, (0, 3): .4, (0, 2): 1.0}, {(0, 1, 2): 3.0, (0, 2, 3): 2.0})
    # a pentagon fan
    meshes['pentagon_fan'] = ([(0, 1, 2), (0, 2, 3), (0, 3, 4)],
                              {(0, 1): .1, (1, 2): .2, (2, 3): .3, (3, 4): .4, (0, 4): .5, (0, 2): 1.0, (0, 3): 1.5},
                              {(0, 1, 2): 2.0, (0, 2, 3): 3.0, (0, 3, 4): 4.0})
    # a hexagon with a central triangle
    meshes['hexagon_central'] = ([(0, 1, 2), (2, 3, 4), (4, 5, 0), (0, 2, 4)],
                                 {(0, 1): .1, (1, 2): .2, (2, 3): .3, (3, 4): .4, (4, 5): .5, (0, 5): .6, (0, 2): 1.0, (2, 4): 1.1, (0, 4): 1.2},
                                 {(0, 1, 2): 2.0, (2, 3, 4): 2.1, (0, 4, 5): 2.2, (0, 2, 4): 3.0})
    for name, (tris, ev, tv) in meshes.items():
        val = mesh_complex(tris, ev, tv)
        cases.append(volume_case(g, hc, name, val, None))
    # the boundary of a tetrahedron: a query of one pair
    tet = {(0,): 0.0, (1,): 0.001, (2,): 0.002, (3,): 0.003, (0, 1): 1.0, (0, 2): 2.0, (1, 2): 3.0, (0, 3): 4.0, (1, 3): 5.0, (2, 3): 6.0,
           (0, 1, 2): 7.0, (0, 1, 3): 8.0, (0, 2, 3): 9.0, (1, 2, 3): 10.0}
    cases.append(volume_case(g, hc, 'tetrahedron_boundary', tet, [3.0, 8.0]))
    return cases


def volume_case(g, hc, name, val, query):
    simp = sorted(val, key=lambda s: (val[s], len(s), s))
    pl = hc.PDList.from_simplicial_levelset(dict(val), save_boundary_map=True)
    pd = pl.dth_diagram(1)
    order = simp  # HomCloud numbers the cells by (value, dimension); every value above is distinct
    out = []
    for p in pd.pairs():
        if query and not (p.birth == query[0] and p.death == query[1]):
            continue
        ov = p.optimal_volume()
        vol = sorted(list(order[i]) for i in ov.cell_indices)
        assert all(len(v) == 3 for v in vol), (name, vol)
        boundary = sorted(sorted(int(x) for x in e) for e in ov.boundary())
        # the boundary of the volume (mod 2) must be the cycle the tool reports
        count = {}
        for t in vol:
            for e in itertools.combinations(t, 2):
                count[e] = count.get(e, 0) ^ 1
        assert sorted(list(e) for e, c in count.items() if c) == boundary, (name, vol, boundary)
        # one row per pair: [birth, death, cycle vertices, cycle edges, volume triangles]
        out.append([float(p.birth), float(p.death), sorted({v for e in boundary for v in e}), boundary, vol])
    out.sort(key=lambda c: (c[0], c[1]))
    inp = {'simplices': [[list(s), val[s]] for s in simp], 'dim': 1}
    if query:
        inp['pair'] = query
    return {'id': f'volume-optimal-{name}', 'kind': 'volumeOptimal', 'oracle': 'HomCloud Pair.optimal_volume',
            'input': inp, 'tolerance': {'relative': 0, 'absolute': 0, 'reason': 'Exact simplices and filtration values.'}, 'expected': out}
