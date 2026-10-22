"""The gtda suite of scripts/generate_oracle_inputs.py: giotto-tda as the oracle.

Run it with an interpreter that has giotto-tda 0.6.x:
  python3 scripts/generate_oracle_inputs.py gtda
giotto-tda is AGPL-3.0; it is run here as an external tool and only the numbers it
returns on the inputs generated below are recorded.
"""
import itertools
import math
import random
from importlib.metadata import version

INF = float('inf')


def run_gtda(g):
    import numpy as np
    from gtda.diagrams import BettiCurve, PairwiseDistance, PersistenceLandscape
    from gtda.homology import CubicalPersistence, VietorisRipsPersistence, WeakAlphaPersistence

    cases = []
    r8 = lambda x: round(x, 8)

    def diag_rows(Xt, dims, drop_nonpositive, d_max):
        rows = [[] for _ in range(d_max + 1)]
        for b, d, dim in Xt:
            dim = int(dim)
            if dim <= d_max and d > b:
                if not drop_nonpositive or d > b:
                    rows[dim].append((float(b), float(d)))
        return [sorted(r) if (dim in dims) else [] for dim, r in enumerate(rows)]

    def tol_rel(x, reason):
        return {'relative': x, 'absolute': 0, 'reason': reason}

    # ---- Vietoris-Rips persistence, from points and from distance matrices ----
    # (points or matrix, size, maxEdgeLength, infinityValues, dropNonpositive)
    rips = [('points', 5, INF, 10.0, False), ('points', 5, INF, 30.0, False), ('points', 5, 0.8, 30.0, False),
            ('points', 5, 0.8, INF, False), ('points', 8, INF, INF, False), ('points', 3, 0.001, INF, False),
            ('points', 6, INF, -1.0, True), ('points', 1, INF, 10.0, False),
            ('matrix', 2, INF, INF, False), ('matrix', 4, INF, 10.0, False), ('matrix', 5, 0.8, 30.0, False),
            ('matrix', 5, INF, INF, False), ('matrix', 3, 0.5, -1.0, True), ('matrix', 6, INF, 10.0, False)]
    for n, (src, size, mel, iv, drop) in enumerate(rips):
        rng = g.rng_for('rips', n)
        if src == 'points':
            pts = [[r8(3 * rng.random()), r8(3 * rng.random())] for _ in range(size)]
            if size >= 6:
                pts = [[r8(1.5 + math.cos(2 * math.pi * k / size) + 0.05 * rng.random()),
                        r8(1.5 + math.sin(2 * math.pi * k / size) + 0.05 * rng.random())] for k in range(size)]
            X = np.array([pts], dtype=float)
            metric = 'euclidean'
            inp_extra = {'points': pts}
        else:
            pts = [[3 * rng.random(), 3 * rng.random()] for _ in range(size)]
            M = [[r8(math.dist(p, q)) for q in pts] for p in pts]
            if size == 2:
                M = [[0.0, INF], [INF, 0.0]]
            X = np.array([M], dtype=float)
            metric = 'precomputed'
            inp_extra = {'matrix': g.jrows(M)}
        vr = VietorisRipsPersistence(metric=metric, max_edge_length=mel, homology_dimensions=(0, 1), coeff=2,
                                     infinity_values=iv, reduced_homology=True, collapse_edges=False, n_jobs=1)
        Xt = vr.fit_transform(X)[0]
        rows = diag_rows(Xt, (0, 1), drop, 1)
        inp = {'selectedDimensions': [0, 1], 'reducedHomology': True, 'infinityValues': g.jnum(iv)}
        if drop:
            inp['dropNonpositive'] = True
        inp.update(inp_extra)
        inp.update({'coeff': 2, 'maxDim': 1, 'maxEdgeLength': g.jnum(mel)})
        cases.append({'id': f'rips-{n:02d}', 'kind': 'ripsPersistence', 'oracle': 'giotto-tda VietorisRipsPersistence',
                      'input': inp, 'tolerance': tol_rel(2.384185791015625e-07, 'giotto-tda computes in binary32; integer combinatorics exact.'),
                      'expected': g.jrows(rows)})

    # ---- cubical persistence on small grids, reference: plain F2 reduction ----
    for n, (shape, ties) in enumerate([((5, 2), False), ((5, 2), True), ((4, 4), False), ((3, 5), True), ((6, 3), False), ((2, 2), False)]):
        rng = g.rng_for('gcub', n)
        size = shape[0] * shape[1]
        vals = [r8(v + 1.0) for v in g.values_for(rng, size, ties)]
        ref = g.cubical_pers(shape, 'T', vals, 2)
        cp = CubicalPersistence(homology_dimensions=(0, 1), coeff=2, reduced_homology=True, infinity_values=INF, n_jobs=1)
        Xt = cp.fit_transform(np.array(vals, dtype=float).reshape(1, *shape))[0]
        tool = diag_rows(Xt, (0, 1), False, 1)
        # reduced homology: one essential H0 class is removed, as in the reader's normalization
        refrows = [list(r) for r in ref[:2]]
        inf0 = [p for p in refrows[0] if p[1] == INF]
        refrows[0] = sorted(p for i, p in enumerate(refrows[0]) if not (p[1] == INF and p is inf0[0]))
        refrows = [sorted(refrows[0]), sorted(refrows[1])]
        case = {'id': f'cubical-{n:02d}', 'kind': 'cubical', 'oracle': 'independent F2 reduction (giotto-tda CubicalPersistence recorded for comparison)',
                'input': {'selectedDimensions': [0, 1], 'reducedHomology': True, 'infinityValues': 'inf', 'values': vals,
                          'shape': list(shape), 'construction': 'T'},
                'tolerance': {'relative': 0, 'absolute': 0, 'reason': 'Exact combinatorial values and endpoints.'},
                'expected': g.jrows(refrows)}
        if tool != refrows:
            case['upstreamObserved'] = g.jrows(tool)
            case['analysis'] = ('giotto-tda 0.6.2 and the independent F2 reduction disagree on this input; the expected value is the reduction '
                                '(a contractible-grid check and the exact reduction are the reference). The tool output is recorded for information.')
        cases.append(case)

    # ---- weak alpha persistence (giotto's name for a Delaunay edge-length filtration) ----
    for n in range(2):
        rng = g.rng_for('weak', n)
        pts = [[r8(3 * rng.random()), r8(3 * rng.random())] for _ in range(5)]
        wa = WeakAlphaPersistence(homology_dimensions=(0, 1), coeff=2, reduced_homology=True, infinity_values=INF, n_jobs=1)
        Xt = wa.fit_transform(np.array([pts], dtype=float))[0]
        tool = diag_rows(Xt, (0, 1), True, 1)
        ref = cech_reference(g, pts)
        cases.append({'id': f'cech-{n:02d}', 'kind': 'cechPersistence', 'oracle': 'independent exact Cech reference (minimal enclosing balls + F2 reduction)',
                      'input': {'selectedDimensions': [0, 1], 'reducedHomology': True, 'dropNonpositive': True, 'infinityValues': 'inf',
                                'points': pts, 'maxSimplexDim': 2, 'maxRadius': 'inf', 'coeff': 2},
                      'tolerance': tol_rel(5.684341886080802e-14, 'Binary64 arithmetic.'),
                      'expected': g.jrows(ref), 'upstreamObserved': g.jrows(tool),
                      'analysis': 'giotto-tda WeakAlphaPersistence filters by Delaunay edge lengths, not enclosing-ball radii, so it is a different filtration; recorded for information, not compared.'})

    # ---- Betti curves and persistence landscapes of a diagram in dimension 0 ----
    shapes = [(5, True, False, False), (6, True, False, False), (5, False, False, False), (4, True, True, False), (2, True, False, False),
              (1, True, False, False), (8, False, False, True), (6, False, True, True), (5, True, False, True), (3, False, False, False),
              (5, True, False, False), (6, True, False, False)]
    for n, (m, births_zero, dup, zero_len) in enumerate(shapes):
        rng = g.rng_for('diagram', n)
        pairs = []
        for _ in range(m):
            b = 0.0 if births_zero else r8(2 * rng.random())
            pairs.append([b, r8(b + 0.05 + 3 * rng.random())])
        if dup:
            pairs.append(list(pairs[0]))
        if zero_len:
            pairs.append([pairs[0][0], pairs[0][0]])
        X = np.array([[[b, d, 0] for b, d in pairs]], dtype=float)
        bc = BettiCurve(n_bins=10).fit(X)
        grid = [float(x) for x in bc.samplings_[0]]
        curve = [int(x) for x in bc.transform(X)[0][0]]
        cases.append({'id': f'betti-{n:02d}', 'kind': 'betti', 'oracle': 'giotto-tda BettiCurve',
                      'input': {'pairs': pairs, 'grid': grid},
                      'tolerance': tol_rel(1e-12, 'Binary64 arithmetic.'), 'expected': curve})
        for layers in (1, 2):
            pl = PersistenceLandscape(n_layers=layers, n_bins=10).fit(X)
            grid = [float(x) for x in pl.samplings_[0]]
            Y = pl.transform(X)[0]
            mx = max(abs(x) for p in pairs for x in p)
            cases.append({'id': f'landscape-{n:02d}-l{layers}', 'kind': 'landscape', 'oracle': 'giotto-tda PersistenceLandscape',
                          'input': {'pairs': pairs, 'grid': grid, 'layers': layers},
                          'tolerance': {'relative': 1e-12, 'absolute': mx * 2.0 ** -49,
                                        'reason': 'Relative binary64 allowance plus 2^-49 times the largest input coordinate for midpoint cancellation at zero.'},
                          'expected': [[float(x) for x in row] for row in Y.reshape(layers, -1)]})

    # ---- bottleneck and Wasserstein distances between two diagrams ----
    sizes = [(0, 0), (0, 3), (3, 0), (1, 1), (2, 2), (3, 3), (6, 6), (2, 5), (5, 2), (4, 6), (6, 3), (1, 6)]
    n = 0
    for (na, nb) in sizes:
        for variant in ('random', 'identical', 'shifted'):
            if variant != 'random' and (na != nb or na == 0):
                continue
            rng = g.rng_for('dist', n)

            def diag(k):
                out = []
                for _ in range(k):
                    b = r8(2 * rng.random())
                    out.append([b, r8(b + 0.05 + 2 * rng.random())])
                return out
            a = diag(na)
            b = [list(p) for p in a] if variant == 'identical' else (
                [[r8(p[0] + 0.1), r8(p[1] + 0.1)] for p in a] if variant == 'shifted' else diag(nb))
            n += 1
            pad = lambda D: [[x, y, 0] for x, y in D] or [[0.0, 0.0, 0]]
            width = max(len(a), len(b), 1)

            def padded(D):
                rows = [[x, y, 0] for x, y in D]
                while len(rows) < width:
                    rows.append([0.0, 0.0, 0])
                return rows
            X = np.array([padded(a), padded(b)], dtype=float)
            delta = 0.01 if n % 4 == 0 else 0.1
            bott = PairwiseDistance(metric='bottleneck', metric_params={'delta': 0.01}, order=None, n_jobs=1).fit_transform(X)[0][1]
            cases.append({'id': f'bottleneck-{n:02d}', 'kind': 'bottleneck', 'oracle': 'giotto-tda PairwiseDistance (bottleneck, delta 0.01)',
                          'input': {'a': a, 'b': b},
                          'tolerance': tol_rel(0.01, 'The tool is approximate within delta; the delta is the relative comparison bound.'),
                          'expected': float(bott)})
            wass = PairwiseDistance(metric='wasserstein', metric_params={'p': 2, 'delta': delta}, order=None, n_jobs=1).fit_transform(X)[0][1]
            cases.append({'id': f'wasserstein-{n:02d}', 'kind': 'wasserstein', 'oracle': f'giotto-tda PairwiseDistance (wasserstein p=2, delta {delta})',
                          'input': {'a': a, 'b': b, 'order': 2, 'internalP': 'inf'},
                          'tolerance': tol_rel(delta, 'The tool is approximate within delta; the delta is the relative comparison bound.'),
                          'expected': float(wass)})

    manifest = {'suite': 'gtda', 'tools': {'giotto-tda': version('giotto-tda')},
                'toolLicences': {'giotto-tda': 'AGPL-3.0 (run as an external oracle; not linked, vendored or shipped)'}}
    return manifest, cases


def cech_reference(g, pts):
    """Exact-in-binary64 Cech persistence of planar points up to dimension 2 simplices: smallest enclosing balls + F2 reduction."""
    def meb2(P):
        if len(P) == 1:
            return 0.0
        if len(P) == 2:
            return math.dist(P[0], P[1]) / 2
        a, b, c = P
        ab, bc, ca = math.dist(a, b), math.dist(b, c), math.dist(c, a)
        sides = sorted([ab, bc, ca])
        if sides[2] ** 2 >= sides[0] ** 2 + sides[1] ** 2:
            return sides[2] / 2
        s = (ab + bc + ca) / 2
        area = math.sqrt(max(s * (s - ab) * (s - bc) * (s - ca), 0.0))
        return ab * bc * ca / (4 * area)
    n = len(pts)
    simp = [s for k in (1, 2, 3) for s in itertools.combinations(range(n), k)]
    val = {s: meb2([pts[i] for i in s]) for s in simp}
    # a coface never below a face: raise to the faces' maximum
    for s in simp:
        if len(s) > 1:
            val[s] = max(val[s], *[val[tuple(x for x in s if x != y)] for y in s])
    order = sorted(simp, key=lambda s: (val[s], len(s), s))
    pos = {s: i for i, s in enumerate(order)}
    cells = [(len(s) - 1, val[s], [pos[tuple(x for x in s if x != y)] for y in s] if len(s) > 1 else []) for s in order]
    pers = g.f2_persistence(cells)
    rows = [sorted(pers.get(d, [])) for d in range(2)]
    # reduced homology: drop one essential H0 class; positive-length pairs only (done by the reduction)
    ess = [p for p in rows[0] if p[1] == INF]
    if ess:
        rows[0] = sorted(p for p in rows[0] if p != ess[0])
    return rows
