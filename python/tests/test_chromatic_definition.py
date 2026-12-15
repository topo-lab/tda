"""Compare the installed builders with the definition on generic integer sites."""

from fractions import Fraction
from itertools import combinations
import math
from random import Random

import pytest
import topolab_tda as tda


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def det(rows):
    if len(rows) == 1:
        return rows[0][0]
    if len(rows) == 2:
        (a, b), (c, d) = rows
        return a*d - b*c
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a*(e*i - f*h) - b*(d*i - f*g) + c*(d*h - e*g)


def centers(points):
    # Fix a simplex and one farthest vertex p. Its same-colour Voronoi
    # constraints and the comparisons with p are bisector half-spaces.
    # On this region the minimum is the projection of p on a face, whose
    # affine hull needs at most d independent bisectors. Enumerate ALL
    # bisectors, including those not used by any cell. Use integer numerators
    # and a common denominator for a centre, so even ties are decided exactly.
    d = len(points[0])
    planes = [(tuple(2*(y-x) for x, y in zip(a, b)), dot(b, b) - dot(a, a))
              for a, b in combinations(points, 2)]
    for p in points:
        yield p, 1
    for k in range(1, d+1):
        for selected in combinations(planes, k):
            a, b = zip(*selected)
            # A full intersection is a single point. Otherwise project
            # p onto Ax=b by solving AAᵀ u = b-Ap and taking p+Aᵀu.
            matrix = list(zip(*a)) if k == d else [[dot(x, y) for y in a] for x in a]
            den = det(matrix)
            if not den:
                continue
            for p in ([None] if k == d else points):
                rhs = b if k == d else [v-dot(row, p) for row, v in selected]
                u = [det([rhs if j == i else row for j, row in enumerate(matrix)])
                     for i in range(k)]
                if k == d:
                    yield u, den
                else:
                    yield [v*den + dot(col, u) for v, col in zip(p, zip(*a))], den


def nerve(points, colors):
    groups = [[i for i, c in enumerate(colors) if c == label] for label in sorted(set(colors))]
    best = {}
    for x, den in centers(points):
        squares = [sum((u-v*den)**2 for u, v in zip(x, p)) for p in points]
        nearest = []
        for group in groups:
            dist = min(squares[i] for i in group)
            nearest.extend(i for i in group if squares[i] == dist)
        nearest.sort()
        # Exactly the nearest sites' closed Voronoi cells contain x.
        for size in range(1, len(nearest)+1):
            for face in combinations(nearest, size):
                num = max(squares[v] for v in face)
                if face not in best or num*best[face].denominator < best[face].numerator*den*den:
                    best[face] = Fraction(num, den*den)
    return best


@pytest.mark.parametrize("d,n,count", [(2, 17, 2), (2, 13, 4), (3, 12, 2), (3, 11, 3)])
def test_exact_voronoi_ball_intersections(d, n, count):
    rng = Random(1741 + n)
    points = [tuple(rng.randrange(-1024, 1025) for _ in range(d)) for _ in range(n)]
    colors = [i % count for i in range(n)]
    expected = nerve(points, colors)
    builders = [tda.chromatic_alpha_complex]
    if count == 2:
        builders.append(tda.coupled_alpha_complex)
    for build in builders:
        k = build(points, colors=colors)
        actual = {tuple(k.vertices[a:b]): r for a, b, r in zip(k.offsets, k.offsets[1:], k.filtrations)}
        assert len(k.filtrations) == len(actual) == len(expected)
        assert actual.keys() == expected.keys()
        for face, value in expected.items():
            assert math.isclose(actual[face], float(value), rel_tol=2**-44), (face, actual[face], value)
