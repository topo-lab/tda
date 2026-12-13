import math

import topolab_tda as t


def test_coupled_cutoff_equals_sublevel():
    def build(cap):
        return t.coupled_alpha_complex([[0, 0], [1, 0], [5, 0]], colors=[0, 0, 1], max_squared_radius=cap)

    def rows(c):
        return [(tuple(s.vertices), s.filtration) for s in t.materialize(c)]

    full = rows(build(math.inf))
    assert full[3] == ((0, 1), 0.25)
    for cap, count in [(math.nextafter(0.25, 0), 3), (0.25, 2), (math.nextafter(0.25, 1), 2)]:
        cut = build(cap)
        assert rows(cut) == [s for s in full if s[1] <= cap]
        assert sum(math.isinf(d) for _, d in t.persistence(cut).pairs[0]) == count


def test_rips_separates_tiny_points():
    for gap in (1e-200, 1e-154, 1.0):
        for cap in (0.0, gap, math.inf):
            opts = {} if math.isinf(cap) else {"max_edge_length": cap}
            result = t.rips_persistence([[0], [gap]], **opts)
            assert result.pairs[0].tolist() == [[0, gap if cap else math.inf], [0, math.inf]]


def test_image_peak_for_tiny_sigma():
    bounds = dict(birth_min=-1, birth_max=1, pers_min=0, pers_max=2)
    for x, value in ((0, 1), (0.5, 0)):
        result = t.persistence_image([[x, x + 1]], bounds=bounds, resolution=1, sigma=1e-200)
        assert result.values.tolist() == [[value]]


def test_weighted_vertex_outside_own_cell():
    points = [[0, 0, 0], [1, 0, 0]]
    assert t.alpha_complex(points, weights=[2, 0]).filtrations.tolist() == [-2, 0.25, 0.25]
