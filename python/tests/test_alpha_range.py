import math
from fractions import Fraction

import pytest
import topolab_tda as t


@pytest.mark.parametrize("k", [-600, -537, -536, 0, 512, 513, 530])
def test_square(k):
    s = math.ldexp(1.0, k)
    points = [[0, 0, 0], [s, 0, 0], [s, s, 0], [0, s, 0]]
    # Side and diagonal contacts at s/2 and s/sqrt(2), squared exactly.
    birth = Fraction(2) ** (2*k - 2)
    death = 2 * birth
    if birth <= Fraction(2) ** -1075 or death >= 2**1024:
        for build in (t.alpha_complex, t.alpha_persistence):
            with pytest.raises(ValueError, match="squared radius .*rescale the points"):
                build(points)
        with pytest.raises(ValueError, match="squared radius .*rescale the points"):
            t.coupled_alpha_complex([[0, 0], [s, 0]], colors=[0, 1])
    else:
        assert t.alpha_persistence(points).pairs[1].tolist() == [[float(birth), float(death)]]
        assert t.coupled_alpha_complex([[0, 0], [s, 0]], colors=[0, 1]).filtrations[-1] == float(birth)


def test_weighted_alpha_zero():
    unit = math.ulp(0.0)
    opts = dict(weights=[unit, unit])
    s = 2.0**-537
    assert t.alpha_complex([[0, 0, 0], [2*s, 0, 0]], **opts).filtrations.tolist() == [-unit, -unit, 0]
    for build in (t.alpha_complex, t.alpha_persistence):
        for other in ([s, s, s], [2*s, s, 0]):
            with pytest.raises(ValueError, match="rounds to zero.*rescale the points"):
                build([[0, 0, 0], other], **opts)


@pytest.mark.parametrize("build,opts", [
    (t.cech_complex, dict(max_radius=math.inf)),
    (t.delaunay_cech_complex, dict(max_radius=math.inf)),
    (t.ellipsoidal_cech_complex, dict(neighbors=2, axes=1)),
])
def test_radius_range(build, opts):
    unit = math.ulp(0.0)
    assert build([[0, 0], [2*unit, 0]], **opts).filtrations[-1] == unit
    with pytest.raises(ValueError, match="rounds to zero.*rescale the points"):
        build([[0, 0], [unit, 0]], **opts)


def test_coupled_mixed_scales():
    def edge(x):
        return t.coupled_alpha_complex([[0, 0], [x, 0], [1, 0]], colors=[0, 0, 1])

    assert edge(0).filtrations[3] == 0
    assert edge(2.0**-536).filtrations[3] == math.ulp(0.0)
    with pytest.raises(ValueError, match="coupled_alpha_complex: .*rounds to zero.*rescale the points"):
        edge(2.0**-600)


@pytest.mark.parametrize("d", [1.0, 1e-140, 1e-159])
def test_coupled_halfway(d):
    s = 2.0**-537
    # Squared half-length (s² + s²) / 4 = 2^-1075, a tie to zero.
    with pytest.raises(ValueError, match="rounds to zero.*rescale the points"):
        t.coupled_alpha_complex([[0, 0], [s, s], [d, 0]], colors=[0, 1, 1])
