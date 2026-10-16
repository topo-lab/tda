#!/usr/bin/env python3
"""Generates ellipsoid_fixture.hpp (beside this file), the reference data of the
ellipsoid Rips complex; convert_reference_header.mjs turns it into
reference_oracles.txt, which rust/tda-core/tests/ellipsoid_cpp_properties.rs
reads. Until 2026-10-16 this script lived in test/native and the header was
read by test/native/test_ellipsoid.cpp (both on the branch archive/cpp now).

Fixture policy for this family (a deliberate, stated deviation from the rest of
the fixtures, which pin values bit for bit against an earlier build). There is no CGAL-backed predecessor for the ellipsoid complex, and its
birth radii come out of an iterative solver, so bit-exact pinning across
compilers is not achievable and would not mean anything if it were. Instead the
fixture carries three layers:

  Oracle A  a-zeg/ellipsoids, the paper's own reference implementation. Used
            only as a DATA GENERATOR run out of tree; none of its code is
            vendored, redistributed or transcribed (it carries no licence).
            Its birth radii come from a bisection with a stated tolerance of
            1e-3, so that is the tolerance we pin against.
  Oracle C  t-uda/ellphi (MIT), an independent solver for the same quantity,
            installed from PyPI and likewise only run out of tree. It agrees
            with our formulation to double-precision rounding, so it pins the
            births ~six orders tighter than Oracle A can.
  Oracle B  is NOT recorded here. It is computed inside the C++ test from the
            fixture's own claimed birth radii: for each edge with birth r*,
            assert min_s K(s; r* - delta) < 0 <= min_s K(s; r* + delta) using
            the independent Gilitschenski-Hanebeck pencil evaluation. That test
            needs no recorded numbers at all and is bit-stable across compilers,
            which makes it the primary correctness gate; A and C are agreement
            evidence on top of it.

The ellipsoid geometry itself (the shape matrix Sigma per point) IS pinned
against Oracle A, tightly: fitting is plain arithmetic, and it is where a
convention mismatch (mean-centring, whether k counts the point itself, which
axis gets normalized) would hide. Frames are not pinned because scikit-learn's
sign convention is decided from the left singular vectors and ours from the
eigenvector entries; Sigma is sign-free and determines the ellipsoid.

Reproducing this file
---------------------
    git clone https://github.com/a-zeg/ellipsoids.git
    git -C ellipsoids checkout d19c40cea6856c8434ba9fd98e1da5c1d5c0f217
    python -m venv venv && ./venv/bin/pip install \
        numpy scipy scikit-learn gudhi 'ellphi==0.1.2'
    ELLIPSOIDS_REPO=$PWD/ellipsoids ./venv/bin/python gen_ellipsoid_fixture.py

Point clouds are drawn from an xorshift64 generator written out below and
recorded verbatim in the fixture, so the C++ side reads coordinates rather than
re-deriving them. Clouds are in general position: exact k-nearest-neighbour ties
would make the neighbourhood (and hence the fit) depend on each library's
unspecified tie-break, which is not a property worth pinning.
"""

import os
import sys
from pathlib import Path

import numpy as np

REPO = os.environ.get("ELLIPSOIDS_REPO")
if not REPO or not Path(REPO, "ellipsoids").is_dir():
    sys.exit("set ELLIPSOIDS_REPO to a checkout of github.com/a-zeg/ellipsoids")
sys.path.insert(0, REPO)

from ellipsoids.topological_computations import (  # noqa: E402
    fit_ellipsoids,
    find_intersection_radius,
)
import ellphi  # noqa: E402

HERE = Path(__file__).resolve().parent
MASK = (1 << 64) - 1


def xorshift(seed):
    """Mirrors the Rng of the C++ test_ellipsoid.cpp (archive/cpp), ported in
    rust/tda-core/tests/ellipsoid_cpp_properties.rs."""
    s = seed

    def nxt():
        nonlocal s
        s ^= (s << 13) & MASK
        s ^= s >> 7
        s ^= (s << 17) & MASK
        signed = s - (1 << 64) if s >> 63 else s
        return signed / 9223372036854775807

    return nxt


def cloud(n, dim, seed, scale=1.0):
    rng = xorshift(seed)
    return np.array([[rng() * scale for _ in range(dim)] for _ in range(n)])


def circle(n, seed, radius=1.0, noise=0.05):
    rng = xorshift(seed)
    out = []
    for i in range(n):
        t = 2 * np.pi * i / n
        out.append([radius * np.cos(t) + noise * rng(),
                    radius * np.sin(t) + noise * rng()])
    return np.array(out)


def torus(n, seed, R=2.0, r=0.6):
    rng = xorshift(seed)
    out = []
    for _ in range(n):
        u = np.pi * (rng() + 1.0)   # rng() in (-1, 1) -> u in (0, 2pi)
        v = np.pi * (rng() + 1.0)
        out.append([(R + r * np.cos(v)) * np.cos(u),
                    (R + r * np.cos(v)) * np.sin(u),
                    r * np.sin(v)])
    return np.array(out)


def sigma_of(e):
    return e.axes.T @ np.diag(e.axes_lengths ** 2) @ e.axes


def ellphi_coef(e):
    """Pack {x : (x-c)^T M (x-c) <= t^2} as ellphi's conic coefficients:
    upper triangle of M, then -M c, then c^T M c, for x^T A x + 2 b^T x + c."""
    M = np.linalg.inv(sigma_of(e))
    c = e.center
    n = len(c)
    upper = [M[i, j] for i in range(n) for j in range(i, n)]
    return np.array(upper + list(-M @ c) + [c @ M @ c])


CASES = [
    # name, points, dim, k, axes mode ("ratio" q, or "pca")
    ("circle_2d_q2", circle(28, 0x51ED1), 2, 8, 2.0),
    ("circle_2d_q3", circle(24, 0x51ED2), 2, 10, 3.0),
    ("uniform_2d_q2", cloud(26, 2, 0xA11CE, 2.0), 2, 6, 2.0),
    ("uniform_2d_pca", cloud(22, 2, 0xB0B, 2.0), 2, 7, None),
    ("uniform_3d_q2", cloud(24, 3, 0xC0FFEE, 2.0), 3, 8, 2.0),
    ("torus_3d_q2", torus(26, 0xD15C0), 3, 10, 2.0),
    ("torus_3d_pca", torus(22, 0xE11E), 3, 9, None),
    ("uniform_3d_q5", cloud(20, 3, 0xF00D, 2.0), 3, 7, 5.0),
]


def emit():
    out = [
        "// GENERATED by gen_ellipsoid_fixture.py — do not edit by hand.",
        "//",
        "// Oracle A: github.com/a-zeg/ellipsoids @ d19c40ce (the paper's own",
        "//   reference implementation; no licence, so it is only ever RUN to",
        "//   record numbers — nothing is vendored or transcribed).",
        "// Oracle C: t-uda/ellphi 0.1.2 (MIT), an independent solver for the",
        "//   same birth radius, likewise only run out of tree.",
        "//",
        "// `sigma` is the shape matrix Sigma = F^T diag(L^2) F, row-major, from",
        "// Oracle A. Frames are not recorded: scikit-learn fixes eigenvector",
        "// signs from the left singular vectors and we fix them from the",
        "// eigenvector entries, and Sigma is sign-free.",
        "//",
        "// `filtration_a` / `filtration_c` are 2 * r_star (the Rips-comparable",
        "// scale). Oracle A carries its own 1e-3 bisection tolerance; Oracle C",
        "// is accurate to double-precision rounding.",
        "#pragma once",
        "#include <string>",
        "#include <vector>",
        "",
        "struct EllipsoidFixtureEdge {",
        "  int u;",
        "  int v;",
        "  double filtration_a;",
        "  double filtration_c;",
        "};",
        "",
        "struct EllipsoidFixtureCase {",
        "  std::string name;",
        "  std::vector<double> points;",
        "  int dim;",
        "  int neighborhood_size;",
        "  bool pca_axes;",
        "  double axes_ratio;",
        "  std::vector<double> semi_axes;  // n * dim, descending, [.][0] == 1",
        "  std::vector<double> sigma;      // n * dim * dim, row-major",
        "  std::vector<EllipsoidFixtureEdge> edges;",
        "};",
        "",
        "inline std::vector<EllipsoidFixtureCase> ellipsoid_fixture_cases() {",
        "  std::vector<EllipsoidFixtureCase> cases;",
    ]

    total_edges = 0
    for name, pts, dim, k, ratio in CASES:
        assert pts.shape[1] == dim
        n = len(pts)
        axes_ratios = None
        if ratio is not None:
            # Tangent dimension m = dim - 1: the leading m axes are long.
            axes_ratios = np.array([ratio] * (dim - 1) + [1.0])
        ells = fit_ellipsoids(pts, k, axes_ratios)

        semi = np.concatenate([e.axes_lengths for e in ells])
        sig = np.concatenate([sigma_of(e).reshape(-1) for e in ells])

        coefs = [ellphi_coef(e) for e in ells]
        edges = []
        for i in range(n):
            for j in range(i + 1, n):
                ra = find_intersection_radius(ells[i], ells[j])
                rc = ellphi.tangency(coefs[i], coefs[j]).t
                edges.append((i, j, 2.0 * ra, 2.0 * rc))
        total_edges += len(edges)

        def flat(a):
            return ",".join(f"{x:.17g}" for x in np.asarray(a).reshape(-1))

        out += [
            "  {",
            "    EllipsoidFixtureCase c;",
            f'    c.name = "{name}";',
            f"    c.points = {{{flat(pts)}}};",
            f"    c.dim = {dim};",
            f"    c.neighborhood_size = {k};",
            f"    c.pca_axes = {'true' if ratio is None else 'false'};",
            f"    c.axes_ratio = {0.0 if ratio is None else ratio!r};",
            f"    c.semi_axes = {{{flat(semi)}}};",
            f"    c.sigma = {{{flat(sig)}}};",
            "    c.edges = {"
            + ",".join(f"{{{i},{j},{a:.17g},{cc:.17g}}}" for i, j, a, cc in edges)
            + "};",
            "    cases.push_back(std::move(c));",
            "  }",
        ]
        worst = max(abs(a - cc) for _, _, a, cc in edges)
        print(f"{name:16s} n={n:3d} dim={dim} k={k:2d} "
              f"axes={'pca' if ratio is None else f'q={ratio}':7s} "
              f"edges={len(edges):5d} max|A-C|={worst:.3e}")

    out += ["  return cases;", "}", ""]
    (HERE / "ellipsoid_fixture.hpp").write_text("\n".join(out))
    print(f"wrote ellipsoid_fixture.hpp: {len(CASES)} cases, {total_edges} edges")


if __name__ == "__main__":
    emit()
