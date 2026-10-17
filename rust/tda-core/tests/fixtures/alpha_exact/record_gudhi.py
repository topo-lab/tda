"""Records GUDHI's exact alpha complexes of degenerate and near-degenerate
clouds for tests/alpha_exact_gudhi.rs (rust-port-2026-10, report 34).

Run with Python GUDHI 3.12.0:  python3 record_gudhi.py > gudhi_exact.tsv

GUDHI's `AlphaComplex(points, weights, precision='exact')` builds CGAL's dD
Delaunay (regular) triangulation with exact predicates and CGAL's symbolic
perturbation, and computes the values (squared radii of the power spheres)
exactly before converting them to doubles. The clouds are generated here
with Python's `random` and stored in the fixture as bit patterns, so the
Rust test does not regenerate them.

Per cloud:
  cloud <name> <n>
  p <x> <y> <z> <w>                    n lines, shortest round-trip decimals
  count <c0> <c1> <c2> <c3>            simplices per dimension
  digest <d0> <d1> <d2> <d3>           FNV-1a 64 of the simplices of each
                                       dimension in lexicographic order
                                       (vertex ids as little-endian u32)
  values <d> <v>,<v>,...               the values of dimension d in that order
                                       (no line for an empty dimension)
  pair <d> <birth> <death>             GUDHI's persistence pairs over Z/2 of
                                       positive length (death may be inf)
"""
import math
import random
import struct

import gudhi


def bits(x):
    """The shortest decimal that reads back as the same double (Python's
    repr; Rust's `str::parse::<f64>` rounds correctly, so it gets the same
    bits back)."""
    return repr(float(x))


def lattice_subset(seed, m, n, weights=False, scale=1.0, offset=(0.0, 0.0, 0.0)):
    r = random.Random(seed)
    cells = [(x, y, z) for x in range(m) for y in range(m) for z in range(m)]
    r.shuffle(cells)
    out = []
    for (x, y, z) in cells[:n]:
        w = r.choice([0.0, 0.25, 0.5, 0.75]) if weights else 0.0
        out.append([x * scale + offset[0], y * scale + offset[1], z * scale + offset[2], w])
    return out


def fcc(cells, offset=(0.0, 0.0, 0.0), drop=0, seed=1):
    pts = set()
    for x in range(cells + 1):
        for y in range(cells + 1):
            for z in range(cells + 1):
                pts.add((2 * x, 2 * y, 2 * z))
                for d in ((1, 1, 0), (1, 0, 1), (0, 1, 1)):
                    q = (2 * x + d[0], 2 * y + d[1], 2 * z + d[2])
                    if max(q) <= 2 * cells:
                        pts.add(q)
    pts = sorted(pts)
    r = random.Random(seed)
    r.shuffle(pts)
    pts = pts[: len(pts) - drop]
    return [[p[0] * 0.5 + offset[0], p[1] * 0.5 + offset[1], p[2] * 0.5 + offset[2], 0.0] for p in pts]


def cospherical(radii2, seed):
    """Integer points on spheres about the origin, and the origin, shuffled."""
    out = [[0.0, 0.0, 0.0, 0.0]]
    for r2 in radii2:
        m = math.isqrt(r2)
        for x in range(-m, m + 1):
            for y in range(-m, m + 1):
                z2 = r2 - x * x - y * y
                if z2 < 0:
                    continue
                z = math.isqrt(z2)
                if z * z == z2:
                    out.append([float(x), float(y), float(z), 0.0])
                    if z:
                        out.append([float(x), float(y), float(-z), 0.0])
    random.Random(seed).shuffle(out)
    return out


def sphere(seed, n, radius=1.0):
    """Points of a ball's direction distribution, normalised (rounded, so
    near-cospherical, not cospherical)."""
    r = random.Random(seed)
    out = []
    while len(out) < n:
        v = [2 * r.random() - 1 for _ in range(3)]
        s = math.sqrt(v[0] ** 2 + v[1] ** 2 + v[2] ** 2)
        if 0.1 < s <= 1:
            out.append([radius * v[0] / s, radius * v[1] / s, radius * v[2] / s, 0.0])
    return out


def sheet(seed, n, thickness):
    r = random.Random(seed)
    return [[r.random(), r.random(), thickness * r.random(), 0.0] for _ in range(n)]


def plane_grid(seed, m, count, weights=False):
    """A subset of an integer grid on the plane z = x + 2 y (exactly
    coplanar, cocircular sites), optionally with quarter weights."""
    r = random.Random(seed)
    cells = [(x, y) for x in range(m) for y in range(m)]
    r.shuffle(cells)
    return [[float(x), float(y), float(x + 2 * y), r.choice([0.0, 0.25, 0.5]) if weights else 0.0]
            for (x, y) in cells[:count]]


def plane_decimal(seed, n):
    """Points with decimal coordinates on z = 0.1 x + 0.3 y, rounded: not
    exactly coplanar (rank 3), within about 1e-17 of the plane."""
    r = random.Random(seed)
    out = []
    for _ in range(n):
        x, y = r.randrange(100) / 10, r.randrange(100) / 10
        out.append([x, y, 0.1 * x + 0.3 * y, 0.0])
    return out


def line(seed, n):
    """Integer points on the line t (1, 2, 3), weights in tenths."""
    r = random.Random(seed)
    ks = r.sample(range(40), n)
    return [[float(k), float(2 * k), float(3 * k), r.randrange(30) / 10] for k in ks]


def uniform(seed, n, offset=0.0, wmax=0.0):
    r = random.Random(seed)
    return [[offset + r.random(), offset + r.random(), offset + r.random(), wmax * r.random()] for _ in range(n)]


CLOUDS = [
    ("cube", lattice_subset(0, 2, 8)),
    ("lattice_4_subset_37", lattice_subset(11, 4, 37)),
    ("lattice_5_subset_70", lattice_subset(12, 5, 70)),
    ("lattice_4_weighted_40", lattice_subset(13, 4, 40, weights=True)),
    ("lattice_5_weighted_80", lattice_subset(16, 5, 80, weights=True)),
    ("lattice_5_tenth_60", lattice_subset(14, 5, 60, scale=0.1)),
    ("lattice_4_offset_40", lattice_subset(15, 4, 40, offset=(1000.3, -7.1, 0.7))),
    ("fcc_2", fcc(2)),
    ("fcc_2_drop_5", fcc(2, drop=5, seed=3)),
    ("fcc_2_offset", fcc(2, offset=(0.3, 0.7, 0.1))),
    ("cospherical_25_50", cospherical([25, 50], 51)),
    ("cospherical_9_17_29", cospherical([9, 17, 29], 52)),
    ("sphere_200", sphere(21, 200)),
    ("sphere_200_r3", sphere(22, 200, radius=3.0)),
    ("sheet_200_1e-6", sheet(31, 200, 1e-6)),
    ("sheet_120_1e-9", sheet(32, 120, 1e-9)),
    ("uniform_120_far", uniform(41, 120, offset=1e6)),
    ("uniform_120_weighted", uniform(42, 120, wmax=0.01)),
    ("plane_grid_tilted_30", plane_grid(61, 7, 30)),
    ("plane_grid_tilted_weighted_30", plane_grid(62, 7, 30, weights=True)),
    ("plane_grid_flat_40", [[p[0], p[1], 0.0, 0.0] for p in plane_grid(63, 8, 40)]),
    ("plane_decimal_20", plane_decimal(64, 20)),
    ("sheet_60_1e-13", sheet(65, 60, 1e-13)),
    ("line_weighted_12", line(66, 12)),
    # Three inputs of fixtures/alpha_native/gudhi_alpha.tsv (alpha_native_common
    # `lattice(5, 0)`, `lattice(6, 1)` and the 6 x 6 grid on z = 0), whose
    # recorded orders changed on 2026-10-17 (report 34).
    ("cubic_5", [[float(x), float(y), float(z), 0.0] for x in range(5) for y in range(5) for z in range(5)]),
    ("fcc_6", [[float(x), float(y), float(z), 0.0] for x in range(6) for y in range(6) for z in range(6) if (x + y + z) % 2 == 0]),
    ("coplanar_grid_6x6", [[float(x), float(y), 0.0, 0.0] for x in range(6) for y in range(6)]),
]


def fnv(simplices):
    h = 0xCBF29CE484222325
    for s in simplices:
        for v in s:
            for b in struct.pack("<I", v):
                h ^= b
                h = (h * 0x100000001B3) & 0xFFFFFFFFFFFFFFFF
    return "%016x" % h


def main():
    print("# GUDHI %s, AlphaComplex(precision='exact'); written by record_gudhi.py" % gudhi.__version__)
    for name, pts in CLOUDS:
        xyz = [p[:3] for p in pts]
        w = [p[3] for p in pts]
        if any(w):
            ac = gudhi.AlphaComplex(points=xyz, weights=w, precision="exact")
        else:
            ac = gudhi.AlphaComplex(points=xyz, precision="exact")
        st = ac.create_simplex_tree()
        by_dim = [[], [], [], []]
        for s, f in st.get_simplices():
            by_dim[len(s) - 1].append((tuple(sorted(s)), f))
        for d in by_dim:
            d.sort()
        st.compute_persistence(homology_coeff_field=2, min_persistence=0)
        print("cloud %s %d" % (name, len(pts)))
        for p in pts:
            print("p " + " ".join(bits(x) for x in p))
        print("count " + " ".join(str(len(d)) for d in by_dim))
        print("digest " + " ".join(fnv([s for s, _ in d]) for d in by_dim))
        for k, d in enumerate(by_dim):
            if d:
                print("values %d %s" % (k, ",".join(bits(f) for _, f in d)))
        for dim, (b, e) in sorted(st.persistence(homology_coeff_field=2, min_persistence=0)):
            print("pair %d %s %s" % (dim, bits(b), bits(e)))


main()
