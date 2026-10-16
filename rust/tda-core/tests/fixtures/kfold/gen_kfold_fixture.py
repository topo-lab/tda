#!/usr/bin/env python3
"""Generate rhomboidtiling.txt (beside this file) from the reference oracle.

The oracle is geoo89/rhomboidtiling (MIT, but CGAL-bound, hence GPL at link
time). It is used ONLY as a fixture generator: it is never vendored into this
repository, and the k-fold cover builder (the C++ archive/cpp:test/native/kfold_cover.hpp,
since 2026-10-15 rust/tda-core/src/kfold) was written from the papers, not
from its source. Its OUTPUT is plain data and carries no licence obligation.
rust/tda-core/tests/kfold_rhomboidtiling.rs checks the Rust builder against it.

Until 2026-10-16 this script lived in test/native and wrote
archive/cpp:test/native/kfold_fixture.txt (the same bytes as rhomboidtiling.txt; the C++
k-fold builder and its native tests are on the branch archive/cpp).

Usage:
    python3 rust/tda-core/tests/fixtures/kfold/gen_kfold_fixture.py \
        --oracle /path/to/rhomboidtiling/build/main

The oracle CLI is `main <in.xyz> <out> <dimension> <max_order> fslices`; for
each order k it prints one line per cell of the order-k Delaunay mosaic as
    ([[i, j, ...], [l, m, ...], ...], squared_radius)
where each inner list is one mosaic vertex (a k-subset of the input) and the
value is the cell's squared radius R_k^2.

Build the oracle with `ofile << std::setprecision(17);` in main.cpp — the stock
code prints 6 significant digits, which is not enough to pin a double.

Two kinds of fixture come out of this:

  * FULL cases    the whole (cell, squared radius) stream below a cutoff, plus
                  the per-dimension cell counts over ALL radii. The cutoff is
                  the squared bounding-box diagonal; above it the k-fold cover
                  is a single contractible blob and the reference's own radii
                  are numerically hostile (see the degeneracy policy in
                  rust/tda-core/src/kfold). Comparing per-dimension counts
                  over all radii still pins the combinatorics everywhere.
  * SUMMARY cases per-dimension cell counts only, for clouds whose full stream
                  is too large to keep in the repository (FCC/HCP at n = 512).

Cells are stored as their RHOMBOID (A_in, A_on) rather than as a list of
mosaic vertices: by EO'20 Lemma 2, A_in is the intersection of a cell's
vertices and A_on the union minus A_in, and the map is a bijection. That is
both a third of the bytes and a more direct statement of what the mosaic is.
"""

import argparse
import math
import os
import random
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))

CELL_RE = re.compile(r"^\(\[(.*)\], ([-0-9.eE+]+)\)\s*$")
SUBSET_RE = re.compile(r"\[([\d,\s]*)\]")


def uniform_cloud(n, seed):
    rng = random.Random(seed)
    return [tuple(rng.uniform(-1.0, 1.0) for _ in range(3)) for _ in range(n)]


def barlow_cloud(stacking, nlayers, nx, ny, jitter, seed):
    """Close packing of unit-diameter spheres; FCC = ABC, HCP = AB.

    Recipe from Osang-Edelsbrunner-Saadatfar, Soft Matter 17 (2021) 9107.
    The jitter is mandatory: the exact lattice is massively degenerate
    (cospherical quadruples everywhere), which violates the general-position
    assumption of the mosaic construction on both sides. The k-fold builder
    now refuses the exact lattice outright for k >= 2 (two order-2 sites
    coincide, so a mosaic vertex would silently go missing), so an unjittered
    cloud here would not produce a comparable fixture at all.
    """
    rng = random.Random(seed)
    offsets = {"A": (0.0, 0.0), "B": (0.5, math.sqrt(3) / 6),
               "C": (1.0, math.sqrt(3) / 3)}
    h = math.sqrt(2.0 / 3.0)
    pts = []
    for layer in range(nlayers):
        sx, sy = offsets[stacking[layer % len(stacking)]]
        for i in range(nx):
            for j in range(ny):
                pts.append((i + 0.5 * j + sx,
                            j * math.sqrt(3) / 2 + sy,
                            layer * h))
    return [tuple(c + rng.uniform(-jitter, jitter) for c in p) for p in pts]


def run_oracle(oracle, pts, max_order):
    with tempfile.TemporaryDirectory() as tmp:
        infile = os.path.join(tmp, "in.txt")
        outfile = os.path.join(tmp, "out.txt")
        with open(infile, "w") as f:
            for p in pts:
                f.write(" ".join(repr(c) for c in p) + "\n")
        subprocess.run([oracle, infile, outfile, "3", str(max_order), "fslices"],
                       check=True, capture_output=True)
        slices = {}
        current = None
        with open(outfile) as f:
            for line in f:
                m = re.match(r"^Slice (\d+):", line)
                if m:
                    current = int(m.group(1))
                    slices[current] = []
                    continue
                m = CELL_RE.match(line)
                if not m:
                    if line.strip():
                        raise RuntimeError("unparsed oracle line: %r" % line)
                    continue
                subsets = [tuple(int(x) for x in g.replace(" ", "").split(",") if x)
                           for g in SUBSET_RE.findall(m.group(1))]
                radius = float(m.group(2))
                slices[current].append((tuple(sorted(subsets)), radius))
        return slices


def validate(cells, name, k):
    """Reject the reference's -1 default radius and any non-finite value."""
    for subsets, radius in cells:
        if radius < 0:
            raise RuntimeError(
                "%s k=%d: oracle emitted a negative radius %r (the reference's "
                "compute_all_radii leaves -1 where it assigns nothing)"
                % (name, k, radius))
        if not math.isfinite(radius):
            raise RuntimeError("%s k=%d: non-finite oracle radius %r"
                               % (name, k, radius))
        for s in subsets:
            if len(s) != k:
                raise RuntimeError("%s k=%d: mosaic vertex of size %d"
                                   % (name, k, len(s)))
    return cells


def bbox_diagonal_sq(pts):
    lo = [min(p[d] for p in pts) for d in range(3)]
    hi = [max(p[d] for p in pts) for d in range(3)]
    return sum((hi[d] - lo[d]) ** 2 for d in range(3))


def rhomboid_of(subsets):
    """EO'20 Lemma 2: A_in = intersection of the cell's vertices, A_on = union
    minus A_in. For a single-vertex cell this gives (the vertex, {})."""
    inter = set(subsets[0])
    union = set()
    for s in subsets:
        inter &= set(s)
        union |= set(s)
    return tuple(sorted(inter)), tuple(sorted(union - inter))


def dim_counts(cells):
    counts = [0, 0, 0, 0, 0, 0, 0]
    for subsets, _ in cells:
        # A mosaic cell with v vertices: 1 -> vertex, 2 -> edge, 3 -> triangle,
        # 4 or 6 -> 3-cell (tetrahedron / octahedron).
        v = len(subsets)
        dim = {1: 0, 2: 1, 3: 2, 4: 3, 6: 3}.get(v)
        if dim is None:
            raise RuntimeError("unexpected mosaic cell with %d vertices" % v)
        counts[dim] += 1
    return counts[:4]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--oracle", required=True,
                    help="path to the rhomboidtiling `main` binary")
    ap.add_argument("--out-dir", default=HERE)
    args = ap.parse_args()

    full_cases = []
    summary_cases = []

    def add_full(name, pts, orders):
        slices = run_oracle(args.oracle, pts, max(orders))
        # A sixteenth of the squared bounding-box diagonal, i.e. r <= diam/4.
        # Every feature of Cover_k is born and dies well below that (Cover_k is
        # already a single contractible blob at r = diam), while the cells above
        # it are the near-degenerate junk whose radii carry no usable digits in
        # double. Per-dimension counts over ALL radii are compared separately,
        # so the combinatorics stay pinned everywhere.
        cutoff = bbox_diagonal_sq(pts) / 16.0
        for k in orders:
            cells = validate(slices[k], name, k)
            full_cases.append({
                "name": "%s_k%d" % (name, k),
                "points": pts,
                "k": k,
                "cutoff": cutoff,
                "counts": dim_counts(cells),
                "cells": [(s, r) for (s, r) in cells if r <= cutoff],
                "total": len(cells),
            })
            print("  %s_k%d: %d cells (%d below cutoff %.4g), dims %s"
                  % (name, k, len(cells), full_cases[-1]["cells"].__len__(),
                     cutoff, full_cases[-1]["counts"]), file=sys.stderr)

    def add_summary(name, pts, orders):
        slices = run_oracle(args.oracle, pts, max(orders))
        for k in orders:
            cells = validate(slices[k], name, k)
            summary_cases.append({
                "name": "%s_k%d" % (name, k),
                "points": pts,
                "k": k,
                "counts": dim_counts(cells),
                "total": len(cells),
            })
            print("  SUMMARY %s_k%d: %d cells, dims %s"
                  % (name, k, len(cells), summary_cases[-1]["counts"]),
                  file=sys.stderr)

    # (a) the reference implementation's own hand-checkable example
    add_full("example5", [(0, 0, 0), (0, 4, 4), (4, 4, 0), (4, 0, 4),
                          (-10, 2, 2)], [1, 2])
    # (b) uniform random clouds
    add_full("random20", uniform_cloud(20, 20260831), [1, 2, 3])
    add_full("random50", uniform_cloud(50, 20260832), [1, 2, 3, 4])
    add_summary("random200", uniform_cloud(200, 20260833), [2, 3])
    # (c) jittered close packings, the degeneracy-heavy flagship input
    add_full("fcc48", barlow_cloud("ABC", 4, 4, 3, 2e-3, 20260834), [2, 3, 4])
    add_full("hcp48", barlow_cloud("AB", 4, 4, 3, 2e-3, 20260835), [2, 3, 4])
    add_summary("fcc128", barlow_cloud("ABC", 4, 8, 4, 2e-3, 20260836), [2, 3, 4])
    add_summary("hcp128", barlow_cloud("AB", 4, 8, 4, 2e-3, 20260837), [2, 3, 4])
    # (d) the Soft Matter demo scale: too large for a full stream in-repo
    add_summary("fcc512", barlow_cloud("ABC", 8, 8, 8, 2e-3, 20260838), [4])
    add_summary("hcp512", barlow_cloud("AB", 8, 8, 8, 2e-3, 20260839), [4])

    data_path = os.path.join(args.out_dir, "rhomboidtiling.txt")
    with open(data_path, "w") as f:
        f.write("# GENERATED by gen_kfold_fixture.py from the CGAL-backed\n"
                "# geoo89/rhomboidtiling oracle. Do not edit by hand.\n")
        f.write("CASES %d %d\n" % (len(full_cases), len(summary_cases)))
        for c in full_cases:
            f.write("FULL %s %d %.17g %d %d %d %d %d %d\n"
                    % (c["name"], c["k"], c["cutoff"], len(c["points"]),
                       len(c["cells"]), c["counts"][0], c["counts"][1],
                       c["counts"][2], c["counts"][3]))
            f.write(" ".join("%.17g" % x for p in c["points"] for x in p) + "\n")
            for subsets, radius in c["cells"]:
                a_in, a_on = rhomboid_of(subsets)
                f.write("%d %d %s %.17g\n"
                        % (len(a_in), len(a_on),
                           " ".join(str(i) for i in a_in + a_on), radius))
        for c in summary_cases:
            f.write("SUMMARY %s %d %d %d %d %d %d\n"
                    % (c["name"], c["k"], len(c["points"]), c["counts"][0],
                       c["counts"][1], c["counts"][2], c["counts"][3]))
            f.write(" ".join("%.17g" % x for p in c["points"] for x in p) + "\n")
    print("wrote %s (%.1f MB)"
          % (data_path, os.path.getsize(data_path) / 1e6), file=sys.stderr)


if __name__ == "__main__":
    main()
