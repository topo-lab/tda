#!/usr/bin/env python3
"""Barcodes along lines: our augmented arrangement against RIVET's.

    python rivet_fibered.py [cases] [lines]

Each case is a random function-Rips bifiltration of a finite metric space
with integer distances (1 to DIST, default 9, not required to satisfy the
triangle inequality, as RIVET allows) and integer function values (0 to
FUNC, default 5) on 8 to POINTS points (default 24), so that
every grade is exact in both programs (RIVET keeps 7 digits of a distance).
Degrees 0 and 1 alternate. RIVET builds its augmented arrangement
(`rivet_console input mi -H k`, no coarsening) and answers the line queries
(`rivet_console mi --barcodes lines`); ours is the example `fibered_barcodes`
of the Rust core, which also checks every barcode against the reduction
along the line. A line is given to RIVET by its angle and offset and to us
by the point RIVET measures from (where the line meets the non-negative half
of an axis) and its direction, so the two barcodes are in the same
parameter. RIVET prints 6 significant digits; endpoints are compared within
1e-4 relative.

BINS coarsens both modules first (RIVET's `-x` and `-y`, the example's XBINS
and YBINS: bins over the range of the function values and over
[0, largest distance]; an axis with at most BINS distinct grades is left as it
is, as RIVET does).

TWO_PARAMETER_TOOLS names the folder that holds rivet/build/rivet_console;
WORK a scratch folder (default: `work` beside this file, git-ignored). The
example is built with `cargo build --release -p tda-core --example
fibered_barcodes` from `rust/`.
"""
import math
import os
import random
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
TOOLS = os.environ.get("TWO_PARAMETER_TOOLS")
if not TOOLS:
    sys.exit("set TWO_PARAMETER_TOOLS to the folder with rivet/build/rivet_console")
RIVET = os.path.join(TOOLS, "rivet", "build", "rivet_console")
OURS = os.path.join(ROOT, "rust", "target", "release", "examples", "fibered_barcodes")
WORK = os.environ.get("WORK", os.path.join(HERE, "work"))
os.makedirs(WORK, exist_ok=True)
cases = int(sys.argv[1]) if len(sys.argv) > 1 else 20
per_case = int(sys.argv[2]) if len(sys.argv) > 2 else 200
# Largest distance, largest function value and most points (env DIST, FUNC, POINTS).
DIST = int(os.environ.get("DIST", "9"))
FUNC = int(os.environ.get("FUNC", "5"))
POINTS = int(os.environ.get("POINTS", "24"))
# Coarsening (env BINS, default 0: none): RIVET's -x and -y, and XBINS and YBINS of the example.
BINS = int(os.environ.get("BINS", "0"))


def line_of(angle, offset):
    """RIVET's line (angle in degrees, signed offset) as our point and direction."""
    if angle == 0:
        return (0.0, offset), (1.0, 0.0)
    if angle == 90:
        return (-offset, 0.0), (0.0, 1.0)
    r = math.radians(angle)
    c, s = math.cos(r), math.sin(r)
    point = (0.0, offset / c) if offset >= 0 else (-offset / s, 0.0)
    return point, (c, s)


def parse_rivet(text):
    out = []
    for row in text.splitlines():
        if ":" not in row:
            continue
        bars = []
        for item in row.split(":", 1)[1].split(","):
            item = item.strip()
            if not item:
                continue
            b, d, m = item.split()
            bars += [(float(b), math.inf if d == "inf" else float(d))] * int(m.lstrip("x"))
        out.append(sorted(bars))
    return out


def parse_ours(text):
    out = []
    for row in text.splitlines():
        v = row.split()
        out.append(sorted((float(v[i]), math.inf if v[i + 1] == "inf" else float(v[i + 1])) for i in range(0, len(v), 2)))
    return out


def same(a, b):
    def close(x, y):
        return x == y or abs(x - y) <= 1e-4 * max(1.0, abs(x), abs(y))
    return len(a) == len(b) and all(close(p[0], q[0]) and close(p[1], q[1]) for p, q in zip(a, b))


rng = random.Random(20261128)
total = mismatches = bars_seen = 0
for case in range(cases):
    n = rng.randint(8, POINTS)
    degree = case % 2
    d = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            d[i][j] = d[j][i] = rng.randint(1, DIST)
    f = [rng.randint(0, FUNC) for _ in range(n)]
    lines = []
    for k in range(per_case):
        if k % 20 == 0:
            lines.append((0, rng.randint(1, DIST)))  # horizontal, through grades
        elif k % 20 == 1:
            lines.append((90, -rng.randint(0, FUNC)))  # vertical, through grades
        else:
            lines.append((round(rng.uniform(1, 89), 2), round(rng.uniform(-FUNC - 1, DIST * 0.7), 2)))
    src = os.path.join(WORK, f"fib{case}.txt")
    with open(src, "w") as fh:
        fh.write("--datatype metric_fn\n--function user\n")
        fh.write(" ".join(map(str, f)) + "\n")
        for row in d:
            fh.write(" ".join(map(str, row)) + "\n")
    mi = os.path.join(WORK, f"fib{case}.mi")
    subprocess.run([RIVET, src, mi, "-H", str(degree), "-x", str(BINS), "-y", str(BINS)], check=True, capture_output=True)
    lf = os.path.join(WORK, f"fib{case}.lines")
    with open(lf, "w") as fh:
        for a, t in lines:
            fh.write(f"{a} {t}\n")
    theirs = parse_rivet(subprocess.run([RIVET, mi, "--barcodes", lf], check=True, capture_output=True, text=True).stdout)
    stdin = [f"{n} {degree}", " ".join(map(str, f))] + [" ".join(map(str, row)) for row in d] + [str(len(lines))]
    for a, t in lines:
        (px, py), (dx, dy) = line_of(a, t)
        stdin.append(f"{px!r} {py!r} {dx!r} {dy!r}")
    env = dict(os.environ, XBINS=str(BINS), YBINS=str(BINS))
    run = subprocess.run([OURS], input="\n".join(stdin) + "\n", check=True, capture_output=True, text=True, env=env)
    ours = parse_ours(run.stdout)
    assert len(theirs) == len(ours) == len(lines), (len(theirs), len(ours), len(lines))
    bad = [k for k in range(len(lines)) if not same(theirs[k], ours[k])]
    total += len(lines)
    mismatches += len(bad)
    bars_seen += sum(len(b) for b in ours)
    print(f"case {case}: n {n}, H{degree}, {run.stderr.strip()}; {len(lines) - len(bad)}/{len(lines)} lines agree")
    for k in bad[:3]:
        print(f"  line {lines[k]}: RIVET {theirs[k]}\n  {'':>{len(str(lines[k])) + 7}}ours  {ours[k]}")
print(f"{total - mismatches}/{total} lines agree ({bars_seen} intervals)")
sys.exit(1 if mismatches else 0)
