#!/usr/bin/env python3
"""Minimal presentation of H1 (or H2) of one function-Rips bifiltration: the Rust core
(native, one thread, and the WebAssembly module in Node) against 2pac on its
native input (distance matrix and function), RIVET's console on points with a
function, and mpfree on the chain complex in scc2020 format.

    python compare.py <points> [repeats] [--degree=2] [--no-mpfree] [--no-rivet]
                      [--no-general] [--no-2pac-homology]

Needs numpy; TWO_PARAMETER_TOOLS names the folder that holds the built tools
(2pac/build/2pac, rivet/build/rivet_console,
mpfree/build-seq/mpfree_sequential) and WORK a scratch folder (default: a
folder `work` beside this file, git-ignored). The other tools are run as
programs; nothing of theirs is linked or copied. See README.md."""
import os, re, struct, subprocess, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
W = os.environ.get("WORK", os.path.join(HERE, "work"))
os.makedirs(W, exist_ok=True)
B = os.environ["TWO_PARAMETER_TOOLS"]
OURS = os.path.join(ROOT, "rust/target/release/examples/two_parameter_bench")
n = sys.argv[1]; reps = int(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2].isdigit() else 3
# --degree=2: the same for H2, against 2pac only (the others would read every tetrahedron).
K = next((int(a.split("=")[1]) for a in sys.argv if a.startswith("--degree=")), 1)
if K != 1:
    sys.argv += ["--no-mpfree", "--no-rivet", "--no-general"]
with_mpfree = "--no-mpfree" not in sys.argv
def run(cmd, env=None):
    t = time.perf_counter()
    r = subprocess.run(cmd, capture_output=True, text=True, env={**os.environ, **(env or {})})
    return time.perf_counter() - t, r.stdout + r.stderr, r.returncode
def sig(v):
    return float(f"{v:.5e}")   # six significant digits, as 2pac prints
# Ours, and the points it used.
best = 1e9
for _ in range(reps):
    _, out, _ = run([OURS, n, str(K)], {"BETTI": f"{W}/ours{n}.betti", "POINTS": f"{W}/p{n}.txt"})
    m = re.search(r"presentation=([0-9.]+)(µs|ms|s)", out)
    best = min(best, float(m.group(1)) * {"µs": 1e-6, "ms": 1e-3, "s": 1}[m.group(2)])
ours_t = best
rows_ = [l.split() for l in open(f"{W}/ours{n}.betti")]
ours_g = sorted((float(a), float(b)) for t, a, b in rows_ if t == "g")
ours_r = sorted((float(a), float(b)) for t, a, b in rows_ if t == "r")
ours_g6 = sorted((sig(a), sig(b)) for a, b in ours_g); ours_r6 = sorted((sig(a), sig(b)) for a, b in ours_r)
data = np.loadtxt(f"{W}/p{n}.txt"); pts, f = data[:, :-1], data[:, -1]
N = len(pts)
d = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=-1); np.fill_diagonal(d, 0.0)
with open(f"{W}/p{n}.bin", "wb") as fh:
    fh.write(struct.pack("<II", 0, N)); fh.write(f.astype("<f8").tobytes())
    fh.write(d[np.triu_indices(N)].astype("<f8").tobytes())
results = [("ours, native: points to minimal presentation, 1 thread", ours_t, "reference")]
# The general route on the explicit complex (what any bifiltration gets).
if "--no-general" not in sys.argv:
    best = 1e9
    for _ in range(reps):
        _, out, _ = run([OURS, n, "1"], {"FULL": "1", "BETTI": f"{W}/general{n}.betti"})
        m = re.search(r"presentation=([0-9.]+)(µs|ms|s)", out)
        best = min(best, float(m.group(1)) * {"µs": 1e-6, "ms": 1e-3, "s": 1}[m.group(2)])
    same = open(f"{W}/general{n}.betti").read() == open(f"{W}/ours{n}.betti").read()
    results.append(("ours, native, general route: explicit complex to minimal presentation, 1 thread", best, "same output (exact)" if same else "OUTPUT DIFFERS"))
# The WebAssembly module on the same points.
_, out, code = run(["node", os.path.join(HERE, "wasm.mjs"), f"{W}/p{n}.txt", str(reps), str(K)])
m = re.search(r"best_ms=([0-9.]+) generators=(\d+) relations=(\d+)", out)
if m:
    same = (int(m.group(2)), int(m.group(3))) == (len(ours_g), len(ours_r))
    results.append(("ours, WebAssembly in Node: points to minimal presentation", float(m.group(1)) / 1e3, "same sizes" if same else "SIZES DIFFER"))
else:
    results.append(("ours, WebAssembly in Node", 1e9, f"failed (exit {code})"))
def twopac(label, flags, pattern, env=None):
    best = 1e9; verdict = "no output"
    for _ in range(reps):
        bet = f"{W}/2pac{n}.betti"
        if os.path.exists(bet): os.remove(bet)
        wall, out, code = run([f"{B}/2pac/build/2pac", "-f", f"{W}/p{n}.bin", "-n", str(K), *flags, "--save-betti", bet], env)
        out = re.sub(r"\x1b\[[0-9;]*m", "", out)
        ms = re.findall(pattern + r"\s+([0-9.]+)ms", out)
        if code != 0 or not ms:
            verdict = f"failed (exit {code})"; continue
        best = min(best, float(ms[-1]) / 1e3)
        blocks = open(bet).read().split("=")
        parts = blocks[K].split("-") if len(blocks) > K else ["", "", ""]
        def grades(text):
            out = []
            for l in text.strip().split("\n"):
                v = l.split()
                if len(v) == 2 and "inf" not in l:
                    out.append((sig(float(v[1])), sig(float(v[0]))))   # printed as (Rips, function)
            return sorted(out)
        g, r = grades(parts[0]), grades(parts[1])
        verdict = "same output (6 digits)" if (g, r) == (ours_g6, ours_r6) else f"OUTPUT DIFFERS ({len(g)} gens, {len(r)} rels)"
    results.append((label, best, verdict))
COHOMOLOGY = r"Compute H\^%d\(N\*\(K\)\)" % (K + 2)
HOMOLOGY = r"Compute H_%d\(K\)" % K
twopac("2pac cohomology route, coned (its threads)", ["-h", "--cone"], COHOMOLOGY)
twopac("2pac cohomology route, coned, OMP_NUM_THREADS=1", ["-h", "--cone"], COHOMOLOGY, {"OMP_NUM_THREADS": "1"})
if "--no-2pac-homology" not in sys.argv:
    twopac("2pac homology route (its threads)", ["-c"], HOMOLOGY)
    twopac("2pac homology route, OMP_NUM_THREADS=1", ["-c"], HOMOLOGY, {"OMP_NUM_THREADS": "1"})
def rivet(threads):
    from fractions import Fraction
    with open(f"{W}/r{n}.txt", "w") as fh:
        fh.write("--datatype points_fn\n--function user\n")
        fh.write(" ".join(repr(float(v)) for v in f) + "\n")
        for row in pts: fh.write(" ".join(repr(float(v)) for v in row) + "\n")
    best = 1e9; verdict = "failed"
    for _ in range(reps):
        wall, out, code = run([f"{B}/rivet/build/rivet_console", f"{W}/r{n}.txt", "--minpres", "-H", "1", "-V", "4", "--num_threads", str(threads)])
        a = re.search(r"computing the unminimized presentation took (\d+) milliseconds", out)
        b = re.search(r"minimizing the presentation took (\d+) milliseconds", out)
        if code != 0 or not a or not b:
            verdict = f"failed (exit {code})"; continue
        best = min(best, (int(a.group(1)) + int(b.group(1))) / 1e3)
        lines = out.split("\n")
        ix, iy = lines.index("x-grades"), lines.index("y-grades")
        xs = [float(Fraction(l.strip())) for l in lines[ix + 1:iy] if l.strip()]
        end = next(i for i in range(iy + 1, len(lines)) if not lines[i].strip())
        ys = [float(Fraction(l.strip())) for l in lines[iy + 1:end] if l.strip()]
        def grades(tag):
            i = lines.index(tag)
            return sorted((xs[int(a)], ys[int(b)]) for a, b in re.findall(r"\((\d+),(\d+)\)", lines[i + 1]))
        # RIVET keeps 7 digits of a distance (truncated), so compare with a tolerance.
        def close(a, b):
            return len(a) == len(b) and all(abs(u - v) <= 2e-6 * max(1.0, abs(v)) for p, q in zip(a, b) for u, v in zip(p, q))
        g, r = grades("Row bigrades:"), grades("Column bigrades:")
        verdict = "same output (7 digits)" if close(g, ours_g) and close(r, ours_r) else f"OUTPUT DIFFERS ({len(g)} gens, {len(r)} rels)"
    results.append((f"RIVET console, {threads} thread(s) (presentation steps only, complex construction excluded)", best, verdict))
if "--no-rivet" not in sys.argv:
    rivet(1)
if with_mpfree:
    scc = f"{W}/c{n}.scc"
    run([OURS, n, "1"], {"SCC": scc})
    for label, flags in [("mpfree sequential (chunk; algorithm timer, no file I/O)", []), ("mpfree sequential --clearing", ["--clearing"])]:
        best = 1e9; verdict = "failed"
        for _ in range(4 * reps):
            _, out, code = run([f"{B}/mpfree/build-seq/mpfree_sequential", "-v", *flags, scc, f"{W}/mp{n}.out"])
            m = re.search(r"Presentation timer:\s+([0-9.e-]+)", out)
            if not m: continue
            best = min(best, float(m.group(1)))
            lines = open(f"{W}/mp{n}.out").read().split("\n"); sizes = [int(x) for x in lines[2].split()]
            cols = sorted(tuple(float(v) for v in l.split(";")[0].split()) for l in lines[3:3 + sizes[0]])
            rws = sorted(tuple(float(v) for v in l.split(";")[0].split()) for l in lines[3 + sizes[0]:3 + sizes[0] + sizes[1]])
            verdict = "same output (exact)" if (rws, cols) == (ours_g, ours_r) else "OUTPUT DIFFERS"
            if best < 1e9 and _ + 1 >= reps: break
        results.append((label, best, verdict))
    os.remove(scc)
for leftover in (f"{W}/p{n}.bin", f"{W}/r{n}.txt"):
    if os.path.exists(leftover): os.remove(leftover)
print(f"n={n} degree={K} triangles={N*(N-1)*(N-2)//6} generators={len(ours_g)} relations={len(ours_r)} load={os.getloadavg()[0]:.0f}")
for label, t, verdict in results:
    ratio = "" if label.startswith("ours, native") or t >= 1e9 else f"  {t / ours_t:8.1f}x ours"
    print(f"  {t*1e3:12.3f} ms{ratio:>16}  {verdict:28}  {label}")
