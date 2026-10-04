"""Agreement of tda-wasm/ladder and commutazzio on identical ladder filtrations.

    <venv>/bin/python benchmarks/ladder_commutazzio/compare.py [--quick]

Starts both workers (cz_worker.py in the commutazzio venv, ours_worker.mjs in
Node) and, for every case in data/index.json, compares
  * the interval approximation δ on every interval of CL(n) and δ̃ on the
    one-row intervals, H_0 and H_1 over GF(2) (commutazzio:
    CLInvariants.cPD_computation, GF(2) only; ours: intervalApproximation);
  * commutazzio's plot tables (`dots`, `lines`) with what our δ, δ̃ predict;
  * the CL(4) decomposition (commutazzio: total_decomposition_computation;
    ours: decomposeCL4) at every prime in --primes, and on the realized bricks
    also at --extra-primes.
commutazzio has no CL(3) courses (NotImplementedError in both computations)
and decomposes only n = 4 (ValueError otherwise): there it is given the input
extended by zero to CL(4), and the CL(4) answer is shifted back.
commutazzio's interval keys are converted after determining, from index
condition (4.2), which of its two (b, d) pairs is the upper row; its I_k
labels are mapped to ours by decomposing the 55 realized interval modules.
Writes results/compare.json and prints a summary.
"""

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "../.."))
DATA = os.path.join(HERE, "data")
NODE = os.environ.get("NODE") or shutil.which("node") or "node"
WORK = os.environ.get("CZ_WORKDIR", os.path.join(HERE, ".work"))


class Worker:
    def __init__(self, argv, cwd):
        self.p = subprocess.Popen(argv, cwd=cwd, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                  stderr=subprocess.DEVNULL, text=True, bufsize=1)

    def ask(self, **req):
        self.p.stdin.write(json.dumps(req) + "\n")
        self.p.stdin.flush()
        line = self.p.stdout.readline()
        if not line:
            raise RuntimeError(f"worker died on {req}")
        return json.loads(line)

    def close(self):
        self.p.stdin.close()
        self.p.wait(timeout=60)


def start_workers():
    os.makedirs(WORK, exist_ok=True)
    cz = Worker([sys.executable, os.path.join(HERE, "cz_worker.py"), DATA], cwd=WORK)
    ours = Worker([NODE, os.path.join(HERE, "ours_worker.mjs"), DATA], cwd=ROOT)
    assert cz.ask(op="ping")["ok"] and ours.ask(op="ping")["ok"]
    return cz, ours


def extend_to_cl4(name):
    """Write `<name>__cl4.json`: the case extended by zero at the start."""
    with open(os.path.join(DATA, f"{name}.json")) as fh:
        c = json.load(fh)
    off = 4 - c["n"]
    ext = dict(c, name=f"{name}__cl4", n=4,
               lower=[e + off if e else 0 for e in c["lower"]],
               upper=[e + off if e else 0 for e in c["upper"]])
    with open(os.path.join(DATA, f"{name}__cl4.json"), "w") as fh:
        json.dump(ext, fh)
    return ext["name"]


def key_order(raw, n):
    """Which raw pair is the upper row: the reading under which every two-row
    key satisfies (4.2), b2 ≤ b1 ≤ d2 ≤ d1."""
    two = [(a, b) for a, b, _ in raw if tuple(a) != (n, -1) and tuple(b) != (n, -1)]
    first_upper = all(a[0] <= b[0] <= a[1] <= b[1] for a, b in two)
    second_upper = all(b[0] <= a[0] <= b[1] <= a[1] for a, b in two)
    if first_upper == second_upper:
        raise RuntimeError(f"cannot tell the row order ({first_upper}, {second_upper})")
    return "first-upper" if first_upper else "second-upper"


def cz_delta(raw, n, order):
    out = {}
    for a, b, v in raw:
        up, low = (a, b) if order == "first-upper" else (b, a)
        conv = lambda p: None if tuple(p) == (n, -1) else (p[0] + 1, p[1] + 1)  # noqa: E731
        out[(conv(up), conv(low))] = v
    return out


def cz_dotdec(dotdec, n, order):
    out = {}
    for k, v in dotdec.items():
        x = [int(t) for t in k.split(",")]
        a, b = (x[0], x[1]), (x[2], x[3])
        up, low = (a, b) if order == "first-upper" else (b, a)
        conv = lambda p: None if tuple(p) == (n, -1) else (p[0] + 1, p[1] + 1)  # noqa: E731
        u, l = conv(up), conv(low)
        if (u is None) == (l is None):
            continue  # both absent (a placeholder key) or two-row
        out[(u, l)] = v
    return out


def ours_map(rows):
    t = lambda p: None if p is None else (p[0], p[1])  # noqa: E731
    return {(t(u), t(l)): v for u, l, v in rows}


def fmt(k):
    u, l = k
    parts = []
    if u:
        parts.append(f"[{u[0]},{u[1]}]_2")
    if l:
        parts.append(f"[{l[0]},{l[1]}]_1")
    return " ⊔ ".join(parts)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--primes", default="2,3,5", help="primes for the CL(4) decomposition")
    ap.add_argument("--extra-primes", default="7,11,32749", help="checked on the realized bricks only")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--out", default=os.path.join(HERE, "results", "compare.json"))
    args = ap.parse_args()
    primes = [int(p) for p in args.primes.split(",") if p]
    extra = [int(p) for p in args.extra_primes.split(",") if p]
    with open(os.path.join(DATA, "index.json")) as fh:
        index = json.load(fh)
    if args.quick:
        keep = {"example"}
        index = [c for c in index if c["family"] in keep or c["name"].endswith("_0") or c["name"] in
                 ("realized_I00", "realized_record_N1", "realized_universal_N1")]
    cz, ours = start_workers()
    t_start = time.time()
    report = {"cases": [], "label_map": {}, "key_order": None}

    # 1. the row order of commutazzio's keys, from a CL(4) case
    probe = cz.ask(op="approx", case="example_4_10_Xa", dim=1)
    order = key_order(probe["delta"], 4)
    report["key_order"] = order
    print(f"commutazzio interval keys: {order} (first pair = {'upper' if order == 'first-upper' else 'lower'} row)", flush=True)

    # 2. commutazzio's interval labels I1…I55 from the realized interval modules
    ours_names = {}
    label_map = {}
    for c in [c for c in index if c["family"] == "realized-interval"]:
        o = ours.ask(op="decomp", case=c["name"], dim=1, prime=2)
        z = cz.ask(op="decomp", case=c["name"], dim=1, prime=2)
        (oname,) = o["cl4"].keys()
        (zname,) = z["mult"].keys()
        label_map[zname] = oname
        ours_names[c["name"]] = oname
    for k in range(1, 22):
        label_map[f"N{k}"] = f"N{k}"
    report["label_map"] = label_map
    assert len(set(label_map.values())) == len(label_map), "label map is not a bijection"
    print(f"label map: {len(label_map)} labels, bijective; e.g. I51 -> {label_map.get('I51')}", flush=True)

    # 3. every case
    for c in index:
        name, n = c["name"], c["n"]
        row = {"case": name, "family": c["family"], "n": n, "simplices": c["simplices"], "approx": {}, "decomp": {}}
        for dim in (0, 1):
            z = cz.ask(op="approx", case=name, dim=dim)
            via = None
            if not z.get("ok") and "CL(3)" in z.get("error", "") and n == 3:
                # commutazzio has no CL(3) courses: compare against its CL(4)
                # diagram of the extension by zero, shifted back one column
                # (intervals meeting the padded column have c = 0 and δ = 0, and
                # δ is unchanged on the others).
                z = cz.ask(op="approx", case=extend_to_cl4(name), dim=dim)
                via = "CL(4) extension by zero"
            o = ours.ask(op="approx", case=name, dim=dim, prime=2)
            if not z.get("ok") or not o.get("ok"):
                row["approx"][dim] = {"error": z.get("error") or o.get("error")}
                continue
            zn = 4 if via else n
            zd, od = cz_delta(z["delta"], zn, order), ours_map(o["delta"])
            zt = cz_dotdec(z["dotdec"], zn, order)
            zdots = [(r["area"], r["x"], r["y"], r["multiplicity"]) for r in z["dots"]]
            zlines = [((r["x0"], r["y0"]), (r["x1"], r["y1"]), r["multiplicity"]) for r in z["lines"]]
            if via:
                shift = lambda p: None if p is None else (p[0] - 1, p[1] - 1)  # noqa: E731
                meets = lambda k: any(p is not None and p[0] == 1 for p in k)  # noqa: E731
                assert all(v == 0 for k, v in zd.items() if meets(k)), "non-zero δ on the padded column"
                zd = {(shift(u), shift(l)): v for (u, l), v in zd.items() if not meets((u, l))}
                zt = {(shift(u), shift(l)): v for (u, l), v in zt.items() if not meets((u, l))}
                zdots = [(a, x - 1, y - 1, m) for a, x, y, m in zdots]
                zlines = [((a[0] - 1, a[1] - 1), (b[0] - 1, b[1] - 1), m) for a, b, m in zlines]
            ot = {k: v for k, v in ours_map(o["deltaTilde"]).items() if (k[0] is None) != (k[1] is None)}
            # commutazzio's plot tables, predicted from our δ and δ̃: an upper
            # interval [b,d]_2 is the dot U(b,d), a lower one [b,d]_1 the dot
            # D(d,b) (1-based, inclusive); a two-row interval with δ ≠ 0 is the
            # segment between its lower and upper dots, with multiplicity δ.
            want_dots = sorted(("U", k[0][0], k[0][1], v) if k[0] else ("D", k[1][1], k[1][0], v) for k, v in ot.items() if v)
            segs = [(((l[1], l[0]), (u[0], u[1])), v) for (u, l), v in od.items() if v and u and l]
            want_lines = sorted((tuple(sorted(e)), v) for e, v in segs if e[0] != e[1])
            zero_length = sorted((tuple(sorted(e)), v) for e, v in segs if e[0] == e[1])
            got_lines = sorted((tuple(sorted((a, b))), m) for a, b, m in zlines)
            diff_delta = sorted((fmt(k), od.get(k, 0), zd.get(k, 0)) for k in set(zd) | set(od) if od.get(k, 0) != zd.get(k, 0))
            diff_tilde = sorted((fmt(k), ot.get(k, 0), zt.get(k, 0)) for k in set(zt) | set(ot) if ot.get(k, 0) != zt.get(k, 0))
            row["approx"][dim] = {
                "via": via,
                "intervals": len(od),
                "cz_intervals": len(zd),
                "agree": not diff_delta and not diff_tilde and set(zd) == set(od),
                "diff_delta": diff_delta[:20],
                "diff_delta_tilde": diff_tilde[:20],
                "negative": sorted((fmt(k), v) for k, v in od.items() if v < 0),
                "nonzero": sum(1 for v in od.values() if v),
                "dots_agree": sorted(zdots) == want_dots,
                "lines_agree": got_lines == want_lines,
                "zero_length_lines_omitted": len(zero_length),
                "two_row_nonzero": len(segs),
                "ms": {"commutazzio": z["ms"], "ours": o["ms"]},
            }
        if n <= 4:
            target = name if n == 4 else extend_to_cl4(name)
            ps = list(primes)
            if c["family"].startswith("realized-") and "brick" in c["family"]:
                ps += [p for p in extra if p not in ps]
            for p in ps:
                o = ours.ask(op="decomp", case=name, dim=1, prime=p)
                z = cz.ask(op="decomp", case=target, dim=1, prime=p)
                if not z.get("ok") or not o.get("ok"):
                    row["decomp"][p] = {"error": z.get("error") or o.get("error")}
                    continue
                zmapped = {label_map.get(k, k): v for k, v in z["mult"].items()}
                row["decomp"][p] = {
                    "agree": zmapped == o["cl4"],
                    "ours": o["mult"],
                    "ours_cl4": o["cl4"],
                    "commutazzio": z["mult"],
                    "commutazzio_as_ours": zmapped,
                    "ms": {"commutazzio": z["ms"], "ours": o["ms"]},
                }
        report["cases"].append(row)
        a1 = row["approx"].get(1, {})
        dec = " ".join(f"p{p}:{'=' if v.get('agree') else ('ERR' if 'error' in v else '≠')}" for p, v in row["decomp"].items())
        print(f"[{time.time() - t_start:7.1f}s] {name:34s} n={n} δ(H1) {'=' if a1.get('agree') else '≠'} δ(H0) {'=' if row['approx'].get(0, {}).get('agree') else '≠'} {dec}", flush=True)
    cz.close()
    ours.close()
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w") as fh:
        json.dump(report, fh, indent=1, default=str)
    # summary
    by = defaultdict(Counter)
    for r in report["cases"]:
        for dim, a in r["approx"].items():
            by[(r["family"], f"cPD H{dim} GF(2)")]["agree" if a.get("agree") else ("error" if "error" in a else "differ")] += 1
            if "error" not in a:
                by[(r["family"], f"plot tables H{dim}")]["agree" if a["dots_agree"] and a["lines_agree"] else "differ"] += 1
        for p, d in r["decomp"].items():
            by[(r["family"], f"CL(4) decomposition GF({p})")]["agree" if d.get("agree") else ("error" if "error" in d else "differ")] += 1
    print("\nfamily / check / agree / differ / error")
    for (fam, chk), cnt in sorted(by.items()):
        print(f"{fam:26s} {chk:32s} {cnt['agree']:4d} {cnt['differ']:4d} {cnt['error']:4d}")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
