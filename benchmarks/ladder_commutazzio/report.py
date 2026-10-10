"""Markdown tables for RESULTS.md from results/{compare,timing,processes}.json.

    python3 benchmarks/ladder_commutazzio/report.py
"""

import json
import os
import re
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")


def load(name):
    p = os.path.join(RES, name)
    return json.load(open(p)) if os.path.exists(p) else None


def frac(ok, total):
    return f"{ok}/{total}" if total else "—"


def agreement(cmp):
    fams = defaultdict(list)
    for r in cmp["cases"]:
        fams[r["family"]].append(r)
    primes = sorted({int(p) for r in cmp["cases"] for p in r["decomp"]})
    head = ["family", "cases", "n", "\\|K\\|", "δ, δ̃ H0", "δ, δ̃ H1", "dots + lines"] + [f"dec. GF({p})" for p in primes]
    print("| " + " | ".join(head) + " |")
    print("|" + "---|" * len(head))
    tot = defaultdict(lambda: [0, 0])
    for fam, rows in fams.items():
        ns = sorted({r["n"] for r in rows})
        ks = [r["simplices"] for r in rows]
        cells = [fam, str(len(rows)), ",".join(map(str, ns)), f"{min(ks)}–{max(ks)}" if min(ks) != max(ks) else str(ks[0])]
        for dim in ("0", "1"):
            ok = sum(1 for r in rows if r["approx"].get(dim, {}).get("agree"))
            tot[f"H{dim}"][0] += ok
            tot[f"H{dim}"][1] += len(rows)
            cells.append(frac(ok, len(rows)))
        plot = [a for r in rows for a in r["approx"].values() if "error" not in a]
        ok = sum(1 for a in plot if a["dots_agree"] and a["lines_agree"])
        tot["plot"][0] += ok
        tot["plot"][1] += len(plot)
        cells.append(frac(ok, len(plot)))
        for p in primes:
            ds = [r["decomp"][str(p)] for r in rows if str(p) in r["decomp"]]
            ok = sum(1 for d in ds if d.get("agree"))
            tot[p][0] += ok
            tot[p][1] += len(ds)
            cells.append(frac(ok, len(ds)))
        print("| " + " | ".join(cells) + " |")
    cells = ["**all**", str(len(cmp["cases"])), "", "", frac(*tot["H0"]), frac(*tot["H1"]), frac(*tot["plot"])]
    cells += [frac(*tot[p]) for p in primes]
    print("| " + " | ".join(cells) + " |")


def disagreements(cmp):
    out = []
    for r in cmp["cases"]:
        for dim, a in r["approx"].items():
            if "error" in a:
                out.append(f"- {r['case']} H{dim}: error {a['error'][:200]}")
            elif not a["agree"]:
                out.append(f"- {r['case']} H{dim}: δ {a['diff_delta'][:6]} δ̃ {a['diff_delta_tilde'][:6]}")
            elif not (a["dots_agree"] and a["lines_agree"]):
                out.append(f"- {r['case']} H{dim}: plot tables differ (dots {a['dots_agree']}, lines {a['lines_agree']})")
        for p, d in r["decomp"].items():
            if "error" in d:
                out.append(f"- {r['case']} GF({p}): error {d['error'][:200]}")
            elif not d["agree"]:
                out.append(f"- {r['case']} GF({p}): ours {d['ours_cl4']} commutazzio {d['commutazzio_as_ours']}")
    print("\n".join(out) if out else "(none)")


def negatives(cmp):
    fams = defaultdict(lambda: [0, 0, 0])
    for r in cmp["cases"]:
        for dim, a in r["approx"].items():
            if "error" in a or not a["negative"]:
                continue
            f = fams[(r["family"], dim)]
            f[0] += 1
            f[1] += len(a["negative"])
            f[2] = min(f[2], min(v for _, v in a["negative"]))
    print("| family | degree | cases with δ < 0 | negative entries | most negative |")
    print("|---|---|---|---|---|")
    for (fam, dim), (c, e, m) in sorted(fams.items()):
        print(f"| {fam} | H{dim} | {c} | {e} | {m} |")
    z = sum(a.get("zero_length_lines_omitted", 0) for r in cmp["cases"] for a in r["approx"].values() if "error" not in a)
    zc = sorted({r["case"] for r in cmp["cases"] for a in r["approx"].values() if a.get("zero_length_lines_omitted")})
    print(f"\nzero-length couplings left out of commutazzio's `lines`: {z} entries in {len(zc)} cases ({', '.join(zc[:8])}{'…' if len(zc) > 8 else ''})")
    via = sorted({r["case"] for r in cmp["cases"] for a in r["approx"].values() if a.get("via")})
    print(f"cPD compared through the CL(4) extension by zero (commutazzio has no CL(3) courses): {len(via)} cases")


def label_map(cmp):
    lm = cmp["label_map"]
    items = sorted(((k, v) for k, v in lm.items() if k.startswith("I")), key=lambda kv: int(kv[0][1:]))
    print("| commutazzio | ours | commutazzio | ours | commutazzio | ours | commutazzio | ours | commutazzio | ours |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    rows = (len(items) + 4) // 5
    for i in range(rows):
        cells = []
        for j in range(5):
            k = i + j * rows
            cells += [items[k][0], f"`{items[k][1]}`"] if k < len(items) else ["", ""]
        print("| " + " | ".join(cells) + " |")


def fmt_ms(x):
    if x >= 1000:
        return f"{x / 1000:.2f} s"
    if x >= 10:
        return f"{x:.0f} ms"
    return f"{x:.2f} ms"


def timing(t):
    m = t["meta"]
    print(f"{m['date']}, {m['cpu']} ({m['cores']} cores), {m['machine']}; commutazzio on CPython {m['commutazzio_python']}, ours on Node {m['node']}; "
          f"{t['rows'][0]['rounds']} rounds after {t['rows'][0]['warmup']} warmup, {m['settle_s']} s settle; "
          f"load average at start {', '.join(f'{x:.0f}' for x in m['load_average_start'])}, at end {', '.join(f'{x:.0f}' for x in m['load_average_end'])}.\n")
    print("| computation | case | n | \\|K\\| | field | commutazzio min | median | CPU (median) | ours min | median | CPU (median) | median ratio |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in t["rows"]:
        what = "cPD (δ, δ̃) H1" if r["op"] == "approx" else "CL(4) decomposition H1"
        print(f"| {what} | {r['case']} | {r['n']} | {r['simplices']} | GF({r['prime']}) | {fmt_ms(r['commutazzio_min'])} | {fmt_ms(r['commutazzio_median'])} | "
              f"{fmt_ms(r['commutazzio_cpu_median'])} | {fmt_ms(r['ours_min'])} | {fmt_ms(r['ours_median'])} | {fmt_ms(r['ours_cpu_median'])} | {r['ratio_median']:.0f}× |")
    print("\nOutside the timers (median): commutazzio `CLInvariants(clf)` "
          + ", ".join(f"{r['case']} {fmt_ms(r['commutazzio_setup_median'])}" for r in t["rows"][:3]) + " …; filtration build once per case: "
          + ", ".join(f"{r['case']} commutazzio {fmt_ms(r['commutazzio_build_ms'])} / ours {fmt_ms(r['ours_build_ms'])}" for r in t["rows"] if r["op"] == "approx" and r["simplices"] > 10000))


def processes(p):
    print("| engine | computation | case | field | wall | CPU, worker | CPU, new processes | new processes | most alive at once | most threads in one process | most threads running |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    seen = set()
    for r in p:
        key = (r["engine"], r["op"], r["case"], r["prime"])
        if key in seen:
            continue  # first call only (the second is in processes.json)
        seen.add(key)
        what = "cPD H1" if r["op"] == "approx" else "decomposition H1"
        print(f"| {r['engine']} | {what} | {r['case']} | GF({r['prime']}) | {fmt_ms(r['wall_ms'])} | {fmt_ms(r['cpu_worker_ms'])} | "
              f"{fmt_ms(r['cpu_new_processes_ms'])} | {r['new_processes']} | {r['max_alive']} | {r['max_threads']} | {r['max_running_threads']} |")


def main():
    cmp, t, p = load("compare.json"), load("timing.json"), load("processes.json")
    if cmp:
        print("## agreement\n")
        agreement(cmp)
        print("\n## disagreements\n")
        disagreements(cmp)
        print("\n## negative entries\n")
        negatives(cmp)
        print("\n## labels\n")
        label_map(cmp)
    if t:
        print("\n## timing\n")
        timing(t)
    if p:
        print("\n## processes\n")
        processes(p)


if __name__ == "__main__":
    main()
