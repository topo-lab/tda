#!/usr/bin/env python3
"""Before/after table for the flat API from two run_bench.py result files.

    python compare.py <before>.json <after>.json [--json out.json]

For every group and every pair (ours, Python) prints our min and median in
both runs, the Python median of each run, and the median ratio (Python /
ours, > 1 = ours faster) of each run, with the agreement status. Ratios are
taken within one run (rounds alternate between the two sides), so they are
the load-robust numbers; before/after times come from two runs. With
--json, writes the same numbers (and each run's meta) as compact JSON.
"""
import argparse
import json

ap = argparse.ArgumentParser()
ap.add_argument("before")
ap.add_argument("after")
ap.add_argument("--json")
args = ap.parse_args()
before = json.load(open(args.before))
after = json.load(open(args.after))


def index(run):
    out = {}
    for g in run["groups"]:
        for p in g.get("pairs", []):
            ours = g["impls"].get("ours:" + p["ours"], {})
            py = g["impls"].get("py:" + p["py"], {})
            os_, ps = ours.get("stats") or {}, py.get("stats") or {}
            out[(g["id"], p["ours"], p["py"])] = {
                "group": g["id"], "label": g["label"], "ours": p["ours"], "py": p["py"],
                "ours_min": os_.get("min"), "ours_median": os_.get("median"),
                "py_min": ps.get("min"), "py_median": ps.get("median"),
                "ratio_median": p.get("ratio_median"), "ratio_min": p.get("ratio_min"),
                "agree": p.get("agree"), "detail": p.get("detail"), "note": p.get("note"),
                "error": ours.get("error"),
            }
    return out


b, a = index(before), index(after)


def fmt(x, digits=2):
    if x is None:
        return "-"
    if x >= 1000:
        return f"{x:,.0f}"
    if x >= 100:
        return f"{x:.1f}"
    return f"{x:.{digits}f}"


def mm(r):
    return "-" if r is None or r["ours_min"] is None else f"{fmt(r['ours_min'])} / {fmt(r['ours_median'])}"


def pm(r):
    return "-" if r is None else fmt(r["py_median"])


def rt(r):
    return "-" if r is None or r["ratio_median"] is None else f"{r['ratio_median']:.2f}"


def ag(r):
    return "-" if r is None else ("ok" if r["agree"] else "DIS")


keys = sorted(set(a) | set(b))
print("| group | ours | Python | before min / median | after min / median | Python median (before / after) | ratio before -> after | agree |")
print("|---|---|---|---:|---:|---:|---:|---|")
for k in keys:
    gb, ga = b.get(k), a.get(k)
    g, ours, py = k
    print(f"| {g} | `{ours}` | {py} | {mm(gb)} | {mm(ga)} | {pm(gb)} / {pm(ga)} | {rt(gb)} -> {rt(ga)} | {ag(gb)} / {ag(ga)} |")

if args.json:
    def meta(run):
        m = run["meta"]
        out = {k: m.get(k) for k in ("label", "started", "finished", "system", "protocol", "dist_files",
                                      "load_start", "load_end") if k in m}
        out["node"] = (m.get("node_worker") or {}).get("node")
        out["python"] = (m.get("python_worker") or {}).get("versions")
        return out
    def slim(rows):
        out = []
        for r in rows:
            x = {k: r[k] for k in ("group", "ours", "py", "ours_min", "ours_median", "py_min", "py_median",
                                   "ratio_median", "ratio_min", "agree")}
            for k in ("ours_min", "ours_median", "py_min", "py_median", "ratio_median", "ratio_min"):
                if x[k] is not None:
                    x[k] = float(f"{x[k]:.4g}")
            if not r["agree"]:
                x["detail"] = r["detail"]
            out.append(x)
        return out

    groups = {r["group"]: r["label"] for r in list(b.values()) + list(a.values())}
    with open(args.json, "w") as f:
        f.write("{\n")
        f.write(f' "groups": {json.dumps(groups, indent=None)},\n')
        for side, run, idx in (("before", before, b), ("after", after, a)):
            f.write(f' "{side}": {{\n  "meta": {json.dumps(meta(run))},\n  "rows": [\n')
            rows = slim(sorted(idx.values(), key=lambda r: (r["group"], r["ours"], r["py"])))
            f.write(",\n".join("   " + json.dumps(r) for r in rows))
            f.write("\n  ]\n }" + (",\n" if side == "before" else "\n"))
        f.write("}\n")
