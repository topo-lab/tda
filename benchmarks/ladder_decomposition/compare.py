"""Agreement of the CL(4) decompositions of @topolab/tda-wasm/ladder and
commutazzio on identical ladder filtrations.

    <venv>/bin/python benchmarks/ladder_decomposition/compare.py [--quick]

Starts both workers (cz_worker.py in the commutazzio venv, ours_worker.mjs in
Node) and, for every case in data/index.json (all have n <= 4), compares the
decomposition of H_1 (commutazzio: CLInvariants.total_decomposition_computation;
ours: decomposeCL4) at every prime in --primes, and on the realized bricks
also at --extra-primes.

commutazzio decomposes n = 4 only: each case with n < 4 is first given to it
as is (the error it returns is recorded), then extended by zero to CL(4).
commutazzio's labels I1...I55 are mapped to ours by decomposing the 55 realized
interval modules over GF(2) (so on that family at GF(2) agreement holds by
construction; GF(3) and GF(5) check it); N1...N21 are mapped to N1...N21.

FZZ is not installed and never runs: every commutazzio response must carry
`fzz_modules: []` (cz_worker.py checks sys.modules after each request), and
the run stops otherwise. Writes results/compare.json and prints a summary.
"""

import argparse
import getpass
import importlib.metadata
import importlib.util
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import time
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "../.."))
DATA = os.path.join(HERE, "data")
NODE = os.environ.get("NODE") or shutil.which("node") or "node"
WORK = os.environ.get("CZ_WORKDIR", os.path.join(HERE, ".work"))
PACKAGES = ("commutazzio", "cpes", "numpy", "pandas", "gudhi", "dionysus", "giotto-tda", "numba", "networkx",
            "chromatic_tda", "joblib")


class Worker:
    def __init__(self, argv, cwd):
        self.p = subprocess.Popen(argv, cwd=cwd, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                  stderr=subprocess.DEVNULL, text=True, bufsize=1)

    def ask(self, **req):
        self.p.stdin.write(json.dumps(req) + "\n")
        self.p.stdin.flush()
        line = self.p.stdout.readline()
        if not line:
            raise RuntimeError(f"worker died on {req} (exit status {self.p.wait()})")
        return json.loads(line)

    def close(self):
        self.p.stdin.close()
        self.p.wait(timeout=60)


class FzzGuard(Worker):
    """The commutazzio worker. Every response must report that neither fzzpy
    nor fzz is in its sys.modules; otherwise the run stops."""

    def __init__(self, argv, cwd):
        super().__init__(argv, cwd)
        self.checked = 0

    def ask(self, **req):
        r = super().ask(**req)
        if r.get("fzz_modules") != []:
            raise RuntimeError(f"FZZ guard: commutazzio worker reported {r.get('fzz_modules')!r} on {req}")
        self.checked += 1
        return r


def cz_worker(cwd):
    return FzzGuard([sys.executable, os.path.join(HERE, "cz_worker.py"), DATA], cwd=cwd)


def ours_worker():
    return Worker([NODE, os.path.join(HERE, "ours_worker.mjs"), DATA], cwd=ROOT)


def start_workers():
    os.makedirs(WORK, exist_ok=True)
    cz, ours = cz_worker(WORK), ours_worker()
    ping = cz.ask(op="ping")
    assert ping["ok"] and ours.ask(op="ping")["ok"]
    if ping["fzz_findable"]:
        raise RuntimeError(f"FZZ guard: importable in the commutazzio venv: {ping['fzz_findable']}")
    return cz, ours


def fzz_guard_record(cz):
    """What the results file records about FZZ (all checked above)."""
    found = [m for m in ("fzzpy", "fzz") if importlib.util.find_spec(m) is not None]
    try:
        importlib.metadata.version("fzzpy")
        dist = True
    except importlib.metadata.PackageNotFoundError:
        dist = False
    if found or dist:
        raise RuntimeError(f"FZZ guard: fzzpy distribution {dist}, importable {found}")
    return {"fzzpy_distribution_installed": False, "importable_in_venv": [],
            "commutazzio_responses_checked": cz.checked, "responses_with_fzz_module_loaded": 0}


def versions():
    out = {}
    for p in PACKAGES:
        try:
            out[p] = importlib.metadata.version(p)
        except importlib.metadata.PackageNotFoundError:
            out[p] = None
    out["python"] = sys.version.split()[0]
    out["node"] = subprocess.run([NODE, "--version"], capture_output=True, text=True).stdout.strip()
    return out


_ABS = re.compile(r"(?:/(?:Users|private|tmp|home|var|opt|Volumes)/|[A-Za-z]:\\)[^\s'\"),]*")


def scrub(s):
    """An error message with any absolute path replaced by <path>."""
    return _ABS.sub("<path>", s)


def assert_clean(text):
    """The results file must not contain absolute paths, the user name or the
    host name."""
    bad = [m.group(0) for m in [_ABS.search(text)] if m]
    if os.path.expanduser("~") in text:
        bad.append("home directory")
    for word in {getpass.getuser(), socket.gethostname(), socket.gethostname().split(".")[0]}:
        if word and re.search(r"(?<![A-Za-z0-9])" + re.escape(word) + r"(?![A-Za-z0-9])", text):
            bad.append("user or host name")
    if bad:
        raise RuntimeError(f"results contain {sorted(set(bad))}")


def write_json(path, obj):
    text = json.dumps(obj, indent=1, default=str)
    assert_clean(text)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text + "\n")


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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--primes", default="2,3,5", help="primes for every case")
    ap.add_argument("--extra-primes", default="7,11,32749", help="also checked on the realized bricks")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--out", default=os.path.join(HERE, "results", "compare.json"))
    args = ap.parse_args()
    primes = [int(p) for p in args.primes.split(",") if p]
    extra = [int(p) for p in args.extra_primes.split(",") if p]
    with open(os.path.join(DATA, "index.json")) as fh:
        index = json.load(fh)
    if args.quick:
        index = [c for c in index if c["family"] == "example" or c["name"].endswith("_0") or c["name"] in
                 ("realized_I00", "realized_record_N1", "realized_universal_N1")]
    cz, ours = start_workers()
    t_start = time.time()
    report = {"meta": {"date": time.strftime("%Y-%m-%d"), "versions": versions(), "primes": primes,
                       "extra_primes_on_realized_bricks": extra, "dimension": 1},
              "cases": [], "label_map": {}, "label_map_source": "realized-interval cases, GF(2)"}

    # 1. commutazzio's interval labels I1...I55 from the realized interval modules
    label_map = {}
    for c in json.load(open(os.path.join(DATA, "index.json"))):
        if c["family"] != "realized-interval":
            continue
        o = ours.ask(op="decomp", case=c["name"], dim=1, prime=2)
        z = cz.ask(op="decomp", case=c["name"], dim=1, prime=2)
        assert o["ok"] and z["ok"], (o.get("error"), z.get("error"))
        assert list(o["cl4"].values()) == [1] and list(z["mult"].values()) == [1], (c["name"], o["cl4"], z["mult"])
        (oname,) = o["cl4"].keys()
        (zname,) = z["mult"].keys()
        label_map[zname] = oname
    for k in range(1, 22):
        label_map[f"N{k}"] = f"N{k}"
    assert len(set(label_map.values())) == len(label_map) == 76, "label map is not a bijection onto 76 names"
    report["label_map"] = label_map
    print(f"label map: {len(label_map)} labels, bijective; e.g. I51 -> {label_map.get('I51')}", flush=True)

    # 2. every case
    for c in index:
        name, n = c["name"], c["n"]
        row = {"case": name, "family": c["family"], "n": n, "simplices": c["simplices"], "decomp": {}}
        target, via = name, None
        if n < 4:
            z = cz.ask(op="decomp", case=name, dim=1, prime=primes[0])
            row["commutazzio_on_cl_n"] = "ok" if z.get("ok") else scrub(z.get("error", ""))
            if not z.get("ok"):
                target, via = extend_to_cl4(name), "CL(4) extension by zero"
        row["via"] = via
        ps = list(primes)
        if c["family"].startswith("realized-") and "brick" in c["family"]:
            ps += [p for p in extra if p not in ps]
        for p in ps:
            o = ours.ask(op="decomp", case=name, dim=1, prime=p)
            z = cz.ask(op="decomp", case=target, dim=1, prime=p)
            if not z.get("ok") or not o.get("ok"):
                row["decomp"][p] = {"error": scrub(z.get("error") or o.get("error"))}
                continue
            zmapped = {label_map.get(k, k): v for k, v in z["mult"].items()}
            row["decomp"][p] = {
                "agree": zmapped == o["cl4"],
                "ours": o["mult"],
                "ours_cl4": o["cl4"],
                "commutazzio": z["mult"],
                "commutazzio_as_ours": zmapped,
                "commutazzio_prime": z["prime"],
            }
        report["cases"].append(row)
        dec = " ".join(f"p{p}:{'=' if v.get('agree') else ('ERR' if 'error' in v else '≠')}" for p, v in row["decomp"].items())
        print(f"[{time.time() - t_start:7.1f}s] {name:34s} n={n} {dec}", flush=True)
    cz.close()
    ours.close()
    report["meta"]["wall_minutes"] = round((time.time() - t_start) / 60, 1)
    report["fzz_guard"] = fzz_guard_record(cz)
    write_json(args.out, report)
    by = defaultdict(Counter)
    for r in report["cases"]:
        for p, d in r["decomp"].items():
            by[(r["family"], p)]["agree" if d.get("agree") else ("error" if "error" in d else "differ")] += 1
    print("\nfamily / prime / agree / differ / error")
    for (fam, p), cnt in sorted(by.items()):
        print(f"{fam:26s} GF({p:<5d}) {cnt['agree']:4d} {cnt['differ']:4d} {cnt['error']:4d}")
    print(f"FZZ guard: {report['fzz_guard']}")
    print(f"wrote {os.path.relpath(args.out, ROOT)}")


if __name__ == "__main__":
    main()
