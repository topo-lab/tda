"""Timings of tda-wasm/ladder (wasm in Node) and commutazzio (native Python)
on identical inputs.

    <venv>/bin/python benchmarks/ladder_commutazzio/bench.py [--rounds 5] [--warmup 1] [--settle 0.5]

Protocol, per case and per computation:
  * same input: both workers read the same case JSON and build their own
    filtration from it once (commutazzio: SimplexTree inserts + CLFiltration;
    ours: flattenLadderFiltration), outside every timer (reported as build_ms);
  * same field and homology degree: H_1 over GF(2) for the connected
    persistence diagram (commutazzio's only field for it); the CL(4)
    decomposition at the stated prime;
  * bare calls: commutazzio `inv.cPD_computation(homology_dim=1)` and
    `inv.total_decomposition_computation(dim=1, prime=p)` on a fresh
    `inv = CLInvariants(clf)` constructed outside the timer (reported as
    setup_ms); ours `intervalApproximation(flat, {dimension: 1, prime: p})`
    and `decomposeCL4(flat, {...})`. Each worker times its own call
    (perf_counter_ns / performance.now()) and converts the result to JSON
    after the timer stops;
  * warmups: `--warmup` untimed calls per engine before the timed rounds;
  * alternated rounds: `--rounds` rounds, the engine that goes first alternates
    every round, both workers stay alive for the whole run, and the driver
    waits `--settle` seconds before every call (after a decomposition call
    commutazzio's worker keeps ~23 threads busy for about 0.2 s; the pause
    keeps that out of the other engine's timer);
  * min and median over the rounds, plus the median CPU time of the call
    (process + reaped children; see processes.py for what commutazzio runs on).
Ours is one single-threaded wasm instance. commutazzio is run as installed:
cPD_computation starts 16-17 Python processes per call (up to 10 alive at
once), and the decomposition runs in the worker process on up to 23 threads
at once (processes.py).
"""

import argparse
import json
import os
import platform
import statistics
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from compare import DATA, NODE, ROOT, Worker  # noqa: E402

DEFAULT_CASES = [
    ("approx", "example_4_10_Xa", 2),
    ("approx", "random_n8_0", 2),
    ("approx", "realized_universal_N11", 2),
    ("approx", "rips_circle60_n4", 2),
    ("approx", "rips_circle60_n8", 2),
    ("approx", "dogbone_thinning_n4", 2),
    ("approx", "dogbone_thinning_n8", 2),
    ("approx", "rips_circle120_n8", 2),
    ("approx", "rips_circle200_n8", 2),
    ("decomp", "example_4_10_Xa", 2),
    ("decomp", "realized_universal_N11", 2),
    ("decomp", "realized_universal_N11", 32749),
    ("decomp", "rips_circle60_n4", 2),
    ("decomp", "dogbone_thinning_n4", 2),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rounds", type=int, default=5)
    ap.add_argument("--warmup", type=int, default=1)
    ap.add_argument("--settle", type=float, default=0.5)
    ap.add_argument("--cases", default="", help="comma list of op:case:prime (default: the built-in set)")
    ap.add_argument("--out", default=os.path.join(HERE, "results", "timing.json"))
    args = ap.parse_args()
    cases = DEFAULT_CASES
    if args.cases:
        cases = [(op, c, int(p)) for op, c, p in (x.split(":") for x in args.cases.split(","))]
    work = os.environ.get("CZ_WORKDIR", os.path.join(HERE, ".work"))
    os.makedirs(work, exist_ok=True)
    engines = {
        "commutazzio": Worker([sys.executable, os.path.join(HERE, "cz_worker.py"), DATA], cwd=work),
        "ours": Worker([NODE, os.path.join(HERE, "ours_worker.mjs"), DATA], cwd=ROOT),
    }
    with open(os.path.join(DATA, "index.json")) as fh:
        sizes = {c["name"]: (c["n"], c["simplices"]) for c in json.load(fh)}
    load_start = os.getloadavg()
    rows = []
    t0 = time.time()

    def call(name, req):
        time.sleep(args.settle)
        r = engines[name].ask(**req)
        if not r.get("ok"):
            raise RuntimeError(f"{name} {req}: {r.get('error')}")
        return r

    for op, case, prime in cases:
        req = {"op": op, "case": case, "dim": 1, "prime": prime}
        for _ in range(args.warmup):
            for name in engines:
                call(name, req)
        ms = {"commutazzio": [], "ours": []}
        cpu = {"commutazzio": [], "ours": []}
        extra = {}
        for k in range(args.rounds):
            order = ["commutazzio", "ours"] if k % 2 == 0 else ["ours", "commutazzio"]
            for name in order:
                r = call(name, req)
                ms[name].append(r["ms"])
                cpu[name].append(r["cpu_ms"])
                extra[f"{name}_build_ms"] = r.get("build_ms")
                if "setup_ms" in r:
                    extra.setdefault("commutazzio_setup_ms", []).append(r["setup_ms"])
        n, simplices = sizes[case]
        row = {"op": op, "case": case, "n": n, "simplices": simplices, "prime": prime,
               "rounds": args.rounds, "warmup": args.warmup}
        for name in engines:
            row[f"{name}_ms"] = ms[name]
            row[f"{name}_min"] = min(ms[name])
            row[f"{name}_median"] = statistics.median(ms[name])
            row[f"{name}_cpu_median"] = statistics.median(cpu[name])
        row["commutazzio_setup_median"] = statistics.median(extra.pop("commutazzio_setup_ms"))
        row.update(extra)
        row["ratio_median"] = row["commutazzio_median"] / row["ours_median"]
        rows.append(row)
        print(f"[{time.time() - t0:7.1f}s] {op:6s} {case:24s} n={n} |K|={simplices:6d} GF({prime}) "
              f"commutazzio min {row['commutazzio_min']:9.1f} med {row['commutazzio_median']:9.1f} ms "
              f"(cpu {row['commutazzio_cpu_median']:9.1f}) | ours min {row['ours_min']:8.2f} "
              f"med {row['ours_median']:8.2f} ms (cpu {row['ours_cpu_median']:8.2f}) | x{row['ratio_median']:.0f}",
              flush=True)
    for w in engines.values():
        w.close()
    node_version = subprocess.run([NODE, "--version"], capture_output=True, text=True).stdout.strip()
    meta = {
        "date": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "machine": f"{platform.system()} {platform.machine()} {platform.mac_ver()[0]}",
        "cpu": subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True).stdout.strip(),
        "cores": os.cpu_count(),
        "load_average_start": load_start,
        "load_average_end": os.getloadavg(),
        "commutazzio_python": sys.version.split()[0],
        "node": node_version,
        "settle_s": args.settle,
    }
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w") as fh:
        json.dump({"meta": meta, "rows": rows}, fh, indent=1)
    print(f"load average start {load_start}, end {meta['load_average_end']}")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
