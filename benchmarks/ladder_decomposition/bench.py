"""Timings of the CL(4) decomposition in @topolab/tda/ladder (wasm in Node)
and in commutazzio (CPython) on identical inputs.

    <venv>/bin/python benchmarks/ladder_decomposition/bench.py [--rounds 5] [--warmup 1] [--settle 0.5]

Protocol, per case and per prime:
  * same input: both workers read the same case JSON and build their own
    filtration from it once (commutazzio: SimplexTree inserts + CLFiltration;
    ours: flattenLadderFiltration), outside every timer (reported as build_ms);
  * same computation: the decomposition of H_1 over GF(p), p as stated;
  * bare calls: commutazzio `inv.total_decomposition_computation(dim=1,
    prime=p)` on a fresh `inv = CLInvariants(clf)` constructed outside the
    timer (reported as setup_ms); ours `decomposeCL4(flat, {dim: 1,
    coeff: p})`. Each worker times its own call (perf_counter_ns /
    performance.now()) and converts the result to JSON after the timer stops;
  * warmups: `--warmup` untimed calls per engine before the timed rounds;
  * alternated rounds: `--rounds` rounds, the engine that goes first alternates
    every round, both workers stay alive for the whole run, and the driver
    waits `--settle` seconds before every call, so that work an engine does
    after returning stays out of the other engine's timer;
  * min and median over the rounds, plus the median CPU time of the call
    (commutazzio: its process and reaped children; ours: the Node process).
Ours is one wasm instance on one thread. commutazzio is run as installed by
install_commutazzio.sh, without fzzpy; every one of its responses must report
that neither fzzpy nor fzz is loaded, or the run stops.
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
from compare import DATA, ROOT, WORK, cz_worker, fzz_guard_record, ours_worker, versions, write_json  # noqa: E402

DEFAULT_CASES = [
    ("example_4_10_Xa", 2),
    ("realized_every_field_N11", 2),
    ("realized_every_field_N11", 3),
    ("realized_every_field_N11", 5),
    ("realized_every_field_N11", 7),
    ("realized_every_field_N11", 11),
    ("realized_every_field_N11", 32749),
    ("rips_circle60_n4", 2),
    ("dogbone_thinning_n4", 2),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rounds", type=int, default=5)
    ap.add_argument("--warmup", type=int, default=1)
    ap.add_argument("--settle", type=float, default=0.5)
    ap.add_argument("--cases", default="", help="comma list of case:prime (default: the built-in set)")
    ap.add_argument("--out", default=os.path.join(HERE, "results", "timing.json"))
    args = ap.parse_args()
    cases = DEFAULT_CASES
    if args.cases:
        cases = [(c, int(p)) for c, p in (x.split(":") for x in args.cases.split(","))]
    os.makedirs(WORK, exist_ok=True)
    engines = {"commutazzio": cz_worker(WORK), "ours": ours_worker()}
    ping = engines["commutazzio"].ask(op="ping")
    if ping["fzz_findable"]:
        raise RuntimeError(f"FZZ guard: importable in the commutazzio venv: {ping['fzz_findable']}")
    with open(os.path.join(DATA, "index.json")) as fh:
        sizes = {c["name"]: (c["n"], c["simplices"]) for c in json.load(fh)}
    load_start = os.getloadavg()
    rows = []
    t0 = time.time()

    seen = {}

    def call(name, req):
        time.sleep(args.settle)
        r = engines[name].ask(**req)
        if not r.get("ok"):
            raise RuntimeError(f"{name} {req}: {r.get('error')}")
        # every answer, warmup included: CL(4) names (ours: cl4Name)
        seen.setdefault(name, set()).add(json.dumps(r.get("cl4", r["mult"]), sort_keys=True))
        return r

    for case, prime in cases:
        req = {"op": "decomp", "case": case, "dim": 1, "prime": prime}
        seen.clear()
        for _ in range(args.warmup):
            for name in engines:
                call(name, req)
        ms = {"commutazzio": [], "ours": []}
        cpu = {"commutazzio": [], "ours": []}
        setup, build = [], {}
        for k in range(args.rounds):
            order = ["commutazzio", "ours"] if k % 2 == 0 else ["ours", "commutazzio"]
            for name in order:
                r = call(name, req)
                ms[name].append(r["ms"])
                cpu[name].append(r["cpu_ms"])
                build[name] = r["build_ms"]
                if "setup_ms" in r:
                    setup.append(r["setup_ms"])
        n, simplices = sizes[case]
        row = {"case": case, "n": n, "simplices": simplices, "prime": prime,
               "rounds": args.rounds, "warmup": args.warmup}
        for name in engines:
            row[f"{name}_ms"] = ms[name]
            row[f"{name}_min"] = min(ms[name])
            row[f"{name}_median"] = statistics.median(ms[name])
            row[f"{name}_cpu_median"] = statistics.median(cpu[name])
            row[f"{name}_build_ms"] = build[name]
        row["commutazzio_setup_median"] = statistics.median(setup)
        row["ratio_median"] = row["commutazzio_median"] / row["ours_median"]
        row["answers"] = {name: json.loads(next(iter(seen[name]))) for name in engines}
        row["distinct_answers"] = {name: len(seen[name]) for name in engines}
        row["load_average_after"] = os.getloadavg()
        rows.append(row)
        print(f"[{time.time() - t0:7.1f}s] {case:24s} n={n} |K|={simplices:6d} GF({prime}) "
              f"commutazzio min {row['commutazzio_min']:9.1f} med {row['commutazzio_median']:9.1f} ms "
              f"(cpu {row['commutazzio_cpu_median']:9.1f}) | ours min {row['ours_min']:8.2f} "
              f"med {row['ours_median']:8.2f} ms (cpu {row['ours_cpu_median']:8.2f}) | x{row['ratio_median']:.1f}",
              flush=True)
    for w in engines.values():
        w.close()
    meta = {
        "date": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "machine": f"{platform.system()} {platform.machine()} {platform.mac_ver()[0]}",
        "cpu": subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True).stdout.strip(),
        "cores": os.cpu_count(),
        "memory_gb": int(subprocess.run(["sysctl", "-n", "hw.memsize"], capture_output=True, text=True).stdout.strip() or 0) // 2**30,
        "load_average_start": load_start,
        "load_average_end": os.getloadavg(),
        "versions": versions(),
        "settle_s": args.settle,
        "wall_minutes": round((time.time() - t0) / 60, 1),
    }
    out = {"meta": meta, "fzz_guard": fzz_guard_record(engines["commutazzio"]), "rows": rows}
    write_json(args.out, out)
    print(f"load average start {load_start}, end {meta['load_average_end']}")
    print(f"FZZ guard: {out['fzz_guard']}")
    print(f"wrote {os.path.relpath(args.out, ROOT)}")


if __name__ == "__main__":
    main()
