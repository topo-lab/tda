#!/usr/bin/env python3
"""Vineyard benchmark: this package's Rust core against the other
implementations of transposition updates, on the same inputs.

    python3 benchmarks/vineyards/run.py --native <native> --bin <dir> --work <dir> \
        [--rounds 7] [--max-load 18] [--wait 1800] [--provisional] [--tiers tiny,small,medium]

`--native` is benchmarks/vineyards/native.rs compiled as the README says;
`--bin` holds the competitors' harnesses (built outside the checkout; the
README names them and the contract they implement); `--work` is a scratch
directory for the generated inputs, emptied at the end.

For every input and implementation: one run whose final pairing must equal
ours (SHA-256 of the pairs file; the file is deleted once hashed), then
`--rounds` timed runs, the implementations interleaved in an order rotated
every round. A run starts only when the 1-minute load average is below
`--max-load`; the script waits up to `--wait` seconds for that, and stops
unless `--provisional` is given, in which case the run is made anyway and
the result is marked. Writes results.json next to this file and prints the
tables of RESULTS.md.
"""
import argparse
import hashlib
import json
import os
import platform
import shutil
import statistics
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))

# name -> (generator command, its arguments, tier)
INPUTS = {
    "rips-tiny": ("gen-rips", ["24", "2", "0.5", "2", "0.03", "101"], "tiny"),
    "random-tiny": ("gen-random", ["24", "2", "0.5", "2", "4000", "102"], "tiny"),
    "rips-small": ("gen-rips", ["60", "2", "0.35", "2", "0.02", "1"], "small"),
    "grid-small": ("gen-grid", ["40", "0.05", "2"], "small"),
    "random-small": ("gen-random", ["60", "2", "0.35", "2", "200000", "3"], "small"),
    "strict-small": ("gen-strict", ["60", "2", "0.35", "2", "0.05", "21"], "small"),
    "rips-medium": ("gen-rips", ["250", "2", "0.25", "2", "0.002", "11"], "medium"),
    "grid-medium": ("gen-grid", ["120", "0.004", "12"], "medium"),
    "random-medium": ("gen-random", ["250", "2", "0.25", "2", "2000000", "13"], "medium"),
    "strict-medium": ("gen-strict", ["250", "2", "0.25", "2", "0.01", "22"], "medium"),
}

GUDHI_COLUMNS = ["small_vector", "vector", "naive_vector", "intrusive_set", "set", "unordered_set", "heap", "intrusive_list", "list"]
# harness binary -> tiers it is run on (the others are too slow there: see RESULTS.md)
KERNEL = {"vy_dionysus2_u": "tiny,small,medium", "vy_dionysus2_v": "tiny,small,medium", "vy_dionysus1": "tiny,small,medium"}
for _c in GUDHI_COLUMNS:
    KERNEL[f"vy_gudhi_ru_{_c}"] = "tiny,small,medium"
    KERNEL[f"vy_gudhi_chain_{_c}"] = "tiny,small,medium"
KERNEL["vy_oineus"] = "tiny,small"
KERNEL["vy_bats"] = "tiny"
KERNEL["vy_pbsig"] = "tiny"
HOMOTOPY = ["vy_dionysus2_homotopy_u", "vy_dionysus2_homotopy"]
OURS = "tda-core"


def sha(path):
    with open(path, "rb") as f:
        digest = hashlib.sha256(f.read()).hexdigest()
    os.remove(path)
    return digest


class Runner:
    def __init__(self, args):
        self.args = args
        self.loads = []
        self.over = 0

    def wait_for_load(self):
        deadline = time.time() + self.args.wait
        while True:
            load = os.getloadavg()[0]
            if load < self.args.max_load:
                break
            if time.time() >= deadline:
                if not self.args.provisional:
                    sys.exit(f"load average {load:.1f} stayed above {self.args.max_load}; rerun later or pass --provisional")
                self.over += 1
                break
            time.sleep(15)
        self.loads.append(os.getloadavg()[0])

    def run(self, cmd, timeout):
        self.wait_for_load()
        try:
            out = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        except subprocess.TimeoutExpired:
            return None
        lines = [l for l in out.stdout.splitlines() if l.startswith("{")]
        if out.returncode != 0 or not lines:
            return None
        return json.loads(lines[-1])


def summary(samples):
    return {"median": statistics.median(samples), "min": min(samples), "max": max(samples), "runs": len(samples)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--native", required=True)
    ap.add_argument("--bin", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--rounds", type=int, default=7)
    ap.add_argument("--max-load", type=float, default=18.0)
    ap.add_argument("--wait", type=float, default=1800.0)
    ap.add_argument("--provisional", action="store_true")
    ap.add_argument("--tiers", default="tiny,small,medium")
    ap.add_argument("--timeout", type=float, default=900.0)
    args = ap.parse_args()
    runner = Runner(args)
    os.makedirs(args.work, exist_ok=True)
    if shutil.disk_usage(args.work).free < 30 * 2**30:
        sys.exit("less than 30 GB free: not starting")
    tiers = args.tiers.split(",")
    results = {"inputs": {}, "kernel": {}, "homotopy": {}, "scratch": {}, "not_run": {}}
    for name, (gen, gen_args, tier) in INPUTS.items():
        if tier not in tiers:
            continue
        d = os.path.join(args.work, name)
        made = subprocess.run([args.native, gen, d] + gen_args, capture_output=True, text=True, check=True)
        info = json.loads(made.stdout.splitlines()[-1])
        info.pop("dir", None)
        info["tier"] = tier
        results["inputs"][name] = info
        cx, swaps = os.path.join(d, "complex.txt"), os.path.join(d, "swaps.bin")
        out = os.path.join(d, "pairs.txt")

        # --- the transposition kernel -------------------------------------
        impls = {OURS: [args.native, "run"]}
        for binary, where in KERNEL.items():
            path = os.path.join(args.bin, binary)
            if tier in where.split(",") and os.path.exists(path):
                impls[binary] = [path]
            else:
                results["not_run"].setdefault(binary, []).append(name)
        reference, ok = None, []
        for impl, cmd in impls.items():
            first = runner.run(cmd + [cx, swaps, out, "1"], args.timeout)
            if first is None or not os.path.exists(out):
                results["not_run"].setdefault(impl, []).append(name + " (failed or timed out)")
                continue
            digest = sha(out)
            if impl == OURS:
                reference = digest
            if digest != reference:
                results["not_run"].setdefault(impl, []).append(name + " (PAIRING DIFFERS)")
                continue
            ok.append(impl)
        samples = {impl: {"init": [], "update": []} for impl in ok}
        for r in range(args.rounds):
            order = ok[r % len(ok):] + ok[:r % len(ok)]
            for impl in order:
                j = runner.run(impls[impl] + [cx, swaps, out, "1"], args.timeout)
                if os.path.exists(out):
                    os.remove(out)
                if j is None:
                    continue
                samples[impl]["init"].append(j["init_ns"][0])
                samples[impl]["update"].append(j["update_ns"][0])
        results["kernel"][name] = {
            impl: {"init_ns": summary(s["init"]), "update_ns": summary(s["update"]), "pairs_sha256": reference}
            for impl, s in samples.items() if s["update"]
        }

        # --- the from-scratch reducer on orders along the schedule ---------
        j = runner.run([args.native, "scratch", cx, swaps, "5", "5"], args.timeout)
        if j is not None:
            results["scratch"][name] = summary(j["scratch_ns"])

        # --- the whole homotopy (inputs that have two frames) --------------
        f0, f1 = os.path.join(d, "f0.bin"), os.path.join(d, "f1.bin")
        if gen == "gen-strict" and os.path.exists(f0):
            impls = {OURS: [args.native, "homotopy"]}
            for binary in HOMOTOPY:
                path = os.path.join(args.bin, binary)
                if os.path.exists(path):
                    impls[binary] = [path]
            reference, ok, counts = None, [], {}
            for impl, cmd in impls.items():
                first = runner.run(cmd + [cx, f0, f1, out, "1"], args.timeout)
                if first is None or not os.path.exists(out):
                    continue
                digest = sha(out)
                if impl == OURS:
                    reference = digest
                if digest == reference:
                    ok.append(impl)
                    counts[impl] = first["swaps"]
            samples = {impl: [] for impl in ok}
            for r in range(args.rounds):
                order = ok[r % len(ok):] + ok[:r % len(ok)]
                for impl in order:
                    j = runner.run(impls[impl] + [cx, f0, f1, out, "1"], args.timeout)
                    if os.path.exists(out):
                        os.remove(out)
                    if j is not None:
                        samples[impl].append(j["total_ns"][0])
            results["homotopy"][name] = {
                impl: {"total_ns": summary(s), "transpositions": counts[impl]} for impl, s in samples.items() if s
            }
        shutil.rmtree(d)

    cpu = subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True).stdout.strip()
    commit = subprocess.run(["git", "-C", HERE, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    rustc = subprocess.run(["rustc", "--version"], capture_output=True, text=True).stdout.strip()
    results["meta"] = {
        "date": time.strftime("%Y-%m-%d"),
        "machine": f"{cpu or platform.processor()}, {os.cpu_count()} cores, {platform.system()} {platform.release()} {platform.machine()}",
        "commit": commit,
        "rustc": rustc,
        "rounds": args.rounds,
        "max_load": args.max_load,
        "load_at_runs": {"min": min(runner.loads), "median": statistics.median(runner.loads), "max": max(runner.loads)},
        "runs_started_above_max_load": runner.over,
        "runs": len(runner.loads),
        "load_rule_met": runner.over == 0,
    }
    with open(os.path.join(HERE, "results.json"), "w") as f:
        json.dump(results, f, indent=1, sort_keys=True)
        f.write("\n")
    report(results)


def ratio(ours, other):
    """`ours` against `other` (both times): 'N× faster' or 'N× slower'."""
    if ours <= other:
        return f"{other / ours:.1f}× faster"
    return f"{ours / other:.1f}× slower"


def geomean(xs):
    return statistics.geometric_mean(xs) if xs else float("nan")


def label(impl):
    return impl.replace("vy_", "").replace("_", " ")


def report(results):
    meta = results["meta"]
    print(f"Machine: {meta['machine']}. Date: {meta['date']}. Commit {meta['commit']}, {meta['rustc']}.")
    load = meta["load_at_runs"]
    print(f"Load average (1 min) when the runs started: min {load['min']:.1f}, median {load['median']:.1f}, max {load['max']:.1f}; "
          f"{meta['runs_started_above_max_load']} of {meta['runs']} runs started above {meta['max_load']:.0f}.")
    print(f"Rounds: {meta['rounds']}; medians, with [min, max].\n")
    for phase, title in (("update_ns", "Transpositions (update)"), ("init_ns", "Initial decomposition")):
        print(f"### {title}\n")
        print("| input | cells | transpositions | ours | fastest other | ours against it | next others |")
        print("|---|---:|---:|---:|---|---|---|")
        speedups = []
        for name, by in results["kernel"].items():
            info = results["inputs"][name]
            ours = by[OURS][phase]
            others = sorted(((v[phase]["median"], k) for k, v in by.items() if k != OURS))
            if not others:
                continue
            best_t, best = others[0]
            speedups.append(best_t / ours["median"])
            unit = (lambda t: f"{t / info['swaps']:.1f} ns each") if phase == "update_ns" else (lambda t: f"{t / 1e6:.2f} ms")
            rest = ", ".join(f"{label(k)} {t / best_t:.1f}×" for t, k in others[1:4])
            print(f"| {name} | {info['n']} | {info['swaps']} | {unit(ours['median'])} [{unit(ours['min'])}, {unit(ours['max'])}] | "
                  f"{label(best)}: {unit(best_t)} (1×) | {ratio(ours['median'], best_t)} | {rest} |")
        if speedups:
            g = geomean(speedups)
            print(f"\nGeometric mean against the fastest other implementation of each row: {ratio(1.0, g)}.\n")
    print("### The whole homotopy (decomposition, kinetic sort, vines)\n")
    print("| input | cells | our transpositions | ours | fastest other | its transpositions | ours against it |")
    print("|---|---:|---:|---:|---|---:|---|")
    for name, by in results["homotopy"].items():
        info = results["inputs"][name]
        ours = by[OURS]
        others = sorted(((v["total_ns"]["median"], k) for k, v in by.items() if k != OURS))
        if not others:
            continue
        best_t, best = others[0]
        ms = lambda t: f"{t / 1e6:.1f} ms"
        print(f"| {name} | {info['n']} | {ours['transpositions']} | {ms(ours['total_ns']['median'])} [{ms(ours['total_ns']['min'])}, {ms(ours['total_ns']['max'])}] | "
              f"{label(best)}: {ms(best_t)} (1×) | {by[best]['transpositions']} | {ratio(ours['total_ns']['median'], best_t)} |")
    print("\n### Against recomputing from scratch with this package's reducer\n")
    print("| input | cells | one transposition (ours) | one recomputation | transpositions one recomputation pays for | the input's transpositions |")
    print("|---|---:|---:|---:|---:|---:|")
    for name, s in results["scratch"].items():
        info = results["inputs"][name]
        ours = results["kernel"][name][OURS]["update_ns"]["median"] / max(1, info["swaps"])
        print(f"| {name} | {info['n']} | {ours:.1f} ns | {s['median'] / 1e3:.0f} µs | {s['median'] / ours:.0f} | {info['swaps']} |")
    if results["not_run"]:
        print("\n### Not run\n")
        for impl, where in sorted(results["not_run"].items()):
            print(f"- {label(impl)}: {', '.join(where)}")


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--report":
        with open(sys.argv[2]) as f:
            report(json.load(f))
    else:
        main()
