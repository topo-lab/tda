"""What one call runs on, observed from outside the process (macOS only).

    <venv>/bin/python benchmarks/ladder_commutazzio/processes.py [--repeat 2]

For each (op, case) the call is made `--repeat` times in one worker while a
sampler, every 50 ms, lists the worker's descendant processes (`ps`) and reads
each one's thread count, running-thread count and CPU time with libproc's
proc_pidinfo(PROC_PIDTASKINFO). Reported per call: wall time (the worker's own
timer), CPU time of the worker and of the processes that appeared during the
call (last sample of each, so slightly low), the number of such processes, the
most descendants alive at once, the most threads in one process, the most
threads running at once over the whole tree, and the worker's CPU time in the
second after the call returned (sampling stops 0.2 s after the call, so that
second starts 0.2 s after it). Nothing here looks inside either library.
"""

import argparse
import ctypes
import json
import os
import struct
import subprocess
import sys
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from compare import DATA, NODE, ROOT, Worker  # noqa: E402

CALLS = [
    ("approx", "example_4_10_Xa", 2),
    ("approx", "random_n8_0", 2),
    ("approx", "dogbone_thinning_n8", 2),
    ("decomp", "example_4_10_Xa", 2),
    ("decomp", "example_4_10_Xa", 32749),
    ("decomp", "dogbone_thinning_n4", 2),
]

_libproc = ctypes.CDLL("/usr/lib/libproc.dylib")
_libc = ctypes.CDLL("/usr/lib/libSystem.B.dylib")


class _Timebase(ctypes.Structure):
    _fields_ = [("numer", ctypes.c_uint32), ("denom", ctypes.c_uint32)]


_tb = _Timebase()
_libc.mach_timebase_info(ctypes.byref(_tb))
_TICK_NS = _tb.numer / _tb.denom  # pti_total_* are in Mach absolute-time units


def taskinfo(pid):
    """(cpu_ms, threads, running threads) of a live process, or None."""
    buf = ctypes.create_string_buffer(96)
    n = _libproc.proc_pidinfo(ctypes.c_int(pid), ctypes.c_int(4), ctypes.c_uint64(0), buf, ctypes.c_int(96))
    if n != 96:
        return None
    v = struct.unpack("6Q12i", buf.raw)
    return ((v[2] + v[3]) * _TICK_NS / 1e6, v[6 + 9], v[6 + 10])


def tree(root):
    out = subprocess.run(["ps", "-A", "-o", "pid=,ppid="], capture_output=True, text=True).stdout
    kids = {}
    for line in out.splitlines():
        pid, ppid = (int(x) for x in line.split())
        kids.setdefault(ppid, []).append(pid)
    seen, stack = [], [root]
    while stack:
        p = stack.pop()
        for c in kids.get(p, []):
            seen.append(c)
            stack.append(c)
    return seen


class Sampler(threading.Thread):
    def __init__(self, root):
        super().__init__(daemon=True)
        self.root, self.stop = root, threading.Event()
        self.cpu, self.max_alive, self.max_threads, self.max_running = {}, 0, 0, 0
        self.root_cpu0 = taskinfo(root)[0]
        self.preexisting = set(tree(root))

    def run(self):
        while True:
            d = tree(self.root)
            self.max_alive = max(self.max_alive, len(d))
            running = 0
            for pid in [self.root] + d:
                t = taskinfo(pid)
                if t is None:
                    continue
                self.max_threads = max(self.max_threads, t[1])
                running += t[2]
                if pid != self.root and pid not in self.preexisting:
                    self.cpu[pid] = t[0]
            self.max_running = max(self.max_running, running)
            if self.stop.is_set():
                break
            time.sleep(0.05)

    def result(self):
        root_cpu = taskinfo(self.root)[0] - self.root_cpu0
        return {"cpu_worker_ms": round(root_cpu, 1), "cpu_new_processes_ms": round(sum(self.cpu.values()), 1),
                "new_processes": len(self.cpu), "max_alive": self.max_alive,
                "max_threads": self.max_threads, "max_running_threads": self.max_running}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repeat", type=int, default=2)
    ap.add_argument("--out", default=os.path.join(HERE, "results", "processes.json"))
    args = ap.parse_args()
    work = os.environ.get("CZ_WORKDIR", os.path.join(HERE, ".work"))
    os.makedirs(work, exist_ok=True)
    workers = {
        "commutazzio": Worker([sys.executable, os.path.join(HERE, "cz_worker.py"), DATA], cwd=work),
        "ours": Worker([NODE, os.path.join(HERE, "ours_worker.mjs"), DATA], cwd=ROOT),
    }
    pids = {k: w.ask(op="ping")["pid"] for k, w in workers.items()}
    rows = []
    for op, case, prime in CALLS:
        for engine, w in workers.items():
            for k in range(args.repeat):
                s = Sampler(pids[engine])
                s.start()
                r = w.ask(op=op, case=case, dim=1, prime=prime)
                time.sleep(0.2)
                s.stop.set()
                s.join()
                if not r.get("ok"):
                    raise RuntimeError(r.get("error"))
                res = s.result()
                # CPU the worker burns in the second after the call returned
                # (idle as far as the protocol is concerned)
                c0 = taskinfo(pids[engine])[0]
                time.sleep(1.0)
                idle = taskinfo(pids[engine])[0] - c0
                row = {"engine": engine, "op": op, "case": case, "prime": prime, "call": k + 1,
                       "wall_ms": round(r["ms"], 1), **res, "cpu_idle_next_1s_ms": round(idle, 1)}
                rows.append(row)
                print(json.dumps(row), flush=True)
    for w in workers.values():
        w.close()
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w") as fh:
        json.dump(rows, fh, indent=1)


if __name__ == "__main__":
    main()
