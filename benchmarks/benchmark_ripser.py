"""
ripser.py benchmark — third package in the comparison, Rips persistence only
(that is all ripser does; it has no alpha/cubical/representations).

Task: the shared cross-package 'rips_end_to_end' — 2D point cloud (identical
LCG datasets, see benchmark_native.py) -> persistence diagram, threshold 2.0.

Scope note: ripser computes H0..Hmaxdim directly from the distance matrix
with implicit cofacets — it never materializes the simplex tree, which is
the whole point of comparing against it. maxdim=1 matches the homology
the wasm/GUDHI 2-skeleton run produces (H0 + H1; their extra essential-H2
output costs nothing extra to produce). maxdim=2 is also recorded since
it is the more common ripser invocation.

Run: python3 benchmark_ripser.py  (writes benchmark_results_ripser.json)
"""

import json
import multiprocessing
import platform
import statistics
import sys
import time
from datetime import datetime, timezone

import numpy as np
from ripser import ripser

try:
    from importlib.metadata import version
    RIPSER_VERSION = version('ripser')
except Exception:
    RIPSER_VERSION = 'unknown'

WARMUP = 2
RUNS = 5


def make_random():
    """Deterministic LCG, seed 42 — exact mirror of benchmark_wasm.mjs."""
    state = {'seed': 42}

    def rnd():
        state['seed'] = (state['seed'] * 9301 + 49297) % 233280
        return state['seed'] / 233280

    return rnd


def time_median(fn, warmup=WARMUP, runs=RUNS):
    for _ in range(warmup):
        fn()
    times = []
    result = None
    for _ in range(runs):
        t0 = time.perf_counter()
        result = fn()
        times.append((time.perf_counter() - t0) * 1000)
    return {
        'duration_ms': statistics.median(times),
        'min_ms': min(times),
        'runs': runs,
        'result': result,
    }


def generate_points_2d(n):
    rnd = make_random()
    return np.array([[rnd(), rnd()] for _ in range(n)])


def bench_rips_end_to_end(n_points, maxdim, thresh=2.0):
    points = generate_points_2d(n_points)
    t = time_median(lambda: ripser(points, maxdim=maxdim, thresh=thresh))
    n_pairs = sum(len(d) for d in t['result']['dgms'])
    return {
        'n_points': n_points,
        'maxdim': maxdim,
        'n_pairs': n_pairs,
        'duration_ms': t['duration_ms'],
        'min_ms': t['min_ms'],
        'runs': t['runs'],
    }


def main():
    results = {
        'metadata': {
            'package': f'ripser.py {RIPSER_VERSION}',
            'date': datetime.now(timezone.utc).isoformat(),
            'python': sys.version.split()[0],
            'numpy': np.__version__,
            'platform': platform.platform(),
            'cpus': multiprocessing.cpu_count(),
            'warmup': WARMUP,
            'runs': RUNS,
            'note': 'duration_ms is the median of measured runs; '
                    'datasets identical to benchmark_wasm.mjs (same LCG)',
        },
        'rips_end_to_end': [],
    }

    print('=' * 70)
    print(f'ripser.py {RIPSER_VERSION} benchmark | '
          f'warmup={WARMUP}, runs={RUNS}, reporting median')
    print('=' * 70)

    for maxdim in [1, 2]:
        print(f'\nRips end-to-end, maxdim={maxdim} (threshold 2.0)')
        print('-' * 70)
        for n in [10, 50, 100, 200]:
            r = bench_rips_end_to_end(n, maxdim)
            results['rips_end_to_end'].append(r)
            print(f'  {n:>4} points: {r["duration_ms"]:9.2f} ms | {r["n_pairs"]:>4} pairs')

    out = 'benchmark_results_ripser.json'
    with open(out, 'w') as f:
        json.dump(results, f, indent=2)
    print(f'\nResults saved to: {out}')


if __name__ == '__main__':
    main()
