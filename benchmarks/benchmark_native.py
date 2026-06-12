"""
Native Python GUDHI benchmark — comparison counterpart to benchmark_wasm.mjs.

Datasets are IDENTICAL to the wasm benchmark: the same LCG (seed 42,
x -> (9301x + 49297) mod 233280, fresh generator per dataset) so both
sides operate on bit-identical inputs. Methodology matches too: WARMUP
unmeasured iterations, then RUNS measured, reporting the median.

Timing-semantics asymmetries (documented, all favoring native GUDHI):
- wasm timings include JS<->WASM input/output conversion on every call;
  native timings call the C++ bindings on pre-built numpy arrays.
- 'persistence' and 'betti_curve' time computation on a pre-built
  simplex tree natively, while wasm rebuilds the tree from the simplex
  list inside the timed call.
Where wasm wins despite this, the result is conservative.

Run: python3 benchmark_native.py  (writes benchmark_results_native.json)
"""

import json
import multiprocessing
import platform
import statistics
import sys
import time
from datetime import datetime, timezone

import numpy as np
import gudhi
from gudhi import AlphaComplex, CubicalComplex, RipsComplex, SimplexTree
from gudhi import bottleneck_distance
from gudhi.representations import Landscape, PersistenceImage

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


def generate_points_3d(n):
    rnd = make_random()
    return np.array([[rnd(), rnd(), rnd()] for _ in range(n)])


def generate_image_2d(size):
    rnd = make_random()
    return np.array([rnd() for _ in range(size * size)])


def generate_diagram_pair(n_pairs):
    rnd = make_random()
    diag1, diag2 = [], []
    for _ in range(n_pairs):
        death1 = rnd() * 0.5 + 0.5
        diag1.append([0.0, death1])
        diag2.append([0.0, death1 + rnd() * 0.1 - 0.05])
    return np.array(diag1), np.array(diag2)


def generate_diagram(n_pairs):
    rnd = make_random()
    diagram = []
    for _ in range(n_pairs):
        birth = rnd()
        diagram.append([birth, birth + rnd() * 0.5])
    return np.array(diagram)


def build_rips_tree(points, max_edge_length=2.0, max_dimension=2):
    rips = RipsComplex(points=points, max_edge_length=max_edge_length)
    return rips.create_simplex_tree(max_dimension=max_dimension)


def bench_rips_complex(n_points, max_edge_length=2.0):
    points = generate_points_2d(n_points)
    t = time_median(lambda: build_rips_tree(points, max_edge_length))
    return {
        'n_points': n_points,
        'n_simplices': t['result'].num_simplices(),
        'duration_ms': t['duration_ms'],
        'min_ms': t['min_ms'],
        'runs': t['runs'],
        'throughput_points_per_sec': n_points / t['duration_ms'] * 1000,
    }


def bench_alpha_complex(n_points):
    points = generate_points_3d(n_points)

    def run():
        return AlphaComplex(points=points).create_simplex_tree()

    t = time_median(run)
    return {
        'n_points': n_points,
        'n_simplices': t['result'].num_simplices(),
        'duration_ms': t['duration_ms'],
        'min_ms': t['min_ms'],
        'runs': t['runs'],
        'throughput_points_per_sec': n_points / t['duration_ms'] * 1000,
    }


def bench_cubical_complex(image_size):
    # Construction + persistence, matching wasm computeCubicalComplex2D
    image = generate_image_2d(image_size)
    n_cells = image_size * image_size

    def run():
        cubical = CubicalComplex(dimensions=[image_size, image_size],
                                 top_dimensional_cells=image)
        cubical.compute_persistence()
        return cubical

    t = time_median(run)
    return {
        'image_size': f'{image_size}x{image_size}',
        'n_cells': n_cells,
        'duration_ms': t['duration_ms'],
        'min_ms': t['min_ms'],
        'runs': t['runs'],
        'throughput_cells_per_sec': n_cells / t['duration_ms'] * 1000,
    }


def bench_persistence(n_points):
    # Tree pre-built outside the timer (favors native; wasm rebuilds inside)
    points = generate_points_2d(n_points)
    tree = build_rips_tree(points)

    def run():
        tree.compute_persistence(persistence_dim_max=True)
        return tree.persistence_pairs()

    t = time_median(run)
    return {
        'n_points': n_points,
        'n_simplices': tree.num_simplices(),
        'n_pairs': len(t['result']),
        'duration_ms': t['duration_ms'],
        'min_ms': t['min_ms'],
        'runs': t['runs'],
    }


def bench_rips_end_to_end(n_points, max_edge_length=2.0):
    # Point cloud -> persistence diagram, everything inside the timer.
    # This is the cross-package task (also run by ripser.py).
    points = generate_points_2d(n_points)

    def run():
        tree = build_rips_tree(points, max_edge_length)
        tree.compute_persistence(persistence_dim_max=True)
        return tree

    t = time_median(run)
    tree = t['result']
    return {
        'n_points': n_points,
        'n_simplices': tree.num_simplices(),
        'duration_ms': t['duration_ms'],
        'min_ms': t['min_ms'],
        'runs': t['runs'],
    }


def bench_bottleneck(n_pairs):
    diag1, diag2 = generate_diagram_pair(n_pairs)
    t = time_median(lambda: bottleneck_distance(diag1, diag2))
    return {
        'n_pairs': n_pairs,
        'distance': t['result'],
        'duration_ms': t['duration_ms'],
        'min_ms': t['min_ms'],
        'runs': t['runs'],
    }


def bench_wasserstein(n_pairs, q=2):
    # Exact optimal transport (POT) — wasm uses a greedy approximation,
    # so this section is recorded but NOT comparable.
    try:
        from gudhi.wasserstein import wasserstein_distance
    except ImportError:
        return None
    diag1, diag2 = generate_diagram_pair(n_pairs)
    t = time_median(lambda: wasserstein_distance(diag1, diag2, order=q))
    return {
        'n_pairs': n_pairs,
        'q': q,
        'distance': t['result'],
        'duration_ms': t['duration_ms'],
        'min_ms': t['min_ms'],
        'runs': t['runs'],
    }


def bench_betti_curve(n_points):
    # Tree pre-built outside the timer (favors native; wasm rebuilds inside)
    points = generate_points_2d(n_points)
    tree = build_rips_tree(points)
    filtration_values = [0, 0.5, 1.0, 1.5, 2.0]

    def run():
        tree.compute_persistence(persistence_dim_max=True)
        return [tree.persistent_betti_numbers(f, f) for f in filtration_values]

    t = time_median(run)
    return {
        'n_points': n_points,
        'n_filtration_values': len(filtration_values),
        'duration_ms': t['duration_ms'],
        'min_ms': t['min_ms'],
        'runs': t['runs'],
    }


def bench_persistence_landscape(n_pairs):
    diagram = generate_diagram(n_pairs)
    landscape = Landscape(num_landscapes=1, resolution=100, sample_range=[0.0, 0.99])
    t = time_median(lambda: landscape.fit_transform([diagram]))
    return {
        'n_pairs': n_pairs,
        'n_eval_points': 100,
        'duration_ms': t['duration_ms'],
        'min_ms': t['min_ms'],
        'runs': t['runs'],
    }


def bench_persistence_image(n_pairs):
    diagram = generate_diagram(n_pairs)
    pi = PersistenceImage(bandwidth=0.1, resolution=[20, 20])
    t = time_median(lambda: pi.fit_transform([diagram]))
    return {
        'n_pairs': n_pairs,
        'resolution': '20x20',
        'duration_ms': t['duration_ms'],
        'min_ms': t['min_ms'],
        'runs': t['runs'],
    }


def main():
    results = {
        'metadata': {
            'package': f'gudhi {gudhi.__version__} (native Python)',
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
        'rips_complex': [],
        'alpha_complex': [],
        'cubical_complex': [],
        'persistence': [],
        'rips_end_to_end': [],
        'bottleneck': [],
        'wasserstein': [],
        'betti_curve': [],
        'persistence_landscape': [],
        'persistence_image': [],
    }

    print('=' * 70)
    print(f'Native GUDHI {gudhi.__version__} benchmark | '
          f'warmup={WARMUP}, runs={RUNS}, reporting median')
    print('=' * 70)

    sections = [
        ('rips_complex', '1. Rips Complex Construction', bench_rips_complex,
         [10, 50, 100, 200]),
        ('alpha_complex', '2. Alpha Complex (3D)', bench_alpha_complex,
         [10, 50, 100, 200, 500]),
        ('cubical_complex', '3. Cubical Complex + persistence', bench_cubical_complex,
         [10, 20, 50, 100]),
        ('persistence', '4. Persistence (pre-built complex)', bench_persistence,
         [10, 50, 100, 200]),
        ('rips_end_to_end', '5. Rips end-to-end (points -> diagram)', bench_rips_end_to_end,
         [10, 50, 100, 200]),
        ('bottleneck', '6. Bottleneck Distance', bench_bottleneck,
         [10, 50, 100, 200, 500]),
        ('wasserstein', '7. Wasserstein (exact OT; NOT comparable to wasm greedy)',
         bench_wasserstein, [10, 50, 100, 200, 500]),
        ('betti_curve', '8. Betti curve (5 filtration values)', bench_betti_curve,
         [10, 50, 100, 200]),
        ('persistence_landscape', '9. Persistence Landscape', bench_persistence_landscape,
         [10, 50, 100, 200, 500]),
        ('persistence_image', '10. Persistence Image (20x20)', bench_persistence_image,
         [10, 50, 100, 200, 500]),
    ]

    for key, title, fn, sizes in sections:
        print(f'\n{title}')
        print('-' * 70)
        for n in sizes:
            r = fn(n)
            if r is None:
                print('  skipped (dependency missing)')
                break
            results[key].append(r)
            size_label = r.get('image_size') or r.get('n_points') or r.get('n_pairs')
            print(f'  {str(size_label):>8}: {r["duration_ms"]:9.2f} ms')

    out = 'benchmark_results_native.json'
    with open(out, 'w') as f:
        json.dump(results, f, indent=2)
    print(f'\nResults saved to: {out}')


if __name__ == '__main__':
    main()
