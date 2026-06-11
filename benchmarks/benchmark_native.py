"""
Performance Benchmark Suite for tda-wasm (native Python GUDHI side)
Compares WebAssembly performance against native Python GUDHI
"""

import numpy as np
import time
import json
from gudhi import RipsComplex, AlphaComplex, CubicalComplex
from gudhi.representations import PersistenceImage, Landscape, BettiCurve
import gudhi.bottleneck as bottleneck
import gudhi.wasserstein as wasserstein

class PerformanceBenchmark:
    """Benchmark GUDHI operations with different dataset sizes"""

    def __init__(self):
        self.results = {
            'rips_complex': [],
            'alpha_complex': [],
            'cubical_complex': [],
            'persistence': [],
            'bottleneck': [],
            'wasserstein': [],
            'betti_curve': [],
            'persistence_landscape': [],
            'persistence_image': []
        }

    def generate_points_2d(self, n):
        """Generate n random 2D points"""
        np.random.seed(42)
        return np.random.rand(n, 2)

    def generate_points_3d(self, n):
        """Generate n random 3D points"""
        np.random.seed(42)
        return np.random.rand(n, 3)

    def generate_image_2d(self, size):
        """Generate size x size random grayscale image"""
        np.random.seed(42)
        return np.random.rand(size, size)

    def benchmark_rips_complex(self, n_points, max_edge_length=2.0):
        """Benchmark Rips complex construction"""
        points = self.generate_points_2d(n_points)

        start = time.perf_counter()
        rips = RipsComplex(points=points, max_edge_length=max_edge_length)
        simplex_tree = rips.create_simplex_tree(max_dimension=2)
        duration = time.perf_counter() - start

        n_simplices = simplex_tree.num_simplices()

        return {
            'n_points': n_points,
            'n_simplices': n_simplices,
            'duration_ms': duration * 1000,
            'throughput_points_per_sec': n_points / duration
        }

    def benchmark_alpha_complex(self, n_points):
        """Benchmark Alpha complex construction"""
        points = self.generate_points_3d(n_points)

        start = time.perf_counter()
        alpha = AlphaComplex(points=points)
        simplex_tree = alpha.create_simplex_tree()
        duration = time.perf_counter() - start

        n_simplices = simplex_tree.num_simplices()

        return {
            'n_points': n_points,
            'n_simplices': n_simplices,
            'duration_ms': duration * 1000,
            'throughput_points_per_sec': n_points / duration
        }

    def benchmark_cubical_complex(self, image_size):
        """Benchmark Cubical complex construction"""
        image = self.generate_image_2d(image_size)

        start = time.perf_counter()
        cubical = CubicalComplex(dimensions=image.shape, top_dimensional_cells=image.flatten())
        cubical.compute_persistence()
        duration = time.perf_counter() - start

        n_cells = image_size * image_size

        return {
            'image_size': f'{image_size}x{image_size}',
            'n_cells': n_cells,
            'duration_ms': duration * 1000,
            'throughput_cells_per_sec': n_cells / duration
        }

    def benchmark_persistence(self, n_points):
        """Benchmark persistence computation"""
        points = self.generate_points_2d(n_points)
        rips = RipsComplex(points=points, max_edge_length=2.0)
        simplex_tree = rips.create_simplex_tree(max_dimension=2)

        start = time.perf_counter()
        simplex_tree.compute_persistence()
        duration = time.perf_counter() - start

        persistence_pairs = simplex_tree.persistence()

        return {
            'n_points': n_points,
            'n_simplices': simplex_tree.num_simplices(),
            'n_pairs': len(persistence_pairs),
            'duration_ms': duration * 1000
        }

    def benchmark_bottleneck(self, n_pairs):
        """Benchmark bottleneck distance computation"""
        # Generate two similar diagrams
        np.random.seed(42)
        diag1 = [(0, np.random.rand() * 0.5 + 0.5) for _ in range(n_pairs)]
        diag2 = [(0, b + np.random.rand() * 0.1 - 0.05) for _, b in diag1]

        start = time.perf_counter()
        distance = bottleneck.bottleneck_distance(diag1, diag2)
        duration = time.perf_counter() - start

        return {
            'n_pairs': n_pairs,
            'distance': distance,
            'duration_ms': duration * 1000
        }

    def benchmark_wasserstein(self, n_pairs, q=2):
        """Benchmark Wasserstein distance computation"""
        # Generate two similar diagrams
        np.random.seed(42)
        diag1 = [(0, np.random.rand() * 0.5 + 0.5) for _ in range(n_pairs)]
        diag2 = [(0, b + np.random.rand() * 0.1 - 0.05) for _, b in diag1]

        start = time.perf_counter()
        distance = wasserstein.wasserstein_distance(diag1, diag2, order=q)
        duration = time.perf_counter() - start

        return {
            'n_pairs': n_pairs,
            'q': q,
            'distance': distance,
            'duration_ms': duration * 1000
        }

    def benchmark_persistence_image(self, n_pairs):
        """Benchmark persistence image computation"""
        # Generate diagram
        np.random.seed(42)
        diagram = [(np.random.rand(), np.random.rand() * 0.5 + 0.5) for _ in range(n_pairs)]

        pi = PersistenceImage(resolution=[20, 20], bandwidth=0.1)

        start = time.perf_counter()
        image = pi.fit_transform([diagram])
        duration = time.perf_counter() - start

        return {
            'n_pairs': n_pairs,
            'resolution': '20x20',
            'duration_ms': duration * 1000,
            'image_shape': image.shape
        }

    def run_all_benchmarks(self):
        """Run complete benchmark suite"""
        print("=" * 70)
        print("GUDHI Native Python Performance Benchmark")
        print("=" * 70)

        # Rips Complex - various sizes
        print("\n1. Rips Complex Construction")
        print("-" * 70)
        for n in [10, 50, 100, 200, 500]:
            result = self.benchmark_rips_complex(n)
            self.results['rips_complex'].append(result)
            print(f"  {n:4d} points: {result['duration_ms']:8.2f} ms | "
                  f"{result['n_simplices']:6d} simplices | "
                  f"{result['throughput_points_per_sec']:8.0f} pts/sec")

        # Alpha Complex
        print("\n2. Alpha Complex Construction")
        print("-" * 70)
        for n in [10, 50, 100, 200, 500]:
            result = self.benchmark_alpha_complex(n)
            self.results['alpha_complex'].append(result)
            print(f"  {n:4d} points: {result['duration_ms']:8.2f} ms | "
                  f"{result['n_simplices']:6d} simplices | "
                  f"{result['throughput_points_per_sec']:8.0f} pts/sec")

        # Cubical Complex
        print("\n3. Cubical Complex (2D Images)")
        print("-" * 70)
        for size in [10, 20, 50, 100]:
            result = self.benchmark_cubical_complex(size)
            self.results['cubical_complex'].append(result)
            print(f"  {result['image_size']:8s}: {result['duration_ms']:8.2f} ms | "
                  f"{result['n_cells']:6d} cells | "
                  f"{result['throughput_cells_per_sec']:10.0f} cells/sec")

        # Persistence Computation
        print("\n4. Persistent Homology Computation")
        print("-" * 70)
        for n in [10, 50, 100, 200]:
            result = self.benchmark_persistence(n)
            self.results['persistence'].append(result)
            print(f"  {n:4d} points: {result['duration_ms']:8.2f} ms | "
                  f"{result['n_simplices']:6d} simplices | "
                  f"{result['n_pairs']:4d} pairs")

        # Bottleneck Distance
        print("\n5. Bottleneck Distance")
        print("-" * 70)
        for n in [10, 50, 100, 200, 500]:
            result = self.benchmark_bottleneck(n)
            self.results['bottleneck'].append(result)
            print(f"  {n:4d} pairs: {result['duration_ms']:8.2f} ms | "
                  f"distance = {result['distance']:.6f}")

        # Wasserstein Distance
        print("\n6. Wasserstein Distance (q=2)")
        print("-" * 70)
        for n in [10, 50, 100, 200, 500]:
            result = self.benchmark_wasserstein(n, q=2)
            self.results['wasserstein'].append(result)
            print(f"  {n:4d} pairs: {result['duration_ms']:8.2f} ms | "
                  f"distance = {result['distance']:.6f}")

        # Persistence Image
        print("\n7. Persistence Image (20x20)")
        print("-" * 70)
        for n in [10, 50, 100, 200, 500]:
            result = self.benchmark_persistence_image(n)
            self.results['persistence_image'].append(result)
            print(f"  {n:4d} pairs: {result['duration_ms']:8.2f} ms")

        print("\n" + "=" * 70)

        # Save results to JSON
        with open('benchmark_results_native.json', 'w') as f:
            json.dump(self.results, f, indent=2)

        print("\nResults saved to: benchmark_results_native.json")

        return self.results

if __name__ == '__main__':
    benchmark = PerformanceBenchmark()
    results = benchmark.run_all_benchmarks()
