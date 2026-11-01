"""
Compare WASM vs Native GUDHI Performance
Analyzes benchmark results and generates comparison report
"""

import json
import sys
from pathlib import Path

def load_results(native_file, wasm_file):
    """Load benchmark results from JSON files"""
    with open(native_file) as f:
        native = json.load(f)
    with open(wasm_file) as f:
        wasm = json.load(f)
    return native, wasm

def compare_operation(name, native_data, wasm_data, key='duration_ms'):
    """Compare a specific operation"""
    print(f"\n{name}")
    print("=" * 80)
    print(f"{'Size':<12} {'Native (ms)':<15} {'WASM (ms)':<15} {'Ratio':<12} {'Status':<20}")
    print("-" * 80)

    for native_point, wasm_point in zip(native_data, wasm_data):
        # Determine size identifier
        if 'n_points' in native_point:
            size = f"{native_point['n_points']} points"
        elif 'n_pairs' in native_point:
            size = f"{native_point['n_pairs']} pairs"
        elif 'image_size' in native_point:
            size = native_point['image_size']
        else:
            size = "unknown"

        native_time = native_point[key]
        wasm_time = wasm_point[key]
        ratio = wasm_time / native_time if native_time > 0 else float('inf')

        # Determine status
        if ratio < 1.0:
            status = f"✓ {(1/ratio):.1f}x FASTER"
        elif ratio < 2.0:
            status = f"≈ {ratio:.1f}x slower"
        elif ratio < 5.0:
            status = f"⚠ {ratio:.1f}x slower"
        else:
            status = f"✗ {ratio:.1f}x MUCH slower"

        print(f"{size:<12} {native_time:>12.2f}   {wasm_time:>12.2f}   {ratio:>10.2f}x  {status:<20}")

def calculate_average_ratio(native_data, wasm_data, key='duration_ms'):
    """Calculate average performance ratio"""
    ratios = []
    for native_point, wasm_point in zip(native_data, wasm_data):
        native_time = native_point[key]
        wasm_time = wasm_point[key]
        if native_time > 0:
            ratios.append(wasm_time / native_time)

    return sum(ratios) / len(ratios) if ratios else 0

def generate_summary(native_results, wasm_results):
    """Generate executive summary"""
    print("\n" + "=" * 80)
    print("EXECUTIVE SUMMARY")
    print("=" * 80)

    operations = [
        ('Rips Complex', 'rips_complex'),
        ('Alpha Complex', 'alpha_complex'),
        ('Cubical Complex', 'cubical_complex'),
        ('Persistence Computation', 'persistence'),
        ('Bottleneck Distance', 'bottleneck'),
        ('Wasserstein Distance', 'wasserstein'),
        ('Betti Curve', 'betti_curve'),
        ('Persistence Landscape', 'persistence_landscape'),
        ('Persistence Image', 'persistence_image')
    ]

    print(f"\n{'Operation':<30} {'Avg Ratio':<15} {'Performance':<30}")
    print("-" * 80)

    for name, key in operations:
        if key in native_results and key in wasm_results:
            if native_results[key] and wasm_results[key]:
                ratio = calculate_average_ratio(native_results[key], wasm_results[key])

                if ratio < 1.0:
                    perf = f"✓ {(1/ratio):.1f}x FASTER than native"
                elif ratio < 2.0:
                    perf = f"≈ Comparable to native"
                elif ratio < 5.0:
                    perf = f"⚠ {ratio:.1f}x slower than native"
                else:
                    perf = f"✗ {ratio:.1f}x MUCH slower"

                print(f"{name:<30} {ratio:>12.2f}x   {perf:<30}")

def generate_recommendations(native_results, wasm_results):
    """Generate performance recommendations"""
    print("\n" + "=" * 80)
    print("RECOMMENDATIONS")
    print("=" * 80)

    # Calculate ratios for different operations
    operations = {
        'rips_complex': 'Rips Complex',
        'cubical_complex': 'Cubical Complex',
        'persistence': 'Persistence',
        'bottleneck': 'Bottleneck Distance',
        'wasserstein': 'Wasserstein Distance',
        'persistence_image': 'Persistence Image'
    }

    print("\n1. Performance Optimization Opportunities:")
    print("-" * 80)

    for key, name in operations.items():
        if key in native_results and key in wasm_results:
            if native_results[key] and wasm_results[key]:
                ratio = calculate_average_ratio(native_results[key], wasm_results[key])
                if ratio > 3.0:
                    print(f"  • {name}: {ratio:.1f}x slower - Consider optimization")

    print("\n2. WASM Performance is Good For:")
    print("-" * 80)
    for key, name in operations.items():
        if key in native_results and key in wasm_results:
            if native_results[key] and wasm_results[key]:
                ratio = calculate_average_ratio(native_results[key], wasm_results[key])
                if ratio < 2.5:
                    print(f"  • {name}: Only {ratio:.1f}x slower - Suitable for web use")

    print("\n3. Best Use Cases for WASM:")
    print("-" * 80)
    print("  • Interactive visualization (no server round-trip)")
    print("  • Client-side data privacy (local computation)")
    print("  • Educational demos and tutorials")
    print("  • Small to medium datasets (< 1000 points)")
    print("  • Prototyping and exploration")

    print("\n4. When to Use Native GUDHI:")
    print("-" * 80)
    print("  • Large-scale batch processing")
    print("  • Datasets with > 5000 points")
    print("  • Research requiring exact arithmetic")
    print("  • Production ML pipelines with high throughput needs")

def main():
    """Main comparison function"""
    # Check if files exist
    native_file = Path('benchmarks/benchmark_results_native.json')
    wasm_file = Path('benchmarks/benchmark_results_wasm.json')

    if not native_file.exists():
        print("ERROR: Native benchmark results not found!")
        print(f"Please run: python benchmarks/benchmark_native.py")
        sys.exit(1)

    if not wasm_file.exists():
        print("ERROR: WASM benchmark results not found!")
        print(f"Please run: node benchmarks/benchmark_wasm.mjs")
        sys.exit(1)

    # Load results
    native_results, wasm_results = load_results(native_file, wasm_file)

    print("=" * 80)
    print("topolab TDA vs Native Python GUDHI Performance Comparison")
    print("=" * 80)

    # Compare each operation
    operations = [
        ('RIPS COMPLEX CONSTRUCTION', 'rips_complex', 'rips_complex'),
        ('CUBICAL COMPLEX CONSTRUCTION', 'cubical_complex', 'cubical_complex'),
        ('PERSISTENT HOMOLOGY COMPUTATION', 'persistence', 'persistence'),
        ('BOTTLENECK DISTANCE', 'bottleneck', 'bottleneck'),
        ('WASSERSTEIN DISTANCE', 'wasserstein', 'wasserstein'),
        ('BETTI CURVE', 'betti_curve', 'betti_curve'),
        ('PERSISTENCE LANDSCAPE', 'persistence_landscape', 'persistence_landscape'),
        ('PERSISTENCE IMAGE', 'persistence_image', 'persistence_image')
    ]

    for title, native_key, wasm_key in operations:
        if native_key in native_results and wasm_key in wasm_results:
            if native_results[native_key] and wasm_results[wasm_key]:
                compare_operation(title, native_results[native_key], wasm_results[wasm_key])

    # Generate summary
    generate_summary(native_results, wasm_results)

    # Generate recommendations
    generate_recommendations(native_results, wasm_results)

    print("\n" + "=" * 80)
    print("Comparison complete!")
    print("=" * 80 + "\n")

if __name__ == '__main__':
    main()
