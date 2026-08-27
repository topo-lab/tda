#!/usr/bin/env python3
"""
Generate Ground Truth Test Data using Python GUDHI

This script generates expected outputs for all GUDHI-WASM tests.
Run this to create reference data for TDD validation.

Usage:
    python3 test/generate_ground_truth.py > test/ground_truth.json
"""

import json
import gudhi
import numpy as np

def generate_alpha_complex_truth():
    """Generate ground truth for weighted 3D alpha complex.

    GUDHI Python treats each inner list as a Euclidean point. Passing
    [x, y, z, weight] without the weights= argument builds an *unweighted
    4D* complex. Weighted 3D requires 3D points plus a separate weights list.
    """
    print("Generating weighted 3D alpha complex ground truth...", file=__import__('sys').stderr)

    # Standard 5-point GUDHI weighted alpha example (C++ docs)
    points = [
        [1.0, -1.0, -1.0],
        [-1.0, 1.0, -1.0],
        [-1.0, -1.0, 1.0],
        [1.0, 1.0, 1.0],
        [2.0, 2.0, 2.0],
    ]
    weights = [4.0, 4.0, 4.0, 4.0, 1.0]

    alpha_complex = gudhi.AlphaComplex(points=points, weights=weights)
    simplex_tree = alpha_complex.create_simplex_tree()

    # Extract simplices
    simplices = []
    for simplex, filtration in simplex_tree.get_filtration():
        simplices.append({
            'vertices': list(simplex),
            'filtration': filtration
        })

    # Compute persistence (persistence_dim_max=True to match the wasm
    # library, which includes the complex's top dimension — issues #2/#3)
    simplex_tree.compute_persistence(persistence_dim_max=True)
    persistence_pairs = []

    for dim in range(simplex_tree.dimension() + 1):
        pairs = simplex_tree.persistence_intervals_in_dimension(dim)
        for birth, death in pairs:
            persistence_pairs.append({
                'dimension': dim,
                'birth': birth if birth != float('inf') else None,
                'death': death if death != float('inf') else None
            })

    # Betti numbers at different filtrations
    betti_numbers = {}
    for filt in [-4.0, -2.0, -1.0, 0.0, 1.0, 12.0]:
        betti = simplex_tree.persistent_betti_numbers(filt, filt)
        betti_numbers[str(filt)] = betti

    return {
        'points': points,
        'weights': weights,
        'simplices': simplices,
        'persistence': persistence_pairs,
        'betti_numbers': betti_numbers,
        'dimension': simplex_tree.dimension(),
        'num_simplices': simplex_tree.num_simplices(),
        'num_vertices': simplex_tree.num_vertices()
    }

def generate_rips_complex_truth():
    """Generate ground truth for Rips complex"""
    print("Generating Rips complex ground truth...", file=__import__('sys').stderr)

    # Simple square
    points = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]]

    results = {}

    for threshold in [0.5, 1.0, 1.5, 2.0]:
        rips = gudhi.RipsComplex(points=points, max_edge_length=threshold)
        simplex_tree = rips.create_simplex_tree(max_dimension=3)

        simplices = []
        for simplex, filtration in simplex_tree.get_filtration():
            simplices.append({
                'vertices': list(simplex),
                'filtration': filtration
            })

        # Compute persistence (persistence_dim_max=True, see above)
        simplex_tree.compute_persistence(persistence_dim_max=True)
        persistence_pairs = []

        for dim in range(simplex_tree.dimension() + 1):
            pairs = simplex_tree.persistence_intervals_in_dimension(dim)
            for birth, death in pairs:
                persistence_pairs.append({
                    'dimension': dim,
                    'birth': birth if birth != float('inf') else None,
                    'death': death if death != float('inf') else None
                })

        results[str(threshold)] = {
            'simplices': simplices,
            'persistence': persistence_pairs,
            'dimension': simplex_tree.dimension(),
            'num_simplices': simplex_tree.num_simplices()
        }

    return {
        'points': points,
        'thresholds': results
    }

def generate_bottleneck_distance_truth():
    """Generate ground truth for bottleneck distance"""
    print("Generating bottleneck distance ground truth...", file=__import__('sys').stderr)

    # Two simple diagrams
    diagram_a = [(0, 1.0), (0.5, 2.0), (1.0, 1.5)]
    diagram_b = [(0, 1.1), (0.6, 2.1), (0.9, 1.4)]

    # Compute bottleneck distance using GUDHI
    distance = gudhi.bottleneck_distance(diagram_a, diagram_b)

    return {
        'diagram_a': [{'birth': b, 'death': d} for b, d in diagram_a],
        'diagram_b': [{'birth': b, 'death': d} for b, d in diagram_b],
        'bottleneck_distance': distance
    }

def generate_zigzag_persistence_truth():
    """Generate insert-only ground truth for the zigzag API.

    Standard SimplexTree persistence (inserts only). Not GUDHI
    zigzag_persistence and not a true zigzag with deletions.
    """
    print("Generating insert-only zigzag-API ground truth...", file=__import__('sys').stderr)

    from gudhi import SimplexTree

    # Insert-only triangle: vertices, edges, then the 2-simplex. No removals.
    zz = gudhi.SimplexTree()

    # Build up a triangle
    zz.insert([0], 0.0)
    zz.insert([1], 0.1)
    zz.insert([2], 0.2)
    zz.insert([0, 1], 0.3)
    zz.insert([1, 2], 0.4)
    zz.insert([0, 2], 0.5)  # This completes the loop
    zz.insert([0, 1, 2], 0.6)  # This kills the loop

    zz.compute_persistence()

    persistence_pairs = []
    for dim in range(zz.dimension() + 1):
        pairs = zz.persistence_intervals_in_dimension(dim)
        for birth, death in pairs:
            persistence_pairs.append({
                'dimension': dim,
                'birth': birth if birth != float('inf') else None,
                'death': death if death != float('inf') else None
            })

    # Note: For true zigzag persistence with removals, we need to use
    # gudhi.zigzag_persistence which is available in newer versions.
    # For now, we document the expected behavior based on GUDHI docs.

    # Filtered zigzag example operations for documentation:
    # The WASM implementation should produce equivalent results when
    # the same sequence of operations is applied.
    zigzag_operations = [
        {'op_type': 0, 'cell_id': 0, 'boundary': [], 'dimension': 0, 'filtration': 0.0},
        {'op_type': 0, 'cell_id': 1, 'boundary': [], 'dimension': 0, 'filtration': 0.1},
        {'op_type': 0, 'cell_id': 2, 'boundary': [], 'dimension': 0, 'filtration': 0.2},
        {'op_type': 0, 'cell_id': 3, 'boundary': [0, 1], 'dimension': 1, 'filtration': 0.3},
        {'op_type': 0, 'cell_id': 4, 'boundary': [1, 2], 'dimension': 1, 'filtration': 0.4},
        {'op_type': 0, 'cell_id': 5, 'boundary': [0, 2], 'dimension': 1, 'filtration': 0.5},
        {'op_type': 0, 'cell_id': 6, 'boundary': [3, 4, 5], 'dimension': 2, 'filtration': 0.6},
    ]

    return {
        'simplex_tree_persistence': persistence_pairs,
        'operations': zigzag_operations,
        'expected_h0_count': 1,  # One connected component survives
        'expected_h1_born': 0.5,  # Loop born when e02 is added
        'expected_h1_death': 0.6,  # Loop dies when triangle is filled
        'description': 'Insert-only triangle construction (standard persistence via zigzag API; no removals)'
    }

def generate_all_ground_truth():
    """Generate all ground truth data"""
    print("=" * 70, file=__import__('sys').stderr)
    print("Generating Ground Truth Test Data", file=__import__('sys').stderr)
    print("=" * 70, file=__import__('sys').stderr)

    data = {
        'alpha_complex': generate_alpha_complex_truth(),
        'rips_complex': generate_rips_complex_truth(),
        'bottleneck': generate_bottleneck_distance_truth(),
        'zigzag_persistence': generate_zigzag_persistence_truth(),
        'metadata': {
            'gudhi_version': gudhi.__version__,
            'generated_by': 'generate_ground_truth.py',
            'notes': 'alpha_complex is weighted 3D (points + weights), not 4D unweighted'
        }
    }

    print("\n✓ Ground truth generation complete!", file=__import__('sys').stderr)
    print("=" * 70, file=__import__('sys').stderr)

    return data

if __name__ == '__main__':
    try:
        truth = generate_all_ground_truth()
        print(json.dumps(truth, indent=2))
    except Exception as e:
        print(f"\n✗ Error generating ground truth: {e}", file=__import__('sys').stderr)
        import traceback
        traceback.print_exc()
        exit(1)
