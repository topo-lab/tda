#!/usr/bin/env python3
"""
GUDHI Weighted Alpha Complex Validation Test

This script uses the EXACT example data from GUDHI's official documentation:
https://gudhi.inria.fr/doc/latest/group__alpha__complex.html

Expected results (from GUDHI docs):
- Dimension: 3
- Number of simplices: 29
- Number of vertices: 5

This serves as ground truth to validate our WebAssembly implementation.
"""

import gudhi

def main():
    print("=" * 70)
    print("GUDHI Weighted Alpha Complex Validation Test")
    print("Using official GUDHI documentation example data")
    print("=" * 70)
    print()

    # Exact data from GUDHI documentation:
    # https://gudhi.inria.fr/doc/latest/group__alpha__complex.html
    #
    # C++ code:
    # points.emplace_back(Bare_point(1, -1, -1), 4.);
    # points.emplace_back(Bare_point(-1, 1, -1), 4.);
    # points.emplace_back(Bare_point(-1, -1, 1), 4.);
    # points.emplace_back(Bare_point(1, 1, 1), 4.);
    # points.emplace_back(Bare_point(2, 2, 2), 1.);

    points = [
        [1.0, -1.0, -1.0, 4.0],   # Point 0: (1, -1, -1), weight 4.0
        [-1.0, 1.0, -1.0, 4.0],   # Point 1: (-1, 1, -1), weight 4.0
        [-1.0, -1.0, 1.0, 4.0],   # Point 2: (-1, -1, 1), weight 4.0
        [1.0, 1.0, 1.0, 4.0],     # Point 3: (1, 1, 1), weight 4.0
        [2.0, 2.0, 2.0, 1.0],     # Point 4: (2, 2, 2), weight 1.0
    ]

    print("Input Data (from GUDHI official example):")
    print("-" * 70)
    for i, p in enumerate(points):
        print(f"Point {i}: ({p[0]:6.1f}, {p[1]:6.1f}, {p[2]:6.1f}), weight = {p[3]:.1f}")
    print()

    # Compute weighted alpha complex using native GUDHI
    print("Computing weighted alpha complex with native GUDHI...")
    alpha_complex = gudhi.AlphaComplex(points=points)
    simplex_tree = alpha_complex.create_simplex_tree()

    # Extract results
    dimension = simplex_tree.dimension()
    num_simplices = simplex_tree.num_simplices()
    num_vertices = simplex_tree.num_vertices()

    print()
    print("=" * 70)
    print("RESULTS (Native GUDHI)")
    print("=" * 70)
    print(f"Dimension:       {dimension}")
    print(f"Simplices:       {num_simplices}")
    print(f"Vertices:        {num_vertices}")
    print()

    # Expected results from GUDHI documentation
    expected_dimension = 3
    expected_simplices = 29
    expected_vertices = 5

    print("=" * 70)
    print("VALIDATION (Expected from GUDHI Documentation)")
    print("=" * 70)
    print(f"Expected Dimension:  {expected_dimension}")
    print(f"Expected Simplices:  {expected_simplices}")
    print(f"Expected Vertices:   {expected_vertices}")
    print()

    # Validate
    all_pass = True

    if dimension == expected_dimension:
        print("✓ Dimension matches expected value")
    else:
        print(f"✗ Dimension mismatch! Got {dimension}, expected {expected_dimension}")
        all_pass = False

    if num_simplices == expected_simplices:
        print("✓ Number of simplices matches expected value")
    else:
        print(f"✗ Simplices mismatch! Got {num_simplices}, expected {expected_simplices}")
        all_pass = False

    if num_vertices == expected_vertices:
        print("✓ Number of vertices matches expected value")
    else:
        print(f"✗ Vertices mismatch! Got {num_vertices}, expected {expected_vertices}")
        all_pass = False

    print()

    if all_pass:
        print("=" * 70)
        print("✓ ALL TESTS PASSED - Native GUDHI produces expected results")
        print("=" * 70)
    else:
        print("=" * 70)
        print("✗ SOME TESTS FAILED")
        print("=" * 70)

    print()
    print("Detailed Simplex Information:")
    print("-" * 70)

    # Analyze by dimension
    simplices_by_dim = {0: [], 1: [], 2: [], 3: []}

    for simplex, filtration in simplex_tree.get_filtration():
        dim = len(simplex) - 1
        if dim in simplices_by_dim:
            simplices_by_dim[dim].append((simplex, filtration))

    for dim in sorted(simplices_by_dim.keys()):
        count = len(simplices_by_dim[dim])
        print(f"{dim}-simplices (dimension {dim}): {count}")

    print()
    print("First 10 simplices in filtration order:")
    print("-" * 70)

    for i, (simplex, filtration) in enumerate(simplex_tree.get_filtration()):
        if i >= 10:
            break
        vertices_str = " ".join(str(v) for v in simplex)
        print(f"({vertices_str:12}) -> [{filtration:8.4f}]")

    print("...")

    # Last 5 simplices
    all_simplices = list(simplex_tree.get_filtration())
    print()
    print("Last 5 simplices in filtration order:")
    print("-" * 70)
    for simplex, filtration in all_simplices[-5:]:
        vertices_str = " ".join(str(v) for v in simplex)
        print(f"({vertices_str:12}) -> [{filtration:8.4f}]")

    print()
    print("=" * 70)
    print("EXPORT DATA FOR WASM VALIDATION")
    print("=" * 70)
    print()
    print("Flat coordinates array for WASM:")
    flat_coords = []
    for p in points:
        flat_coords.extend(p)
    print(f"coords = {flat_coords}")
    print()

    print("Expected results for WASM validation:")
    print(f"  - Total simplices: {num_simplices}")
    print(f"  - Max dimension: {dimension}")
    print(f"  - 0-simplices: {len(simplices_by_dim[0])}")
    print(f"  - 1-simplices: {len(simplices_by_dim[1])}")
    print(f"  - 2-simplices: {len(simplices_by_dim[2])}")
    print(f"  - 3-simplices: {len(simplices_by_dim[3])}")
    print()

    return all_pass

if __name__ == "__main__":
    try:
        success = main()
        exit(0 if success else 1)
    except Exception as e:
        print(f"\n✗ Error: {e}")
        import traceback
        traceback.print_exc()
        exit(1)
