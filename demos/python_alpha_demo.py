#!/usr/bin/env python3
"""
Python Demo: GUDHI Weighted Alpha Complex

This script demonstrates how to use GUDHI's Alpha_complex class
to compute a weighted alpha complex from 3D points with weights.

Requirements:
    pip install gudhi matplotlib numpy
"""

import numpy as np
import gudhi
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D

def create_sample_points():
    """Create sample 3D points with weights for demonstration."""
    # Create a cube with some additional points
    points = [
        [1, -1, -1, 4.0],   # Point 0
        [-1, 1, -1, 4.0],   # Point 1
        [-1, -1, 1, 4.0],   # Point 2
        [1, 1, 1, 4.0],     # Point 3
        [2, 2, 2, 1.0],     # Point 4 (different weight)
        [0, 0, 0, 2.0],     # Point 5 (center point)
    ]

    # Convert to numpy array for easier manipulation
    points_array = np.array(points)
    return points_array

def compute_weighted_alpha_complex(points):
    """Compute weighted alpha complex using GUDHI."""
    print("Computing weighted alpha complex...")

    # Create alpha complex from weighted points
    # Format: each point is [x, y, z, weight]
    alpha_complex = gudhi.AlphaComplex(points.tolist())

    # Create simplex tree
    simplex_tree = gudhi.SimplexTree()
    alpha_complex.create_complex(simplex_tree)

    return simplex_tree

def analyze_simplices(simplex_tree):
    """Analyze and display information about the simplices."""
    print("
Analyzing simplices...")
    print(f"Total number of simplices: {simplex_tree.num_simplices()}")
    print(f"Total number of vertices: {simplex_tree.num_vertices()}")
    print(f"Dimension: {simplex_tree.dimension()}")

    # Group simplices by dimension
    simplices_by_dim = {}

    for simplex_info in simplex_tree.get_filtration():
        simplex, filtration = simplex_info
        dim = len(simplex) - 1  # Dimension is number of vertices - 1

        if dim not in simplices_by_dim:
            simplices_by_dim[dim] = []
        simplices_by_dim[dim].append((simplex, filtration))

    print("\nSimplices by dimension:")
    for dim in sorted(simplices_by_dim.keys()):
        simplices = simplices_by_dim[dim]
        print(f"  {dim}-simplices: {len(simplices)}")

        # Show first few simplices of each dimension
        print(f"    First few {dim}-simplices:")
        for i, (simplex, filtration) in enumerate(simplices[:3]):
            print(f"      {simplex} (filtration: {filtration:.4f})")
        if len(simplices) > 3:
            print(f"      ... and {len(simplices) - 3} more")

    return simplices_by_dim

def visualize_points(points):
    """Create a 3D visualization of the input points."""
    fig = plt.figure(figsize=(12, 5))

    # 3D scatter plot of points
    ax1 = fig.add_subplot(121, projection='3d')

    # Extract coordinates and weights
    coords = points[:, :3]
    weights = points[:, 3]

    # Color points by weight
    scatter = ax1.scatter(coords[:, 0], coords[:, 1], coords[:, 2],
                         c=weights, cmap='viridis', s=100, alpha=0.8)

    ax1.set_xlabel('X')
    ax1.set_ylabel('Y')
    ax1.set_zlabel('Z')
    ax1.set_title('Input Points (colored by weight)')

    # Add colorbar
    cbar = plt.colorbar(scatter, ax=ax1, shrink=0.8)
    cbar.set_label('Weight')

    # 2D projection showing weights
    ax2 = fig.add_subplot(122)
    scatter2d = ax2.scatter(coords[:, 0], coords[:, 1], c=weights,
                           cmap='viridis', s=100, alpha=0.8)
    ax2.set_xlabel('X')
    ax2.set_ylabel('Y')
    ax2.set_title('Top view (X-Y plane)')

    # Add colorbar for 2D plot too
    cbar2 = plt.colorbar(scatter2d, ax=ax2, shrink=0.8)
    cbar2.set_label('Weight')

    plt.tight_layout()
    plt.savefig('alpha_complex_points.png', dpi=150, bbox_inches='tight')
    print("Saved point visualization to: alpha_complex_points.png")
    plt.show()

def main():
    """Main demonstration function."""
    print("=== GUDHI Weighted Alpha Complex Demo ===\n")

    # Create sample points
    points = create_sample_points()
    print(f"Created {len(points)} points with weights:")
    for i, point in enumerate(points):
        print(f"  Point {i}: ({point[0]:.1f}, {point[1]:.1f}, {point[2]:.1f}) weight: {point[3]:.1f}")

    # Compute alpha complex
    simplex_tree = compute_weighted_alpha_complex(points)

    # Analyze results
    simplices_by_dim = analyze_simplices(simplex_tree)

    # Visualize points
    print("\nCreating visualization...")
    visualize_points(points)

    # Show some specific filtration values
    print("\n=== Filtration Value Analysis ===")
    print("First 10 simplices by filtration value:")

    filtration_list = list(simplex_tree.get_filtration())
    for i, (simplex, filtration) in enumerate(filtration_list[:10]):
        dim = len(simplex) - 1
        print(f"  {i+1:2d}. {dim:1d}-simplex {simplex}: {filtration:.4f}")

    print(f"\nTotal simplices in filtration: {len(filtration_list)}")
    print("Demo completed!")

if __name__ == "__main__":
    main()

