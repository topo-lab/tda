/**
 * Tests for GudhiAlphaComplex wrapper class
 * Run with: node --test test/index.test.js
 */

import { describe, it, before } from 'node:test';
import assert from 'node:assert/strict';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import {
  GudhiAlphaComplex,
  computeAlphaComplex,
  computeAlphaComplexFromCoords
} from '../dist/index.js';

const __filename = fileURLToPath(import.meta.url);
const __dirname = path.dirname(__filename);

describe('GudhiAlphaComplex', () => {
  let alphaComplex;

  before(async () => {
    alphaComplex = new GudhiAlphaComplex();
    await alphaComplex.initialize({
      locateFile: (p) => path.resolve(__dirname, '../dist', p)
    });
  });

  describe('initialization', () => {
    it('should initialize successfully', async () => {
      const instance = new GudhiAlphaComplex();
      await instance.initialize({
        locateFile: (p) => path.resolve(__dirname, '../dist', p)
      });
      assert.equal(instance.isInitialized(), true);
    });

    it('should throw error if initialized twice', async () => {
      const instance = new GudhiAlphaComplex();
      await instance.initialize({
        locateFile: (p) => path.resolve(__dirname, '../dist', p)
      });
      await assert.rejects(
        instance.initialize(),
        /GudhiAlphaComplex is already initialized/
      );
    });

    it('should return correct info', () => {
      const info = alphaComplex.getInfo();
      assert.equal(info.initialized, true);
      assert.equal(info.module, 'GUDHI WebAssembly Alpha Complex');
    });
  });

  describe('computeWeightedAlphaComplex', () => {
    it('should compute alpha complex for simple tetrahedron', () => {
      const points = [
        { x: 1, y: -1, z: -1, weight: 4.0 },
        { x: -1, y: 1, z: -1, weight: 4.0 },
        { x: -1, y: -1, z: 1, weight: 4.0 },
        { x: 1, y: 1, z: 1, weight: 4.0 }
      ];

      const result = alphaComplex.computeWeightedAlphaComplex(points);

      assert.ok(result.simplices);
      assert.ok(Array.isArray(result.simplices));
      assert.ok(result.simplices.length > 0);
      assert.equal(result.vertices, 4);
      assert.ok(result.dimensionCounts);
    });

    it('should include 0-simplices (vertices)', () => {
      const points = [
        { x: 1, y: 0, z: 0, weight: 1.0 },
        { x: 0, y: 1, z: 0, weight: 1.0 },
        { x: 0, y: 0, z: 1, weight: 1.0 }
      ];

      const result = alphaComplex.computeWeightedAlphaComplex(points);

      assert.ok(result.dimensionCounts[0] >= 3);
    });

    it('should handle five points with varying weights', () => {
      const points = [
        { x: 1, y: -1, z: -1, weight: 4.0 },
        { x: -1, y: 1, z: -1, weight: 4.0 },
        { x: -1, y: -1, z: 1, weight: 4.0 },
        { x: 1, y: 1, z: 1, weight: 4.0 },
        { x: 2, y: 2, z: 2, weight: 1.0 }
      ];

      const result = alphaComplex.computeWeightedAlphaComplex(points);

      assert.equal(result.vertices, 5);
      assert.ok(result.simplices.length > 0);
    });

    it('should return simplices sorted by filtration value', () => {
      const points = [
        { x: 1, y: 0, z: 0, weight: 1.0 },
        { x: 0, y: 1, z: 0, weight: 1.0 },
        { x: 0, y: 0, z: 1, weight: 1.0 }
      ];

      const result = alphaComplex.computeWeightedAlphaComplex(points);

      for (let i = 1; i < result.simplices.length; i++) {
        assert.ok(
          result.simplices[i].filtration >= result.simplices[i - 1].filtration,
          'Simplices should be sorted by non-decreasing filtration value'
        );
      }
    });

    it('should throw error if not initialized', () => {
      const uninitializedInstance = new GudhiAlphaComplex();
      const points = [{ x: 0, y: 0, z: 0, weight: 1.0 }];

      assert.throws(
        () => uninitializedInstance.computeWeightedAlphaComplex(points),
        /GUDHI WebAssembly module is not initialized/
      );
    });
  });

  describe('computeWeightedAlphaComplexFromCoords', () => {
    it('should compute alpha complex from flat coordinates', () => {
      const coords = [
        1, -1, -1, 4.0,
        -1, 1, -1, 4.0,
        -1, -1, 1, 4.0,
        1, 1, 1, 4.0
      ];

      const result = alphaComplex.computeWeightedAlphaComplexFromCoords(coords);

      assert.ok(result.simplices);
      assert.ok(result.simplices.length > 0);
      assert.equal(result.vertices, 4);
    });

    it('should reject invalid coordinate array', () => {
      const coords = [1, 2, 3]; // Not divisible by 4

      assert.throws(
        () => alphaComplex.computeWeightedAlphaComplexFromCoords(coords),
        /coords length must be multiple of 4/
      );
    });

    it('should produce same results as Point3D input', () => {
      const points = [
        { x: 1, y: 0, z: 0, weight: 1.0 },
        { x: 0, y: 1, z: 0, weight: 1.0 }
      ];
      const coords = [1, 0, 0, 1.0, 0, 1, 0, 1.0];

      const result1 = alphaComplex.computeWeightedAlphaComplex(points);
      const result2 = alphaComplex.computeWeightedAlphaComplexFromCoords(coords);

      assert.equal(result1.vertices, result2.vertices);
      assert.equal(result1.simplices.length, result2.simplices.length);
    });
  });

  describe('dispose', () => {
    it('should dispose and mark as uninitialized', async () => {
      const instance = new GudhiAlphaComplex();
      await instance.initialize({
        locateFile: (p) => path.resolve(__dirname, '../dist', p)
      });

      assert.equal(instance.isInitialized(), true);
      instance.dispose();
      assert.equal(instance.isInitialized(), false);
    });
  });

  describe('simplex structure', () => {
    it('should return simplices with vertices and filtration', () => {
      const points = [
        { x: 1, y: 0, z: 0, weight: 1.0 },
        { x: 0, y: 1, z: 0, weight: 1.0 }
      ];

      const result = alphaComplex.computeWeightedAlphaComplex(points);

      result.simplices.forEach(simplex => {
        assert.ok(Array.isArray(simplex.vertices), 'vertices should be an array');
        assert.ok(simplex.vertices.length > 0, 'vertices array should not be empty');
        assert.ok(typeof simplex.filtration === 'number', 'filtration should be a number');
        assert.ok(isFinite(simplex.filtration), 'filtration should be finite');
      });
    });

    it('should have valid vertex indices', () => {
      const points = [
        { x: 1, y: 0, z: 0, weight: 1.0 },
        { x: 0, y: 1, z: 0, weight: 1.0 },
        { x: 0, y: 0, z: 1, weight: 1.0 }
      ];

      const result = alphaComplex.computeWeightedAlphaComplex(points);

      result.simplices.forEach(simplex => {
        simplex.vertices.forEach(v => {
          assert.ok(Number.isInteger(v), 'vertex index should be an integer');
          assert.ok(v >= 0, 'vertex index should be non-negative');
          assert.ok(v < points.length, 'vertex index should be valid');
        });
      });
    });
  });
});

describe('convenience functions', () => {
  describe('computeAlphaComplex', () => {
    it('should compute alpha complex using default instance', async () => {
      const points = [
        { x: 1, y: 0, z: 0, weight: 1.0 },
        { x: 0, y: 1, z: 0, weight: 1.0 },
        { x: 0, y: 0, z: 1, weight: 1.0 }
      ];

      const result = await computeAlphaComplex(points, {
        locateFile: (p) => path.resolve(__dirname, '../dist', p)
      });

      assert.ok(result.simplices);
      assert.ok(result.simplices.length > 0);
      assert.equal(result.vertices, 3);
    });
  });

  describe('computeAlphaComplexFromCoords', () => {
    it('should compute alpha complex from coordinates using default instance', async () => {
      const coords = [
        1, 0, 0, 1.0,
        0, 1, 0, 1.0,
        0, 0, 1, 1.0
      ];

      const result = await computeAlphaComplexFromCoords(coords, {
        locateFile: (p) => path.resolve(__dirname, '../dist', p)
      });

      assert.ok(result.simplices);
      assert.ok(result.simplices.length > 0);
      assert.equal(result.vertices, 3);
    });
  });
});
