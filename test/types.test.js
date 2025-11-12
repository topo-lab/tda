/**
 * Tests for types and validation functions
 * Run with: node --test test/types.test.js
 */

import { describe, it } from 'node:test';
import assert from 'node:assert/strict';
import {
  validateCoordinates,
  pointsToCoordinates,
  coordinatesToPoints
} from '../dist/types.js';

describe('validateCoordinates', () => {
  it('should accept valid coordinates', () => {
    assert.doesNotThrow(() => {
      validateCoordinates([1, 2, 3, 4]);
    });
  });

  it('should accept multiple points', () => {
    assert.doesNotThrow(() => {
      validateCoordinates([1, 2, 3, 4, 5, 6, 7, 8]);
    });
  });

  it('should accept zero weights', () => {
    assert.doesNotThrow(() => {
      validateCoordinates([1, 2, 3, 0]);
    });
  });

  it('should reject non-array input', () => {
    assert.throws(() => {
      validateCoordinates('not an array');
    }, {
      message: /coords must be an array/
    });
  });

  it('should reject empty array', () => {
    assert.throws(() => {
      validateCoordinates([]);
    }, {
      message: /coords array cannot be empty/
    });
  });

  it('should reject incorrect dimensions', () => {
    assert.throws(() => {
      validateCoordinates([1, 2, 3]);
    }, {
      message: /coords length must be multiple of 4/
    });
  });

  it('should reject negative weights', () => {
    assert.throws(() => {
      validateCoordinates([1, 2, 3, -1]);
    }, {
      message: /Weight at point 0 must be non-negative/
    });
  });

  it('should reject NaN values', () => {
    assert.throws(() => {
      validateCoordinates([1, 2, NaN, 4]);
    }, {
      message: /All coordinates must be finite numbers/
    });
  });

  it('should reject Infinity values', () => {
    assert.throws(() => {
      validateCoordinates([1, Infinity, 3, 4]);
    }, {
      message: /All coordinates must be finite numbers/
    });
  });
});

describe('pointsToCoordinates', () => {
  it('should convert single point to coordinates', () => {
    const points = [{ x: 1, y: 2, z: 3, weight: 4 }];
    const coords = pointsToCoordinates(points);
    assert.deepEqual(coords, [1, 2, 3, 4]);
  });

  it('should convert multiple points to coordinates', () => {
    const points = [
      { x: 1, y: 2, z: 3, weight: 4 },
      { x: 5, y: 6, z: 7, weight: 8 }
    ];
    const coords = pointsToCoordinates(points);
    assert.deepEqual(coords, [1, 2, 3, 4, 5, 6, 7, 8]);
  });

  it('should handle empty array', () => {
    const points = [];
    const coords = pointsToCoordinates(points);
    assert.deepEqual(coords, []);
  });

  it('should preserve floating point values', () => {
    const points = [{ x: 1.5, y: 2.5, z: 3.5, weight: 4.5 }];
    const coords = pointsToCoordinates(points);
    assert.deepEqual(coords, [1.5, 2.5, 3.5, 4.5]);
  });
});

describe('coordinatesToPoints', () => {
  it('should convert coordinates to single point', () => {
    const coords = [1, 2, 3, 4];
    const points = coordinatesToPoints(coords);
    assert.deepEqual(points, [{ x: 1, y: 2, z: 3, weight: 4 }]);
  });

  it('should convert coordinates to multiple points', () => {
    const coords = [1, 2, 3, 4, 5, 6, 7, 8];
    const points = coordinatesToPoints(coords);
    assert.deepEqual(points, [
      { x: 1, y: 2, z: 3, weight: 4 },
      { x: 5, y: 6, z: 7, weight: 8 }
    ]);
  });

  it('should reject invalid coordinates', () => {
    assert.throws(() => {
      coordinatesToPoints([1, 2, 3]);
    }, {
      message: /coords length must be multiple of 4/
    });
  });

  it('should preserve floating point values', () => {
    const coords = [1.5, 2.5, 3.5, 4.5];
    const points = coordinatesToPoints(coords);
    assert.deepEqual(points, [{ x: 1.5, y: 2.5, z: 3.5, weight: 4.5 }]);
  });
});

describe('roundtrip conversion', () => {
  it('should preserve data through pointsToCoordinates -> coordinatesToPoints', () => {
    const original = [
      { x: 1, y: 2, z: 3, weight: 4 },
      { x: 5, y: 6, z: 7, weight: 8 },
      { x: 9, y: 10, z: 11, weight: 12 }
    ];
    const coords = pointsToCoordinates(original);
    const roundtrip = coordinatesToPoints(coords);
    assert.deepEqual(roundtrip, original);
  });

  it('should preserve data through coordinatesToPoints -> pointsToCoordinates', () => {
    const original = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12];
    const points = coordinatesToPoints(original);
    const roundtrip = pointsToCoordinates(points);
    assert.deepEqual(roundtrip, original);
  });
});
