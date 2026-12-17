/**
 * Pure geometry helpers for the review page (DOM-free; unit-tested).
 */

/** Axis-aligned bounds of a flat coordinate array. */
export function dataBounds(points, dimension) {
  const min = new Array(dimension).fill(Infinity);
  const max = new Array(dimension).fill(-Infinity);
  for (let i = 0; i < points.length; i += dimension) {
    for (let a = 0; a < dimension; a++) {
      const v = points[i + a];
      if (v < min[a]) min[a] = v;
      if (v > max[a]) max[a] = v;
    }
  }
  return { min, max };
}

/**
 * Per-panel normalization: map data coordinates into a width x height pixel
 * box with `pad` pixels of margin, preserving aspect ratio and flipping y
 * (SVG y grows downward). Returns { scale, ox, oy } such that
 * px = ox + scale * x, py = oy - scale * y.
 */
export function fitTransform(bounds, width, height, pad = 12) {
  const spanX = Math.max(bounds.max[0] - bounds.min[0], 1e-12);
  const spanY = Math.max(bounds.max[1] - bounds.min[1], 1e-12);
  const scale = Math.min((width - 2 * pad) / spanX, (height - 2 * pad) / spanY);
  const cx = (bounds.min[0] + bounds.max[0]) / 2;
  const cy = (bounds.min[1] + bounds.max[1]) / 2;
  return { scale, ox: width / 2 - scale * cx, oy: height / 2 + scale * cy };
}

/** Barycenter of one k-subset of input points (flat array, any dimension). */
export function kSubsetBarycenter(subset, points, dimension) {
  const c = new Array(dimension).fill(0);
  for (const idx of subset) {
    for (let a = 0; a < dimension; a++) c[a] += points[idx * dimension + a];
  }
  for (let a = 0; a < dimension; a++) c[a] /= subset.length;
  return c;
}

/**
 * Positions for every mosaic vertex of an order-k Delaunay mosaic result: vertex i of the
 * complex is the k-subset mosaicVertices[i], drawn at its barycenter.
 * Returns a flat coordinate array usable exactly like an input point cloud.
 */
export function mosaicVertexPositions(mosaicVertices, points, dimension) {
  const out = new Array(mosaicVertices.length * dimension);
  for (let i = 0; i < mosaicVertices.length; i++) {
    const c = kSubsetBarycenter(mosaicVertices[i], points, dimension);
    for (let a = 0; a < dimension; a++) out[i * dimension + a] = c[a];
  }
  return out;
}

/**
 * Page-side unit normal estimate per 2D point, from local PCA over the k
 * nearest neighbours (including the point itself): the normal is the minor
 * principal direction. An independent re-estimate, not used by the page: the
 * wing panels draw the normals wings() returns, the ones wingComplex built
 * from (see the panel note). Deterministic; sign is normalized to
 * non-negative x (or non-negative y when x is ~0).
 */
export function estimateNormals2D(points, k) {
  const n = points.length / 2;
  const out = new Array(points.length);
  // Angles and neighbour order are invariant under a common positive
  // scaling. Bound the products of two covariance entries, including
  // for coordinates too large to square in the original units.
  let scale = 0;
  for (const x of points) scale = Math.max(scale, Math.abs(x));
  if (scale > 1e60) points = Array.from(points, x => x / scale);
  for (let i = 0; i < n; i++) {
    const xi = points[2 * i];
    const yi = points[2 * i + 1];
    const dist = [];
    for (let j = 0; j < n; j++) {
      const dx = points[2 * j] - xi;
      const dy = points[2 * j + 1] - yi;
      dist.push([dx * dx + dy * dy, j]);
    }
    dist.sort((a, b) => a[0] - b[0] || a[1] - b[1]);
    const m = Math.min(k, n);
    let mx = 0;
    let my = 0;
    for (let s = 0; s < m; s++) {
      mx += points[2 * dist[s][1]];
      my += points[2 * dist[s][1] + 1];
    }
    mx /= m;
    my /= m;
    let sxx = 0;
    let sxy = 0;
    let syy = 0;
    for (let s = 0; s < m; s++) {
      const dx = points[2 * dist[s][1]] - mx;
      const dy = points[2 * dist[s][1] + 1] - my;
      sxx += dx * dx;
      sxy += dx * dy;
      syy += dy * dy;
    }
    // Minor eigenvector of [[sxx, sxy], [sxy, syy]].
    const tr = sxx + syy;
    const det = sxx * syy - sxy * sxy;
    const lamMinor = tr / 2 - Math.sqrt(Math.max(0, (tr * tr) / 4 - det));
    let nx;
    let ny;
    if (Math.abs(sxy) > 1e-15) {
      nx = lamMinor - syy;
      ny = sxy;
    } else if (sxx <= syy) {
      nx = 1;
      ny = 0;
    } else {
      nx = 0;
      ny = 1;
    }
    // An axis vector has norm 1. Otherwise |ny| is greater than 1e-15.
    const len = Math.hypot(nx, ny);
    nx /= len;
    ny /= len;
    if (nx < -1e-12 || (Math.abs(nx) <= 1e-12 && ny < 0)) {
      nx = -nx;
      ny = -ny;
    }
    out[2 * i] = nx;
    out[2 * i + 1] = ny;
  }
  return out;
}
