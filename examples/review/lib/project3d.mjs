/**
 * Hand-rolled orthographic 3D projection for the review page's canvas panels.
 * Plain math, no three.js/PlayCanvas — this is a review page. DOM-free.
 * Matrices are row-major 3x3 arrays of 9 numbers.
 */

export const IDENTITY3 = Object.freeze([1, 0, 0, 0, 1, 0, 0, 0, 1]);

export function matMul3(a, b) {
  const out = new Array(9);
  for (let r = 0; r < 3; r++) {
    for (let c = 0; c < 3; c++) {
      out[3 * r + c] =
        a[3 * r] * b[c] + a[3 * r + 1] * b[3 + c] + a[3 * r + 2] * b[6 + c];
    }
  }
  return out;
}

export function applyMat3(m, x, y, z) {
  return [
    m[0] * x + m[1] * y + m[2] * z,
    m[3] * x + m[4] * y + m[5] * z,
    m[6] * x + m[7] * y + m[8] * z,
  ];
}

export function rotationX(angle) {
  const c = Math.cos(angle);
  const s = Math.sin(angle);
  return [1, 0, 0, 0, c, -s, 0, s, c];
}

export function rotationY(angle) {
  const c = Math.cos(angle);
  const s = Math.sin(angle);
  return [c, 0, s, 0, 1, 0, -s, 0, c];
}

/**
 * Screen-space drag: dx pixels rotate about the screen's y axis, dy pixels
 * about the screen's x axis, both PREmultiplied so the motion always follows
 * the mouse regardless of the current orientation.
 */
export function dragRotate(rot, dx, dy, speed = 0.01) {
  return matMul3(matMul3(rotationX(dy * speed), rotationY(dx * speed)), rot);
}

/**
 * Orthographic projection of one data-space point:
 * rotate about `center`, scale, and place on the canvas at (cx, cy) with
 * screen y flipped. Returns { x, y, depth }; depth (rotated z) is available
 * for painter-style cues.
 */
export function orthoProject(px, py, pz, rot, view) {
  const [rx, ry, rz] = applyMat3(
    rot,
    px - view.center[0],
    py - view.center[1],
    pz - view.center[2],
  );
  return { x: view.cx + view.scale * rx, y: view.cy - view.scale * ry, depth: rz };
}

/**
 * View parameters that fit a data bounding box into a width x height canvas
 * under ANY rotation: scale by the half-diagonal so rotating never clips.
 */
export function fitView(bounds, width, height, pad = 10) {
  const center = bounds.min.map((mn, a) => (mn + bounds.max[a]) / 2);
  let halfDiag = 0;
  for (let a = 0; a < 3; a++) {
    const h = (bounds.max[a] - bounds.min[a]) / 2;
    halfDiag += h * h;
  }
  halfDiag = Math.sqrt(halfDiag) || 1e-12;
  const scale = (Math.min(width, height) / 2 - pad) / halfDiag;
  return { center, scale, cx: width / 2, cy: height / 2 };
}
