// Independent quadrature for the GUDHI fixtures. Keep checking GUDHI's
// centre samples separately, since those are densities, not pixel masses.
const rule = [
  [0.09501250983763744,0.1894506104550685], [0.2816035507792589,0.1826034150449236],
  [0.4580167776572274,0.16915651939500254], [0.6178762444026438,0.14959598881657673],
  [0.755404408355003,0.12462897125553388], [0.8656312023878318,0.09515851168249279],
  [0.9445750230732326,0.06225352393864789], [0.9894009349916499,0.027152459411754096],
];
function integral(mid, width, sigma) {
  const f = x => Math.exp(-0.5 * (x / sigma) ** 2);
  let sum = 0;
  const parts = Math.max(1, Math.ceil(width / (2 * sigma)));
  const half = width / (2 * parts);
  for (let i = 0; i < parts; i++) {
    const m = mid + (2*i+1-parts)*half;
    for (const [x,w] of rule) sum += w * (f(m - x*half) + f(m + x*half));
  }
  return sum * half / (Math.sqrt(2*Math.PI)*sigma);
}
export function referenceImage(pairs, bounds, shape, sigma, power) {
  const [rows, cols] = shape;
  const dx = (bounds.birthMax - bounds.birthMin) / cols;
  const dy = (bounds.persMax - bounds.persMin) / rows;
  const before = [], values = [];
  for (let j=0; j<rows; j++) for (let i=0; i<cols; i++) {
    let sample = 0, area = 0;
    for (const [birth,death] of pairs) {
      if (!Number.isFinite(death) || death <= birth) continue;
      const p = death-birth, weight = p ** power;
      const x = bounds.birthMin + (i+0.5)*dx - birth, y = bounds.persMin + (j+0.5)*dy - p;
      sample += weight*Math.exp(-(x*x+y*y)/(2*sigma*sigma));
      area += weight*integral(x,dx,sigma)*integral(y,dy,sigma);
    }
    before.push(sample);
    values.push(area);
  }
  return {before, values};
}
