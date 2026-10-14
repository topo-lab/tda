// prepareComplex in a browser page, under the CSP of prepared.html.
const out = document.getElementById('out');
const show = (text, error = false) => {
  out.textContent = text;
  out.setAttribute('role', error ? 'alert' : 'status');
};

try {
  // The policy must be active, or this page proves nothing.
  let evalRefused = false;
  try {
    (0, eval)('1');
  } catch {
    evalRefused = true;
  }
  if (!evalRefused) throw new Error('the page policy did not refuse eval');

  const tda = await import('../../dist/index.js');
  const { prepareComplex } = await import('../../dist/experimental.js');
  await tda.load();
  const complex = tda.flatten([
    { vertices: [0], filtration: 0 }, { vertices: [1], filtration: 0 }, { vertices: [2], filtration: 0 },
    { vertices: [0, 1], filtration: 1 }, { vertices: [1, 2], filtration: 2 }, { vertices: [0, 2], filtration: 3 }
  ]);
  const prepared = prepareComplex(complex);
  const same = (a, b) => JSON.stringify(a, (k, v) => (ArrayBuffer.isView(v) ? Array.from(v) : v)) ===
    JSON.stringify(b, (k, v) => (ArrayBuffer.isView(v) ? Array.from(v) : v));
  let mod2, mod3;
  try {
    mod2 = prepared.persistence();
    mod3 = prepared.persistence({ coeff: 3 });
    if (!same(mod2, tda.persistence(complex)) || !same(mod3, tda.persistence(complex, { coeff: 3 }))) {
      throw new Error('prepared and ordinary diagrams differ');
    }
  } finally {
    prepared.dispose();
  }
  if (!prepared.disposed) throw new Error('dispose() left the handle live');
  // Diagrams are plain copies: valid after disposal and structured-cloneable.
  const copy = structuredClone(mod2);
  show(`PREPARED OK: eval refused; size ${prepared.size}; H1 [${Array.from(copy.pairs[1]).join(", ")}]; ` +
    `Z/3 coeff ${mod3.coeff}; disposed ${prepared.disposed}`);
} catch (error) {
  console.error(error);
  show(`Error: ${error.message}`, true);
}
