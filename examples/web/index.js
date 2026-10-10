/**
 * Updates output element with results or error
 * @param {string} message - Message to display
 * @param {boolean} isError - Whether this is an error message
 */
function updateOutput(message, isError = false) {
  const output = document.getElementById('out');
  if (output) {
    output.textContent = message;
    output.classList.toggle('loading', message.startsWith('Loading') || message.startsWith('Computing'));
    output.setAttribute('role', isError ? 'alert' : 'status');
    output.style.color = isError ? '#fca5a5' : '#6ee7b7';
  }
}

/**
 * Formats simplex data for display
 * @param {Array} simplices - Array of simplex objects
 * @returns {string} Formatted output
 */
function formatResults(simplices) {
  const byDim = {};
  for (const s of simplices) {
    const dim = s.vertices.length - 1;
    byDim[dim] = (byDim[dim] || 0) + 1;
  }

  let output = `✓ Computed ${simplices.length} simplices\n\n`;

  output += 'Simplex count by dimension:\n';
  for (const [dim, count] of Object.entries(byDim).sort()) {
    output += `  ${dim}-simplices: ${count}\n`;
  }

  output += `\nFirst 5 simplices:\n${JSON.stringify(simplices.slice(0, 5), null, 2)}`;

  return output;
}

async function main() {
  try {
    updateOutput('Loading WASM module...', false);

    // Imported inside the try so a failed fetch is reported in the output panel.
    const tda = await import('../../dist/index.js');
    // load() fetches tda.wasm next to dist/index.js.
    await tda.load();

    // Points as rows (x, y, z) and one weight per point (a squared radius)
    const rows = [
      [1, -1, -1],   // Point 0
      [-1, 1, -1],   // Point 1
      [-1, -1, 1],   // Point 2
      [1, 1, 1],     // Point 3
      [2, 2, 2],     // Point 4
    ];
    const weights = [4.0, 4.0, 4.0, 4.0, 1.0];

    updateOutput(`Computing alpha complex for ${rows.length} points...`, false);

    // pointCloud(rows) is { coords: Float64Array, d: 3 }; the function checks its input.
    const complex = tda.alphaComplex(tda.pointCloud(rows), { weights });

    // The complex is typed arrays; materialize() gives { vertices, filtration } objects.
    updateOutput(formatResults(tda.materialize(complex)), false);

  } catch (err) {
    console.error('Error:', err);
    updateOutput(`✗ Error: ${err.message}`, true);
  }
}

main();

