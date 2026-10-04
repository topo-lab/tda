/**
 * Validates coordinates array
 * @param {number[]} coords - Flat array [x, y, z, weight, ...]
 * @throws {Error} If validation fails
 */
function validateCoords(coords) {
  if (!Array.isArray(coords)) {
    throw new Error('coords must be an array');
  }

  if (coords.length === 0) {
    throw new Error('coords array cannot be empty');
  }

  if (coords.length % 4 !== 0) {
    throw new Error(
      `coords length must be multiple of 4, got ${coords.length}`
    );
  }

  if (!coords.every(c => typeof c === 'number' && isFinite(c))) {
    throw new Error('All coordinates must be finite numbers');
  }
}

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
    const { default: createModule } = await import('../../dist/persistent_cohomology.mjs');
    const Module = await createModule({
      locateFile: (p) => new URL(`../../dist/${p}`, import.meta.url).toString(),
      onRuntimeInitialized: () => {
        console.log('✓ WASM module initialized');
      }
    });

    // Weighted points: [x, y, z, weight, ...]
    const coords = [
      1, -1, -1, 4.0,   // Point 0
      -1, 1, -1, 4.0,   // Point 1
      -1, -1, 1, 4.0,   // Point 2
      1, 1, 1, 4.0,     // Point 3
      2, 2, 2, 1.0,     // Point 4
    ];

    validateCoords(coords);

    updateOutput(`Computing alpha complex for ${coords.length / 4} points...`, false);

    // Convert JS array to Emscripten VectorDouble
    const vectorCoords = new Module.VectorDouble();
    for (const coord of coords) {
      vectorCoords.push_back(coord);
    }

    const simplicesVector = Module.computeWeightedAlphaComplex3D(vectorCoords);

    // Clean up input vector
    vectorCoords.delete();

    // Convert VectorSimplexData to JS array
    const simplices = [];
    for (let i = 0; i < simplicesVector.size(); i++) {
      const simplex = simplicesVector.get(i);
      const vertices = [];
      for (let j = 0; j < simplex.vertices.size(); j++) {
        vertices.push(simplex.vertices.get(j));
      }
      simplices.push({
        vertices,
        filtration: simplex.filtration
      });
    }

    // Clean up result vector
    simplicesVector.delete();

    updateOutput(formatResults(simplices), false);

  } catch (err) {
    console.error('Error:', err);
    updateOutput(`✗ Error: ${err.message}`, true);
  }
}

main();

