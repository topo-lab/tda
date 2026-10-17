// The encoded result is already JSON-safe; do not encode it a second time.
export function report(outcome) {
  window.__tda = outcome;
  document.body.textContent = JSON.stringify(outcome, null, 2);
  if (new URL(location.href).searchParams.has('postback')) {
    fetch('/__tda_result', { method: 'POST', headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ ...outcome, userAgent: navigator.userAgent }) })
      .catch((error) => { document.body.textContent += `\nPOST failed: ${error}`; });
  }
}
