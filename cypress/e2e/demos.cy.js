describe('standalone browser examples', () => {
  let remoteRequests;
  beforeEach(() => {
    remoteRequests = [];
    // A fresh page must compute and draw even when the public internet is unavailable.
    cy.intercept({ url: /^https?:\/\//, middleware: true }, request => {
      if (!['localhost', '127.0.0.1'].includes(new URL(request.url).hostname)) {
        // Chrome's own update/search traffic also passes through Cypress's
        // proxy. Only a page-origin request belongs to this application's gate.
        const referer=request.headers.referer;
        if (referer && ['localhost','127.0.0.1'].includes(new URL(String(referer)).hostname)) remoteRequests.push(request.url);
        request.destroy();
      } else request.continue();
    });
  });
  afterEach(function() {
    // Also inspect the page's Resource Timing entries, including requests with
    // no Referer. This keeps no-referrer app assets inside the offline gate.
    cy.window().then(win => {
      for(const entry of win.performance.getEntriesByType('resource')) {
        if (/^https?:/.test(entry.name) && !['localhost','127.0.0.1'].includes(new URL(entry.name).hostname)) remoteRequests.push(entry.name);
      }
    });
    cy.then(() => cy.writeFile(`${Cypress.config('screenshotsFolder')}/remote-${this.currentTest.title.replace(/[^a-z0-9]+/gi,'-')}.json`, remoteRequests));
    cy.then(() => expect(remoteRequests, `no remote runtime dependencies: ${JSON.stringify(remoteRequests)}`).to.deep.equal([]));
  });

  it('loads the weighted alpha example with the shipped loader and binary', () => {
    cy.visit('/examples/web/index.html');
    cy.get('#out').should('contain.text', 'Computed 29 simplices')
      .and('not.have.class', 'loading');
  });

  it('runs the experimental prepareComplex under a CSP that refuses eval', () => {
    cy.visit('/examples/web/prepared.html');
    cy.get('#out').should('contain.text', 'PREPARED OK')
      .and('contain.text', 'eval refused').and('contain.text', 'size 6')
      .and('contain.text', 'H1 [3, Infinity]').and('contain.text', 'disposed true');
  });

  it('validates the weighted 3D fixture rather than the retired 4D example', () => {
    cy.visit('/demos/wasm_validation_demo.html');
    cy.get('#runTestBtn').should('be.enabled').click();
    cy.get('#status').should('contain.text', 'ALL TESTS PASSED');
    cy.get('#validationChecks').should('contain.text', '3 == 3')
      .and('contain.text', '29 == 29').and('contain.text', '5 == 5');
    cy.get('#simplexTableBody tr').should('have.length', 4);
    cy.get('#simplexTableBody').should('not.contain.text', 'Mismatch');
  });
});

// Separate from the offline gate above: its catch-all intercept continues every local request,
// which would bypass the failure injected here.
describe('module load failure', () => {
  it('reports a failed module fetch instead of staying on the loading pulse', () => {
    // The wasm-bindgen glue that dist/load.js imports: without it the package cannot be imported.
    cy.intercept('**/dist/pkg/tda_wasm.js', { forceNetworkError: true });
    cy.visit('/examples/web/index.html');
    cy.get('#out').should('contain.text', 'Error').and('not.have.class', 'loading')
      .and('have.attr', 'role', 'alert');
  });
});
