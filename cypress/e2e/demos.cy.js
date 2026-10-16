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

  it('computes the chart demo instead of remaining on initialization', () => {
    cy.visit('/demos/wasm_demo.html');
    cy.get('#wasm-output').should('contain.text', 'WebAssembly computation completed');
    cy.get('#wasm-dimension').should('have.text', '3');
  });

  it('computes and plots a circle in the alpha visualization', () => {
    cy.visit('/demos/alpha_complex_visualization.html');
    cy.get('#status').should('contain.text', 'WASM module loaded and ready');
    cy.get('#numPoints').clear().type('8');
    cy.get('#computeBtn').click();
    cy.get('#results').should('be.visible');
    cy.get('.js-plotly-plot').should('have.length.at.least', 1);
    cy.get('#status').should('not.have.class', 'error');
  });

  it('steps and resets the animated filtration', () => {
    cy.visit('/demos/filtration_animation_demo.html');
    cy.get('.js-plotly-plot', { timeout: 30000 }).should('be.visible');
    cy.get('#radiusSlider').invoke('val').then(initial => {
      cy.contains('button', 'Step Forward').click();
      cy.get('#radiusSlider').should('not.have.value', initial);
      cy.contains('button', 'Reset').click();
      cy.get('#radiusSlider').should('have.value', initial);
    });
  });

  it('keeps keyboard focus on the play control through play and pause', () => {
    cy.visit('/demos/filtration_animation_demo.html');
    cy.get('.js-plotly-plot', { timeout: 30000 }).should('be.visible');
    cy.get('#playBtn').click();
    cy.focused().should('have.id', 'playBtn').and('contain.text', 'Pause');
    cy.get('#playBtn').click();
    cy.focused().should('have.id', 'playBtn').and('contain.text', 'Play');
  });

  it('redraws the filtration scene in place instead of rebuilding it', () => {
    cy.visit('/demos/filtration_animation_demo.html');
    cy.get('.js-plotly-plot', { timeout: 30000 }).should('be.visible');
    cy.window().then(win => { cy.spy(win.Plotly, 'newPlot').as('newPlot'); });
    cy.contains('button', 'Step Forward').click();
    cy.get('#statTotal').should('not.have.text', '4');
    cy.contains('button', 'Step Forward').click();
    cy.get('@newPlot').should('not.have.been.called');
  });

  it('keeps the alpha visualization inside a 320px viewport', () => {
    cy.viewport(320, 800);
    cy.visit('/demos/alpha_complex_visualization.html');
    cy.get('#status').should('contain.text', 'WASM module loaded and ready');
    cy.get('#geometry').select('both');
    cy.get('#computeBtn').click();
    cy.get('.js-plotly-plot').should('have.length', 2);
    cy.document().should(doc => expect(doc.documentElement.scrollWidth).to.be.at.most(320));
  });

  it('computes volume-optimal cycles and clears results when the preset changes', () => {
    cy.visit('/demos/volume_optimal_cycle_demo.html');
    cy.get('#runBtn').click();
    cy.get('#status').should('contain.text', 'OK').and('contain.text', '1 finite');
    // Preserve geometric proportions when the drawing shrinks to a phone width.
    for (const width of [390, 1280]) {
      cy.viewport(width, 900);
      cy.get('#view').should($canvas => {
        const canvas = $canvas[0];
        const rect = canvas.getBoundingClientRect();
        expect((rect.width - 2) / (rect.height - 2)).to.be.closeTo(canvas.width / canvas.height, 0.02);
      });
    }
    cy.get('#preset').select('tetra');
    cy.get('#status').should('have.text', 'Ready.');
    cy.get('#runBtn').click();
    cy.get('#status').should('contain.text', 'OK');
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
