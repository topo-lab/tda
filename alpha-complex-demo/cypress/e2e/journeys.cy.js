const counts = () => cy.get('.stats-section > .stats-grid').first().find('.stat-value');

describe('weighted alpha complex demo', () => {
  beforeEach(() => {
    cy.visit('/');
    counts().first().should('have.text', '4');
    cy.get('.error').should('not.exist');
  });

  it('computes the tetrahedron, changes presets, clears and recovers', () => {
    counts().then(values => expect([...values].map(v => v.textContent)).to.deep.equal(['4', '6', '4', '1']));
    cy.contains('button', 'Cube').click();
    counts().first().should('have.text', '8');
    cy.contains('button', 'Clear All').click();
    counts().each(value => cy.wrap(value).should('have.text', '0'));
    cy.get('.persistence-pair').should('not.exist');
    cy.get('input[type=range]').should('be.disabled');
    cy.contains('button', 'Tetrahedron').click();
    counts().first().should('have.text', '4');
    cy.get('.persistence-pair').should('have.length', 8);
  });

  it('supports negative weighted filtration values and resets when data changes', () => {
    cy.get('input[type=range]').should('have.attr', 'min', '-0.5');
    // Use native setter so the React range receives a genuine value change.
    cy.get('input[type=range]').then(([range]) => {
      const setter = Object.getOwnPropertyDescriptor(range.ownerDocument.defaultView.HTMLInputElement.prototype, 'value').set;
      setter.call(range, '-0.5');
      range.dispatchEvent(new range.ownerDocument.defaultView.Event('input', { bubbles: true }));
    });
    cy.get('.slider-label').should('contain.text', '-0.50');
    cy.contains('button', 'Weighted').click();
    cy.get('.slider-label').should('contain.text', '∞');
    cy.get('input[type=range]').should('have.attr', 'min', '-1.5');
  });

  it('rotates by keyboard and exposes a useful accessible name', () => {
    cy.get('canvas').should('have.attr', 'aria-label').and('include', 'arrow keys');
    cy.get('canvas').then(([canvas]) => {
      const before = canvas.toDataURL();
      cy.wrap(canvas).focus().trigger('keydown', { key: 'ArrowRight' });
      cy.get('canvas').should(el => expect(el[0].toDataURL()).not.to.equal(before));
    });
  });

  it('keeps a drag stable when another pointer moves or lifts', () => {
    cy.viewport(390, 844);
    // The bitmap follows the canvas size now, so compare frames only once it has resized.
    cy.get('canvas').should(([canvas]) => expect(canvas.width).to.be.closeTo(canvas.getBoundingClientRect().width * Math.min(canvas.ownerDocument.defaultView.devicePixelRatio, 2), 1.5));
    const frames = [];
    const runGesture = (withSecondPointer) => {
      let initial;
      let firstFrame;
      // Synthetic PointerEvents have no browser-owned active pointer to capture.
      // Stub only capture; native multi-touch capture is verified separately.
      cy.get('canvas').then(([canvas]) => {
        cy.stub(canvas, 'setPointerCapture');
        initial = canvas.toDataURL();
      });
      const pointer = (type, pointerId, clientX, clientY) => cy.get('canvas').trigger(type, {
        eventConstructor: 'PointerEvent', pointerType: 'touch', pointerId, clientX, clientY,
      });
      pointer('pointerdown', 1, 40, 40);
      if (withSecondPointer) {
        pointer('pointerdown', 2, 190, 70);
        pointer('pointermove', 2, 210, 70);
        cy.get('canvas').should(([canvas]) => expect(canvas.toDataURL(), 'second pointer cannot rotate').to.equal(initial));
      }
      pointer('pointermove', 1, 50, 40);
      cy.get('canvas').should(([canvas]) => expect(canvas.toDataURL()).not.to.equal(initial)).then(([canvas]) => {
        firstFrame = canvas.toDataURL();
        if (withSecondPointer) expect(firstFrame, 'second pointer must not replace drag origin').to.equal(frames[0]);
        else frames.push(firstFrame);
      });
      if (withSecondPointer) pointer('pointerup', 2, 210, 70);
      pointer('pointermove', 1, 60, 40);
      cy.get('canvas').should(([canvas]) => expect(canvas.toDataURL(), 'drag continues after other pointer lifts').not.to.equal(firstFrame)).then(([canvas]) => {
        if (withSecondPointer) expect(canvas.toDataURL()).to.equal(frames[1]);
        else frames.push(canvas.toDataURL());
      });
      pointer('pointerup', 1, 60, 40);
      pointer('pointermove', 1, 70, 40);
      cy.get('canvas').should(([canvas]) => expect(canvas.toDataURL(), 'released pointer cannot rotate').to.equal(frames[1]));
    };
    runGesture(false);
    cy.reload();
    counts().first().should('have.text', '4');
    runGesture(true);
  });

  it('reports a binary load failure and recovers on reload', () => {
    let unavailable = true;
    // beforeEach intentionally warms the module; remove the HTTP cache before fault injection.
    cy.then(() => Cypress.automation('remote:debugger:protocol', { command: 'Network.clearBrowserCache' }));
    // Match only the binary, not Vite's JavaScript wrapper (?import&url).
    cy.intercept('**/*.wasm', request => {
      if (unavailable) request.reply({ statusCode: 503, body: 'Temporarily unavailable', headers: { 'cache-control': 'no-store' } });
      else request.continue();
    }).as('wasm');
    cy.visit('/');
    cy.wait('@wasm');
    cy.get('[role=alert]').should('be.visible').and('contain.text', 'Error:');
    cy.then(() => { unavailable = false; });
    cy.reload(true);
    counts().first().should('have.text', '4');
    cy.get('[role=alert]').should('not.exist');
  });

  it('does not announce an error while the module is still loading', () => {
    // An alert inserted and cleared during load is gone by the time a query runs, so count insertions.
    cy.visit('/', {
      onBeforeLoad(win) {
        const alerts = { inserted: 0 };
        Object.assign(win, { alerts });
        new win.MutationObserver(mutations => {
          for (const mutation of mutations) {
            for (const node of mutation.addedNodes) {
              if (node instanceof win.Element && (node.matches('[role=alert]') || node.querySelector('[role=alert]'))) alerts.inserted++;
            }
          }
        }).observe(win.document, { childList: true, subtree: true });
      },
    });
    counts().first().should('have.text', '4');
    cy.window().its('alerts.inserted').should('equal', 0);
  });

  it('sizes the canvas bitmap to its on-screen size and pixel ratio', () => {
    cy.viewport(390, 844);
    cy.get('canvas').should(([canvas]) => {
      const ratio = Math.min(canvas.ownerDocument.defaultView.devicePixelRatio, 2);
      const rect = canvas.getBoundingClientRect();
      expect(canvas.width).to.be.closeTo(rect.width * ratio, 1.5);
      expect(canvas.height).to.be.closeTo(rect.height * ratio, 1.5);
    });
  });

  for (const width of [320, 390, 1280]) {
    it(`keeps the canvas and controls within a ${width}px viewport`, () => {
      cy.viewport(width, 844);
      cy.document().should(doc => expect(doc.documentElement.scrollWidth).to.be.at.most(width));
      cy.get('canvas').should(el => {
        const rect = el[0].getBoundingClientRect();
        expect(rect.width).to.be.greaterThan(200);
        expect(rect.right).to.be.at.most(width);
      });
      cy.contains('button', 'Cube').scrollIntoView().should('be.visible').click();
      counts().first().should('have.text', '8');
    });
  }
});
