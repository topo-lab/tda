/**
 * E2E review of the builder visualization page. Requires the review server:
 *   npm run review:serve   (127.0.0.1:5179)
 */

const PANELS = [
  { id: 'noisy_circle_2d-rips', complex: 'rips' },
  { id: 'noisy_circle_2d-cech', complex: 'cech' },
  { id: 'noisy_circle_2d-ellipsoid', complex: 'ellipsoid' },
  { id: 'noisy_circle_2d-ellipsoid-cech', complex: 'ellipsoidalCech' },
  { id: 'noisy_circle_2d-box', complex: 'box' },
  { id: 'noisy_circle_2d-wing', complex: 'wing' },
  { id: 'ellipse_2d-rips', complex: 'rips' },
  { id: 'ellipse_2d-ellipsoid', complex: 'ellipsoid' },
  { id: 'ellipse_2d-ellipsoid-cech', complex: 'ellipsoidalCech' },
  { id: 'ellipse_2d-wing', complex: 'wing' },
  { id: 'dogbone_2d-rips', complex: 'rips' },
  { id: 'dogbone_2d-ellipsoid', complex: 'ellipsoid' },
  { id: 'dogbone_2d-wing', complex: 'wing' },
  { id: 'sphere_3d-alpha', complex: 'alpha' },
  { id: 'sphere_3d-ellipsoid', complex: 'ellipsoid' },
  { id: 'sphere_3d-kfold1', complex: 'kfold' },
  { id: 'dense_ring_sparse_ring_3d-kfold1', complex: 'kfold' },
  { id: 'dense_ring_sparse_ring_3d-kfold2', complex: 'kfold' },
  { id: 'dense_ring_sparse_ring_3d-kfold3', complex: 'kfold' },
];

// Label chips, verbatim. A mismatch here is a review finding, not a
// styling nit.
const CHIP_TEXT = {
  cech: 'true nerve (Cech)',
  box: 'nerve (= flag, by Helly for boxes); step-quantized',
  ellipsoidalCech: 'true nerve (ellipsoidal Cech)',
  rips: 'flag complex (Rips-type)',
  ellipsoid: 'flag complex (Rips-type)',
  wing: 'flag complex (Rips-type)',
  alpha: 'alpha complex (exact combinatorics)',
  kfold: 'exact (order-k Delaunay nerve)',
};

function visitReady() {
  cy.visit('/examples/review/index.html', {
    onBeforeLoad(win) {
      cy.stub(win.console, 'error').as('consoleError');
    },
  });
  cy.get('body[data-ready="1"]', { timeout: 60000 }).should('exist');
}

function setT(value) {
  cy.get('#t-slider').invoke('val', String(value)).trigger('input');
  // The label changes immediately. Visible panels repaint on separate turns.
  cy.get('#t-value').should('have.text', Number(value).toFixed(3));
}

function edgeCount(id, t) {
  const selector = `[data-panel="${id}"]`;
  // The review page only paints panels that intersect the viewport.
  cy.get(selector).scrollIntoView();
  return cy.get(selector)
    .should(($panel) => {
      const max = Number($panel.attr('data-display-max'));
      expect(max, `${id} display maximum`).to.be.finite.and.greaterThan(0);
      const label = $panel.find('[data-role="params"]').text();
      expect(label.split(' | f = ').at(-1), `${id} painted at t=${t}`).to.equal((t * max).toPrecision(3));
      expect($panel.attr('data-visible-edges'), `${id} edge count`).to.match(/^\d+$/);
    })
    .invoke('attr', 'data-visible-edges')
    .then(Number);
}

describe('builder review page', () => {
  it('loads all panels with no console errors', () => {
    visitReady();
    cy.get('[data-panel]').should('have.length', PANELS.length);
    cy.get('@consoleError').should('not.have.been.called');
  });

  it('every panel renders more than zero edges at t = 0.5', () => {
    visitReady();
    setT(0.5);
    for (const { id } of PANELS) {
      cy.get(`[data-panel="${id}"]`)
        .should('have.attr', 'data-visible-edges')
        .then((v) => {
          expect(Number(v), `${id} edges at t=0.5`).to.be.greaterThan(0);
        });
    }
  });

  it('moving the shared slider changes every panel\'s rendered edge count', () => {
    visitReady();
    const at02 = {};
    setT(0.2);
    for (const { id } of PANELS) {
      edgeCount(id, 0.2).then((n) => {
        at02[id] = n;
      });
    }
    setT(0.8);
    for (const { id } of PANELS) {
      edgeCount(id, 0.8).then((n) => {
        expect(n, `${id} edge count must change between t=0.2 and t=0.8`).to.not.equal(at02[id]);
      });
    }
  });

  it('label chips carry the exact agreed wording', () => {
    visitReady();
    for (const { id, complex } of PANELS) {
      cy.get(`[data-panel="${id}"] [data-role="chip"]`).should(
        'have.text',
        CHIP_TEXT[complex],
      );
    }
  });

  it('k-fold multi-cover contrast: k=3 renders a different simplex count than k=1 at the same t', () => {
    visitReady();
    setT(0.5);
    cy.get('[data-panel="dense_ring_sparse_ring_3d-kfold1"]')
      .invoke('attr', 'data-visible-simplices')
      .then((k1) => {
        cy.get('[data-panel="dense_ring_sparse_ring_3d-kfold3"]')
          .invoke('attr', 'data-visible-simplices')
          .then((k3) => {
            expect(Number(k3), 'k=3 vs k=1 simplex count').to.not.equal(Number(k1));
          });
      });
  });

  it('every barcode has at least one bar', () => {
    visitReady();
    for (const { id } of PANELS) {
      cy.get(`[data-panel="${id}"] [data-role="barcode"] .bar`)
        .its('length')
        .should('be.greaterThan', 0);
    }
  });

  it('captures review stills at t = 0.35 and t = 0.70 plus a full-page shot', () => {
    visitReady();
    // The sticky control bar would overlap panels scrolled near the page top;
    // hide it during the element captures only.
    for (const t of [0.35, 0.7]) {
      setT(t);
      cy.get('.topbar').invoke('css', 'visibility', 'hidden');
      const dir = `t${String(t.toFixed(2)).replace('0.', '0')}`;
      for (const { id } of PANELS) {
        cy.get(`[data-panel="${id}"]`).screenshot(`${dir}/${id}`, { overwrite: true });
      }
      cy.get('.topbar').invoke('css', 'visibility', 'visible');
    }
    setT(0.5);
    // Sticky elements get re-stamped on every scroll segment of a fullPage
    // capture; hide the bar (each panel prints its own f value anyway).
    cy.get('.topbar').invoke('css', 'visibility', 'hidden');
    cy.screenshot('fullpage-t050', { capture: 'fullPage', overwrite: true });
    cy.get('.topbar').invoke('css', 'visibility', 'visible');
  });
});
