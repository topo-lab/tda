describe('review controls and responsive reflow', () => {
  beforeEach(() => {
    cy.visit('/examples/review/index.html');
    cy.get('body[data-ready="1"]', { timeout: 60000 }).should('exist');
  });

  for (const width of [320, 390]) {
    it(`keeps every panel and the filtration controls reachable at ${width}px`, () => {
      cy.viewport(width, 844);
      cy.document().should(doc => expect(doc.documentElement.scrollWidth).to.be.at.most(width));
      cy.get('[data-panel]').should('have.length', 19).each(panel => {
        expect(panel[0].getBoundingClientRect().right).to.be.at.most(width);
      });
      cy.get('#play').should('be.visible');
      cy.get('#status').should('be.visible').and('contain.text', 'ready');
    });
  }

  it('plays, pauses, and scrubs to a chosen filtration', () => {
    cy.get('#play').click().should('have.text', 'pause');
    cy.get('#t-value').should('not.have.text', '0.500');
    cy.get('#play').click().should('have.text', 'play');
    cy.get('#t-slider').invoke('val', '0.75').trigger('input');
    cy.get('#t-value').should('have.text', '0.750');
    cy.get('[data-panel="noisy_circle_2d-rips"] [data-role="params"]').should('contain.text', 'f = 1.50');
  });
});
