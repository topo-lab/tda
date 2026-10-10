describe('repeated compute', () => {
  it('keeps exact topology and persistence through repeated recompute and clear cycles', () => {
    cy.visit('/', {
      onBeforeLoad(win) {
        cy.spy(win.console, 'warn').as('warnings');
      },
    });
    const counts = () => cy.get('.stats-section > .stats-grid').first().find('.stat-value');
    counts().first().should('have.text', '4');
    cy.get('.persistence-pair').should('have.length', 8).invoke('text').then(expectedPairs => {
      // This runs the real package and binary: every preset change calls
      // alphaPersistence again on the one loaded module, and the tetrahedron's
      // counts and pairs must come back identical each time.
      for (let cycle = 0; cycle < 8; cycle++) {
        cy.contains('button', 'Cube').click();
        counts().first().should('have.text', '8');
        cy.contains('button', 'Weighted').click();
        cy.get('input[type=range]').should('have.attr', 'min', '-1.5');
        cy.contains('button', 'Clear All').click();
        counts().each(value => cy.wrap(value).should('have.text', '0'));
        cy.get('.persistence-pair').should('not.exist');
        cy.contains('button', 'Tetrahedron').click();
        counts().should(values => expect([...values].map(v => v.textContent)).to.deep.equal(['4', '6', '4', '1']));
        cy.get('.persistence-pair').should('have.length', 8).invoke('text').should('equal', expectedPairs);
        cy.get('[role=alert]').should('not.exist');
      }
    });
    cy.get('@warnings').should('not.have.been.called');
  });
});
