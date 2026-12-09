describe("Release controls — review overlays", () => {
  it("toggles every review panel's ellipsoid glyphs and normal arrows", () => {
    cy.visit("/examples/review/index.html");
    cy.get('body[data-ready="1"]', { timeout: 60000 }).should("exist");
    cy.get("#t-slider").invoke("val", 0.6).trigger("input");
    cy.get("[data-panel] input[type=checkbox]")
      .should("have.length", 9)
      .each((input) => {
        const panel = input.closest("[data-panel]");
        cy.wrap(input).scrollIntoView().uncheck().should("not.be.checked");
        if (panel.find("canvas").length) {
          cy.wrap(panel)
            .find("canvas")
            .then(([canvas]) => {
              const before = canvas.toDataURL();
              cy.wrap(input).check();
              cy.wrap(panel)
                .find("canvas")
                .should(([canvas]) =>
                  expect(canvas.toDataURL()).not.to.equal(before),
                );
            });
        } else {
          const layer = input.parent().text().includes("normal")
            ? ".normals"
            : ".glyphs";
          cy.wrap(panel).find(layer).should("have.attr", "display", "none");
          cy.wrap(input).check();
          cy.wrap(panel).find(layer).should("not.have.attr", "display", "none");
        }
        cy.wrap(input).should("be.checked");
      });
    cy.screenshot("all-review-overlay-controls");
  });
});
