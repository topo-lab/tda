describe("Release controls — alpha demo", () => {
  beforeEach(() => {
    cy.visit("/");
    cy.get(".stats-section > .stats-grid")
      .first()
      .find(".stat-value")
      .first()
      .should("have.text", "4");
  });

  it("adds a point, uses all four presets, and clears the actual complex", () => {
    cy.contains("button", "+ Add Random Point").click();
    cy.get(".stats-section > .stats-grid")
      .first()
      .find(".stat-value")
      .first()
      .should("have.text", "5");
    for (const name of ["Cube", "Weighted", "Random", "Tetrahedron"]) {
      cy.contains("button", name).click();
      cy.get(".stats-section > .stats-grid")
        .first()
        .find(".stat-value")
        .first()
        .invoke("text")
        .then((text) => expect(Number(text)).to.be.greaterThan(0));
      cy.get(".error").should("not.exist");
    }
    cy.contains("button", "Clear All").click();
    cy.get(".stats-section > .stats-grid")
      .first()
      .find(".stat-value")
      .each((v) => cy.wrap(v).should("have.text", "0"));
  });

  it("toggles every displayed simplex layer and restores the full filtration", () => {
    for (const label of ["Show Vertices", "Show Edges", "Show Triangles"]) {
      cy.get("canvas").then(([canvas]) => {
        const before = canvas.toDataURL();
        cy.contains("label", label)
          .find("input")
          .uncheck()
          .should("not.be.checked");
        cy.get("canvas").should((el) =>
          expect(el[0].toDataURL()).not.to.equal(before),
        );
      });
      cy.contains("label", label).find("input").check().should("be.checked");
    }
    cy.get("input[type=range]").then(([input]) => {
      const win = input.ownerDocument.defaultView;
      Object.getOwnPropertyDescriptor(
        win.HTMLInputElement.prototype,
        "value",
      ).set.call(input, input.min);
      input.dispatchEvent(new win.Event("input", { bubbles: true }));
    });
    cy.get(".slider-label").should("not.contain", "∞");
    cy.contains("button", "Reset Threshold").click();
    cy.get(".slider-label").should("contain", "∞");
    cy.screenshot("alpha-all-display-controls");
  });
});
