describe("Release controls — standalone mathematical demos", () => {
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

  it("computes every geometry using changed radius, weight, and point count", () => {
    cy.visit("/demos/alpha_complex_visualization.html");
    cy.get("#status").should("contain", "WASM module loaded and ready");
    cy.get("#numPoints").clear().type("8");
    cy.get("#radius").clear().type("2");
    cy.get("#weight").clear().type("0.5");
    cy.get("#geometry option").then((options) => {
      for (const option of [...options]) {
        cy.get("#geometry").select(option.value);
        cy.get("#computeBtn").click();
        cy.get("#results").should("be.visible");
        cy.get("#status").should("not.have.class", "error");
        cy.get(".js-plotly-plot").should("have.length.at.least", 1);
      }
    });
    cy.screenshot("all-alpha-geometries");
  });

  it("plays and pauses filtration, steps, scrubs, and resets the rendered counts", () => {
    cy.visit("/demos/filtration_animation_demo.html");
    cy.get(".js-plotly-plot").should("be.visible");
    // Play and Pause are one button now so keyboard focus stays on it; its label says which it is.
    cy.get("#playBtn").click().should("contain.text", "Pause");
    cy.get("#radiusSlider").should("not.have.value", "-4");
    cy.get("#playBtn").click().should("contain.text", "Play");
    cy.get("#radiusSlider").invoke("val", "13").trigger("input");
    cy.get("#statTotal")
      .invoke("text")
      .then((text) => expect(Number(text)).to.be.greaterThan(0));
    cy.contains("button", "Reset").click();
    cy.get("#radiusSlider").should("have.value", "-4");
    cy.contains("button", "Step Forward").click();
    cy.get("#radiusSlider").should("not.have.value", "-4");
    cy.screenshot("filtration-all-player-buttons");
  });

  it("runs each volume-cycle preset and selects each computed pair", () => {
    cy.visit("/demos/volume_optimal_cycle_demo.html");
    cy.get("#preset option").then((options) => {
      for (const option of [...options]) {
        cy.get("#preset").select(option.value);
        cy.get("#runBtn").click();
        cy.get("#status").should("contain", "OK");
        cy.get("#pairSelect").then((select) => {
          if (!select.prop("disabled")) {
            for (const pair of [...select[0].options])
              cy.get("#pairSelect").select(pair.value);
            cy.get("#meta").should("not.contain", "No result yet");
          }
        });
      }
    });
    cy.screenshot("volume-cycle-pair-controls");
  });
});
