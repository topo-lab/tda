/// <reference types="cypress" />

export {};

/** Visit with the reader's live-examples choice already made (src/tda-docs/examples/live-setting.ts). */
const visitWith = (path: string, mode: "auto" | "manual") =>
  cy.visit(path, {
    onBeforeLoad: (win) => {
      win.localStorage.setItem("topolab-docs:live-examples", mode);
      win.localStorage.setItem("topolab-docs:live-figures-collapsed", "0");
    },
  });

const FIG = "[data-testid=cubical-cells-example]";

describe("Cubical cells figure", () => {
  it("draws every cell when scrolled into view and computes again after an edit", () => {
    visitWith("/guides/cubical-complexes/", "auto");
    cy.get(FIG).scrollIntoView();
    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=cubical-cells-counts]", { timeout: 30000 }).should(
      "have.text",
      "36 vertices, 60 edges, 25 squares",
    );
    cy.get(`${FIG} .tda-cc__cell`).should("have.length", 121);
    cy.get("[data-testid=cubical-cells-order] tbody tr").should("have.length", 2);
    cy.get("[data-testid=cubical-cells-order] tbody tr").eq(0).should("contain.text", "0–47");

    // The centre pixel goes from 3 to 0: the ring's hole fills, and 49 cells are at 0.
    cy.get("[data-testid=cubical-cells-pixel-12]").click();
    cy.get("[data-testid=cubical-cells-order] tbody tr").eq(0).should("contain.text", "0–48");
    cy.get(`${FIG} .tda-cc__cell[data-value="0"]`).should("have.length", 49);

    cy.get("[data-testid=cubical-cells-preset]").contains("button", "Diagonal").click();
    cy.get("[data-testid=cubical-cells-counts]").should("have.text", "9 vertices, 12 edges, 4 squares");
    cy.get(`${FIG} .tda-cc__cell[data-value="0"]`).should("have.length", 17);
  });

  it("loads no WebAssembly in manual mode until its button is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith("/guides/cubical-complexes/", "manual");
    cy.get(FIG).scrollIntoView();
    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get(`${FIG} .tda-cc__cell[data-dim]`).should("not.exist");
    cy.then(() => expect(wasm).to.equal(0));
    cy.get(FIG).contains("button", "Compute the cells").click();
    cy.get(`${FIG} .tda-cc__cell[data-dim]`, { timeout: 30000 }).should("have.length", 121);
  });
});
