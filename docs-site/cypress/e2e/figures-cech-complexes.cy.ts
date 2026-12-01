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

/** Sets a React-controlled range input as a user would, firing input and change. */
function setRange(selector: string, value: number | string) {
  cy.get(selector).then(($el) => {
    const input = $el[0] as HTMLInputElement;
    const setter = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, "value")!.set!;
    setter.call(input, String(value));
    input.dispatchEvent(new Event("input", { bubbles: true }));
    input.dispatchEvent(new Event("change", { bubbles: true }));
  });
}

const FIG = "[data-testid=cech-complexes-example]";

describe("Čech and Delaunay–Čech figure", () => {
  it("computes both complexes when scrolled into view and follows the controls", () => {
    visitWith("/guides/cech-and-witness/", "auto");
    cy.get(FIG).scrollIntoView();
    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=cech-complexes-readout]", { timeout: 30000 })
      .should("contain.text", "cechComplex: 12 vertices, 35 edges, 34 triangles (81 simplices)")
      .and("contain.text", "delaunayCechComplex: 12 vertices, 19 edges, 7 triangles (38 simplices)");
    cy.get(`${FIG} .tda-lf__tri`).should("have.length", 34);
    cy.get("[data-testid=cech-complexes-h1]").should("contain.text", "(0.301, ∞)");

    cy.get("[data-testid=cech-complexes-builder]").contains("button", "delaunayCechComplex").click();
    cy.get(`${FIG} .tda-lf__tri`).should("have.length", 7);
    cy.get("[data-testid=cech-complexes-shown]").should("have.text", "12 vertices, 19 edges, 7 triangles");

    setRange("[data-testid=cech-complexes-radius]", 1.2);
    cy.get("[data-testid=cech-complexes-h1]").should("contain.text", "(0.301, 0.990)");
    cy.get("[data-testid=cech-complexes-readout]").should("contain.text", "66 edges, 220 triangles");
  });

  it("loads no WebAssembly in manual mode until its button is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith("/guides/cech-and-witness/", "manual");
    cy.get(FIG).scrollIntoView();
    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=cech-complexes-readout]").should("not.exist");
    cy.then(() => expect(wasm).to.equal(0));
    cy.get(FIG).contains("button", "Compute the complexes").click();
    cy.get("[data-testid=cech-complexes-readout]", { timeout: 30000 }).should("contain.text", "81 simplices");
  });
});
