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

const FIG = "[data-testid=box-result-example]";

describe("Box filtration result figure", () => {
  it("computes the filtration when scrolled into view and follows the controls", () => {
    visitWith("/guides/box-filtration/", "auto");
    cy.get(FIG).scrollIntoView();
    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=box-result-readout]", { timeout: 30000 })
      .should("contain.text", "numSteps 19, maxBirthStep 16, numEdges 66")
      .and("contain.text", "expansions 228");
    cy.get("[data-testid=box-result-h1]").should("contain.text", "(0.90, 1.40)");
    cy.get(`${FIG} [data-step]`).should("have.length", 20);

    cy.get("[data-testid=box-result-step-size]").contains("button", "0.05").click();
    cy.get("[data-testid=box-result-readout]")
      .should("contain.text", "numSteps 38")
      .and("contain.text", "expansions 456");
    cy.get(`${FIG} [data-step]`).should("have.length", 39);

    setRange("[data-testid=box-result-growth]", 0);
    cy.get("[data-testid=box-result-readout]").should("contain.text", "numEdges 0");
    cy.get("[data-testid=box-result-h1]").should("contain.text", "none");
  });

  it("loads no WebAssembly in manual mode until its button is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith("/guides/box-filtration/", "manual");
    cy.get(FIG).scrollIntoView();
    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=box-result-readout]").should("not.exist");
    cy.then(() => expect(wasm).to.equal(0));
    cy.get(FIG).contains("button", "Compute the filtration").click();
    cy.get("[data-testid=box-result-readout]", { timeout: 30000 }).should("contain.text", "numSteps 19");
  });
});
